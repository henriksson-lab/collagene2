//! Independently authored Geneious 10.0.5 sequence-document and folder import.
//! Original source and foreign history remain documentary, never material ancestry.
mod annotations;
mod container;
mod objects;
mod xml;

use crate::formats::sequence::{ImportReport, MAX_IMPORT_BYTES};
use collagene_model::{Error, Molecule, Topology};
use xml::{child, required, value};

const GENBANK_CLASS: &str = "com.biomatters.plugins.ncbi.documents.GenBankNucleotideSequence";
const DEFAULT_CLASS: &str =
    "com.biomatters.geneious.publicapi.implementations.sequence.DefaultNucleotideSequence";
fn bad(message: impl Into<String>) -> Error {
    Error::Format(message.into())
}
fn unsupported(message: impl Into<String>) -> Error {
    Error::Unsupported(message.into())
}

fn validate_marker(root: roxmltree::Node<'_, '_>) -> Result<(), Error> {
    if root.tag_name().name() != "geneious" {
        return Err(bad("missing positive Geneious XML marker"));
    }
    if root.attribute("version") != Some("10.0.5") {
        return Err(unsupported(
            "only the independently observed Geneious 10.0.5 sequence-container profile is supported",
        ));
    }
    Ok(())
}

/// Positive content dispatch only. A non-Geneious ZIP is not an internal workspace
/// migration path; the caller continues ordinary external format identification.
pub fn try_import(bytes: &[u8]) -> Result<Option<ImportReport>, Error> {
    let Some(members) = container::decode(bytes)? else {
        return Ok(None);
    };
    let mut report = ImportReport {
        sources: Default::default(),
        molecules: Vec::new(),
        warnings: Vec::new(),
    };
    let mut normalized = 0usize;
    for member in members {
        let next = import_member(&member.xml, &member.name)?;
        normalized = normalized
            .checked_add(crate::encoding::bounded_json::size(
                &next,
                MAX_IMPORT_BYTES,
            )?)
            .filter(|n| *n <= MAX_IMPORT_BYTES)
            .ok_or(Error::TooLarge)?;
        if report
            .molecules
            .len()
            .checked_add(next.molecules.len())
            .is_none_or(|n| n > 1000)
        {
            return Err(Error::TooLarge);
        }
        report.molecules.extend(next.molecules);
        for warning in next.warnings {
            if !report.warnings.contains(&warning) && report.warnings.len() < 128 {
                report.warnings.push(warning);
            }
        }
    }
    if report.molecules.is_empty() {
        return Err(unsupported(
            "Geneious folder contains no supported sequence documents",
        ));
    }
    if report.molecules.len() > 1 {
        report.warnings.push(
            "Original source recovery includes every record in this Geneious container.".into(),
        );
    }
    let count = report.molecules.len().to_string();
    let mut records = std::collections::BTreeSet::new();
    for molecule in &mut report.molecules {
        let identity = molecule
            .metadata
            .get("source:geneious:record_id")
            .ok_or_else(|| bad("missing foreign record identity"))?;
        if !records.insert(identity.clone()) {
            return Err(bad("ambiguous foreign record occurrence"));
        }
        molecule.metadata.insert(
            "source:geneious:sequence_record_count".into(),
            count.clone(),
        );
    }
    let report = report.with_original(bytes, super::original::source::Format::Geneious)?;
    Ok(Some(report))
}
fn import_member(xml_bytes: &[u8], member_name: &str) -> Result<ImportReport, Error> {
    let text = std::str::from_utf8(&xml_bytes).map_err(|_| bad("Geneious XML is not UTF-8"))?;
    let document = xml::parse(text)?;
    let root = document.root_element();
    validate_marker(root)?;
    objects::validate_inventory(root, member_name)?;
    let documents = root
        .children()
        .filter(|n| n.is_element() && n.tag_name().name() == "geneiousDocument");
    let count = documents
        .clone()
        .filter(|n| matches!(n.attribute("class"), Some(GENBANK_CLASS | DEFAULT_CLASS)))
        .count();
    if count == 0 {
        return Err(unsupported(
            "Geneious container has no supported nucleotide sequence document",
        ));
    }
    if count > 1000 {
        return Err(Error::TooLarge);
    }
    let mut normalized = 0usize;
    let mut report = ImportReport { sources: Default::default(),
        molecules: Vec::with_capacity(count),
        warnings: vec![
            "Geneious source annotations and operation records are documentary. Foreign history, links, repositories, display settings and physical stock/chemistry are not reconstructed; the exact original container is retained.".into(),
        ],
    };
    let mut unsupported_documents = 0;
    let mut unresolved_intervals = 0;
    let mut normalized_case = false;
    for (ordinal, doc) in documents.enumerate() {
        let class = doc.attribute("class").unwrap_or("");
        if !matches!(class, GENBANK_CLASS | DEFAULT_CLASS) {
            unsupported_documents += 1;
            continue;
        }
        if doc.attribute("version") != Some("1.3-11")
            || doc.attribute("geneiousVersion") != Some("10.0.5")
            || doc.attribute("isReferenceOnly") != Some("false")
        {
            return Err(unsupported(
                "unsupported Geneious nucleotide document version or reference-only profile",
            ));
        }
        let fields = required(doc, "fields")?;
        if value(required(fields, "molType")?)? != "DNA" {
            return Err(unsupported(
                "this Geneious profile admits DNA documents only",
            ));
        }
        let expected_len = value(required(fields, "sequence_length")?)?
            .parse::<usize>()
            .map_err(|_| bad("invalid Geneious sequence length"))?;
        let topology = match value(required(fields, "topology")?)? {
            "linear" => Topology::Linear,
            "circular" => Topology::Circular,
            _ => return Err(unsupported("unknown Geneious topology")),
        };
        let original = required(
            required(doc, "originalElement")?,
            "XMLSerialisableRootElement",
        )?;
        let name = value(required(original, "name")?)?;
        if name.trim().is_empty() || name.len() > 4096 {
            return Err(bad("invalid Geneious document name"));
        }
        let sequence_node = required(original, "charSequence")?;
        let sequence = xml::scalar(sequence_node)?;
        // Exact ungapped stored DNA; never use the cached sequence_residues field.
        if sequence.len() != expected_len
            || sequence
                .bytes()
                .any(|b| !b"ACGTRYSWKMBDHVNacgtryswkmbdhvn".contains(&b))
        {
            return Err(bad(
                "Geneious full charSequence does not match declared DNA length/alphabet",
            ));
        }
        normalized_case |= sequence.bytes().any(|b| b.is_ascii_lowercase());
        let mut molecule = Molecule::dna(name, sequence, topology)?;
        let (features, unresolved) = annotations::parse(original, expected_len)?;
        molecule.features = features;
        unresolved_intervals += unresolved;
        molecule.metadata.insert(
            "source:format".into(),
            "Geneious 10.0.5 sequence container".into(),
        );
        molecule
            .metadata
            .insert("source:geneious:document_class".into(), class.into());
        molecule
            .metadata
            .insert("source:geneious:member_path".into(), member_name.into());
        objects::describe(doc, &mut molecule)?;
        molecule.metadata.insert(
            "source:geneious:record_id".into(),
            format!("{member_name}#{ordinal}"),
        );
        if let Some(urn) = doc.attribute("urn") {
            if urn.len() > 4096 {
                return Err(Error::TooLarge);
            }
            molecule
                .metadata
                .insert("source:geneious:document_urn".into(), urn.into());
        }
        if let Some(description) = child(original, "description")? {
            molecule.metadata.insert(
                "source:geneious:description".into(),
                value(description)?.into(),
            );
        }
        molecule.validate()?;
        normalized = normalized
            .checked_add(crate::encoding::bounded_json::size(
                &molecule,
                MAX_IMPORT_BYTES,
            )?)
            .filter(|n| *n <= MAX_IMPORT_BYTES)
            .ok_or(Error::TooLarge)?;
        report.molecules.push(molecule);
    }
    report.warnings.push(format!("{unsupported_documents} unsupported/reference-only Geneious document records retained only in the original; {unresolved_intervals} annotation locations remain unresolved for explicit review."));
    if normalized_case {
        report.warnings.push("Geneious DNA letter case was normalized; original case remains in the retained container.".into());
    }
    for molecule in &mut report.molecules {
        molecule.metadata.insert(
            "source:geneious:import_scope".into(),
            "DNA reference and source annotations only; foreign operations/history/links and physical state are not native ancestry or verified preparation.".into(),
        );
        molecule.metadata.insert(
            "source:geneious:unsupported_document_records".into(),
            unsupported_documents.to_string(),
        );
    }
    Ok(report)
}

/// Original bytes are immutable documentary evidence, including after sequence edits.
pub fn original_geneious_bytes(
    molecule: &Molecule,
    sources: &super::original::source::Files,
) -> Result<Vec<u8>, Error> {
    if !super::original::source::has_format(molecule, super::original::source::Format::Geneious) {
        return Err(bad("no original Geneious source"));
    }
    let bytes = super::original::source::original(molecule, sources)?;
    // Metadata keys and a self-consistent checksum are not a format claim.
    // Revalidate the bounded container/XML marker without mapping models again.
    let members = container::decode(bytes)?
        .ok_or_else(|| bad("original attachment is not a Geneious container"))?;
    for member in members {
        let text = std::str::from_utf8(&member.xml)
            .map_err(|_| bad("original Geneious XML is not UTF-8"))?;
        validate_marker(xml::parse(text)?.root_element())?;
    }
    Ok(bytes.to_vec())
}
