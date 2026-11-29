//! Independently authored Geneious 10.0.5 single-member sequence-container import.
//! Original source and foreign history remain documentary, never material ancestry.
mod annotations;
mod container;
mod xml;

use crate::formats::sequence::{ImportReport, MAX_IMPORT_BYTES};
use base64::{Engine as _, engine::general_purpose::STANDARD};
use collagene_model::{Error, Molecule, Topology};
use xml::{child, required, value};

pub const ORIGINAL_BASE64_KEY: &str = "source:geneious:original_base64";
const ORIGINAL_HASH_KEY: &str = "source:geneious:original_blake3";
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
    let Some(xml_bytes) = container::decode(bytes)? else {
        return Ok(None);
    };
    let text = std::str::from_utf8(&xml_bytes).map_err(|_| bad("Geneious XML is not UTF-8"))?;
    let document = xml::parse(text)?;
    let root = document.root_element();
    validate_marker(root)?;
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
    let encoded_len = bytes
        .len()
        .div_ceil(3)
        .checked_mul(4)
        .ok_or(Error::TooLarge)?;
    let retention = encoded_len
        .checked_add(256)
        .and_then(|n| n.checked_mul(count))
        .ok_or(Error::TooLarge)?;
    if retention > MAX_IMPORT_BYTES {
        return Err(Error::TooLarge);
    }
    let mut report = ImportReport {
        molecules: Vec::with_capacity(count),
        warnings: vec![
            "Geneious source annotations and operation records are documentary. Foreign history, links, repositories, display settings and physical stock/chemistry are not reconstructed; the exact original container is retained.".into(),
        ],
    };
    let mut unsupported_documents = 0;
    let mut unresolved_intervals = 0;
    let mut normalized_case = false;
    for doc in documents {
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
    // Exact streamed normalized DTO size plus conservative metadata framing admits
    // ALL repeated attachments before encoding or cloning one source per record.
    let normalized = crate::encoding::bounded_json::size(&report, MAX_IMPORT_BYTES)?;
    if normalized
        .checked_add(retention)
        .is_none_or(|n| n > MAX_IMPORT_BYTES)
    {
        return Err(Error::TooLarge);
    }
    let encoded = STANDARD.encode(bytes);
    let hash = blake3::hash(bytes).to_hex().to_string();
    let mut encoded = Some(encoded);
    let last = report.molecules.len() - 1;
    for (index, molecule) in report.molecules.iter_mut().enumerate() {
        let attachment = if index == last {
            encoded
                .take()
                .ok_or_else(|| bad("missing admitted source attachment"))?
        } else {
            encoded
                .as_ref()
                .ok_or_else(|| bad("missing admitted source attachment"))?
                .clone()
        };
        molecule
            .metadata
            .insert(ORIGINAL_BASE64_KEY.into(), attachment);
        molecule
            .metadata
            .insert(ORIGINAL_HASH_KEY.into(), hash.clone());
    }
    report.validate_bounds()?;
    Ok(Some(report))
}

/// Original bytes are immutable documentary evidence, including after sequence edits.
pub fn original_geneious_bytes(molecule: &Molecule) -> Result<Vec<u8>, Error> {
    let encoded = molecule
        .metadata
        .get(ORIGINAL_BASE64_KEY)
        .ok_or_else(|| bad("no original Geneious source attachment"))?;
    if encoded.len() > MAX_IMPORT_BYTES.div_ceil(3) * 4 {
        return Err(Error::TooLarge);
    }
    let bytes = STANDARD
        .decode(encoded)
        .map_err(|_| bad("invalid original Geneious base64"))?;
    if bytes.len() > MAX_IMPORT_BYTES {
        return Err(Error::TooLarge);
    }
    let hash = molecule
        .metadata
        .get(ORIGINAL_HASH_KEY)
        .ok_or_else(|| bad("missing Geneious original checksum"))?;
    if blake3::hash(&bytes).to_hex().as_str() != hash {
        return Err(bad("Geneious original checksum mismatch"));
    }
    // Metadata keys and a self-consistent checksum are not a format claim.
    // Revalidate the bounded container/XML marker without mapping models again.
    let xml_bytes = container::decode(&bytes)?
        .ok_or_else(|| bad("original attachment is not a Geneious container"))?;
    let text =
        std::str::from_utf8(&xml_bytes).map_err(|_| bad("original Geneious XML is not UTF-8"))?;
    let document = xml::parse(text)?;
    validate_marker(document.root_element())?;
    Ok(bytes)
}
