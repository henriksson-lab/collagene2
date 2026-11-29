//! Source-bound inspection and derived reference downloads, not physical replay.
use super::{evidence::Evidence, malformed};
use crate::{
    encoding::bounded_json,
    formats::{oligos, sequence},
};
use collagene_model::{Alphabet, Error, Molecule};
use serde::{Deserialize, Serialize};
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Inspection {
    pub context_revision: String,
    pub evidence: Evidence,
    pub report_revision: String,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum ReferenceTopology {
    SourceDeclared,
    UserDeclared(collagene_model::Topology),
}
pub fn revision(molecule: &Molecule) -> Result<String, Error> {
    collagene_model::bounds::model_preflight(&[molecule])?;
    if !molecule.metadata.contains_key(super::ORIGINAL_BASE64_KEY) {
        return Err(malformed("This document has no original SnapGene source."));
    }
    bounded_json::hash(&("snapgene-source-inspection-1", molecule))
}
pub fn inspect(molecule: &Molecule) -> Result<Inspection, Error> {
    let context_revision = revision(molecule)?;
    let evidence = Evidence::from_original(molecule)?;
    let report_revision = bounded_json::hash(&(&context_revision, &evidence))?;
    let value = Inspection {
        context_revision,
        evidence,
        report_revision,
    };
    value.validate_binding(&value.context_revision)?;
    Ok(value)
}
impl Inspection {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        self.evidence.validate()?;
        bounded_json::preflight(self, 2 << 20)?;
        if self.context_revision != context
            || context.len() != 64
            || self.evidence.profile != "snapgene-documentary-v1"
            || self.report_revision
                != bounded_json::hash(&(&self.context_revision, &self.evidence))?
        {
            return Err(malformed("SnapGene source inspection changed"));
        }
        Ok(())
    }
    pub fn validate_request(&self, molecule: &Molecule) -> Result<(), Error> {
        self.validate_binding(&revision(molecule)?)
    }
    pub fn primer_table(
        &self,
        delimiter: oligos::Delimiter,
    ) -> Result<sequence::ExportReport, Error> {
        self.validate_binding(&self.context_revision)?;
        // Reuse the typed sequence-design oligo table. No annealing/tail,
        // modification or amount column is supplied or inferred.
        let mut writer = csv::WriterBuilder::new().from_writer(Vec::new());
        writer
            .write_record(["Name", "Ordered sequence"])
            .map_err(|e| malformed(e.to_string()))?;
        for primer in &self.evidence.primers {
            writer
                .write_record([&primer.name, &primer.sequence])
                .map_err(|e| malformed(e.to_string()))?;
        }
        let text = String::from_utf8(writer.into_inner().map_err(|e| malformed(e.to_string()))?)
            .map_err(|e| malformed(e.to_string()))?;
        let table = oligos::import_oligos(
            &text,
            &oligos::OligoImportOptions {
                purpose: oligos::OligoPurpose::SequenceDesign,
                ..Default::default()
            },
        )?;
        oligos::export_oligos(&table, delimiter, oligos::TableExportMode::SpreadsheetSafe)
    }
    pub fn snapshot_fasta(&self, index: usize) -> Result<String, Error> {
        self.validate_binding(&self.context_revision)?;
        let snapshot = self
            .evidence
            .snapshots
            .get(index)
            .ok_or_else(|| malformed("No such source snapshot"))?;
        let dna = snapshot.dna.as_ref().ok_or_else(|| {
            malformed("This snapshot has no decoded DNA in the supported profile")
        })?;
        // Deliberately source/reference wording; operation labels cannot grant
        // physical material, stock, chemistry or experimental verification.
        Ok(format!(
            ">SnapGene source snapshot {} [sequence reference; FASTA omits topology]\n{}\n",
            snapshot.node_id, dna
        ))
    }
    pub fn snapshot_topology(
        &self,
        index: usize,
    ) -> Result<Option<collagene_model::Topology>, Error> {
        self.validate_binding(&self.context_revision)?;
        let snapshot = self
            .evidence
            .snapshots
            .get(index)
            .ok_or_else(|| malformed("No such source snapshot"))?;
        let Some(dna) = snapshot.dna.as_ref() else {
            return Ok(None);
        };
        // Exact foreign node IDs, alphabet and length establish this source
        // association. No sequence equality search or descriptor-stamp guess.
        Ok(self
            .evidence
            .history
            .iter()
            .find(|node| {
                node.id == snapshot.node_id.to_string()
                    && node.sequence_type.as_deref() == Some("DNA")
                    && node.sequence_length == Some(dna.len())
            })
            .and_then(|node| node.circular)
            .map(|c| {
                if c {
                    collagene_model::Topology::Circular
                } else {
                    collagene_model::Topology::Linear
                }
            }))
    }
    pub fn snapshot_reference(
        &self,
        index: usize,
        choice: ReferenceTopology,
    ) -> Result<sequence::ImportReport, Error> {
        let known = self.snapshot_topology(index)?;
        let (topology, origin) = match (choice, known) {
            (ReferenceTopology::SourceDeclared, Some(topology)) => (
                topology,
                "Original-file topology declaration; documentary reference only",
            ),
            (ReferenceTopology::UserDeclared(topology), None) => (
                topology,
                "User explicitly declared topology; original snapshot topology is unproved",
            ),
            (ReferenceTopology::SourceDeclared, None) => {
                return Err(malformed(
                    "Snapshot topology is unproved. Explicitly choose the reference topology.",
                ));
            }
            (ReferenceTopology::UserDeclared(_), Some(_)) => {
                return Err(malformed(
                    "This snapshot has an admitted source topology; preserve its source declaration.",
                ));
            }
        };
        let text = self.snapshot_fasta(index)?;
        let mut imported = sequence::import_fasta_with_alphabet(&text, Alphabet::Dna)?;
        for molecule in &mut imported.molecules {
            molecule.topology = topology;
            molecule
                .metadata
                .insert("source:snapgene:snapshot_topology".into(), origin.into());
            molecule.metadata.insert("source:snapgene:snapshot_reference".into(),"Derived sequence reference from a foreign source snapshot; not a native verified run, physical material or causal receipt.".into());
            molecule
                .metadata
                .insert("source:snapgene:chemistry_unmapped".into(), "true".into());
            molecule.metadata.insert(
                "source:snapgene:snapshot_source_blake3".into(),
                self.evidence.source_blake3.clone(),
            );
        }
        imported.warnings.push("Imported source snapshot is a DNA reference only. Topology remains an explicit source/user declaration. No source history or physical state was reconstructed.".into());
        imported.validate_bounds()?;
        Ok(imported)
    }
}
