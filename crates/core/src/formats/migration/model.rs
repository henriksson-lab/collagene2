use super::*;
use collagene_model::{Alphabet, Molecule, Topology};
use serde::{Deserialize, Serialize};
macro_rules! dto {
    ($item:item) => {
        #[derive(Clone, Debug, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
dto! {pub struct Entry {
    pub id: String,
    /// Display provenance only; never a filesystem capability.
    pub relative_name: String,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,u8,{32<<20}>")]
    pub bytes: Vec<u8>,
}}
dto! {#[derive(PartialEq, Eq)] pub struct Limits {
    pub max_entries: usize,
    pub max_source_bytes: usize,
    pub max_retained_bytes: usize,
    pub max_report_bytes: usize,
    /// Monotonic input bytes admitted to parser calls, including failed attempts.
    pub max_parse_bytes: usize,
}}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_entries: MAX_ENTRIES,
            max_source_bytes: 16 << 20,
            max_retained_bytes: 16 << 20,
            max_report_bytes: MAX_REPORT_BYTES,
            max_parse_bytes: 128 << 20,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_entries == 0
            || self.max_entries > MAX_ENTRIES
            || self.max_source_bytes == 0
            || self.max_retained_bytes == 0
            || self
                .max_source_bytes
                .checked_add(self.max_retained_bytes)
                .and_then(|n| n.checked_add(self.max_report_bytes))
                .is_none_or(|n| n > MAX_JOB_BYTES)
            || self.max_report_bytes < 4096
            || self.max_report_bytes > MAX_REPORT_BYTES
            || self.max_parse_bytes == 0
            || self.max_parse_bytes > 256 << 20
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
dto! {#[derive(PartialEq, Eq)] pub enum Profile {
    Detect,
    Fasta { alphabet: Alphabet },
    Gcg { alphabet: Alphabet },
    CollageneXml { allow_lower_only: bool },
    BenchlingApiV2,
    SnapGene { topology: Topology },
}}
dto! {#[derive(PartialEq, Eq)] pub enum State {
    Pending,
    NeedsOptions,
    Ready,
    Unsupported,
    Invalid,
    NotEvaluatedLimit,
}}
dto! {pub struct Record {
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,String,32>")]
    pub folder_path:Vec<String>,
    pub ordinal: usize,
    pub name: String,
    pub alphabet: Alphabet,
    pub topology: Topology,
    pub length: usize,
    pub revision: String,
}}
dto! {pub struct Row {
    pub index: usize,
    pub id: String,
    pub relative_name: String,
    pub source_hash: String,
    pub source_bytes: usize,
    pub entry_revision: String,
    #[serde(deserialize_with="crate::encoding::required_option")]
    #[cfg_attr(feature="json-schema",schemars(schema_with = "crate::encoding::schema::required_nullable::<Profile>"))]
    pub profile: Option<Profile>,
    pub state: State,
    pub record_count: usize,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,String,128>")]
    pub warnings: Vec<String>,
}}
dto! {pub struct Progress {
    pub context_revision: String,
    pub total_entries: usize,
    pub next_index: usize,
    pub finished: bool,
    pub source_bytes: usize,
    pub retained_bytes: usize,
    pub parse_bytes: usize,
}}
dto! {pub struct Inspection {
    pub context_revision: String,
    pub row: Row,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Record,MAX_ENTRIES>")]
    pub records: Vec<Record>,
}}
dto! {#[derive(PartialEq, Eq)] pub enum Action { Import, Skip }}
dto! {pub struct Decision {
    pub entry_id: String,
    pub entry_revision: String,
    pub action: Action,
}}
dto! {pub struct ForeignReference {
    pub source_reference:String,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,String,MAX_ENTRIES>")]
    pub targets:Vec<String>,
}}
dto! {pub struct ImportedRecord {
    #[serde(deserialize_with="crate::encoding::required_option")]
    pub foreign_identity:Option<String>,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,ForeignReference,128>")]
    pub foreign_references:Vec<ForeignReference>,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,String,32>")]
    pub folder_path:Vec<String>,
    pub entry_id: String,
    pub ordinal: usize,
    pub document_id: String,
    pub event_id: String,
    pub revision: String,
}}
dto! {pub struct Receipt {
    pub engine: String,
    pub context_revision: String,
    pub source_workspace_fingerprint: String,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Row,MAX_ENTRIES>")]
    pub rows: Vec<Row>,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Decision,MAX_ENTRIES>")]
    pub decisions: Vec<Decision>,
    #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,ImportedRecord,MAX_ENTRIES>")]
    pub imported: Vec<ImportedRecord>,
    pub statement: String,
}}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Applied {
    pub workspace: crate::documents::workspace::Workspace,
    pub receipt: Receipt,
    pub receipt_hash: String,
}
impl Receipt {
    pub fn validate(&self) -> Result<(), Error> {
        if self.engine != ENGINE
            || !digest(&self.context_revision)
            || !digest(&self.source_workspace_fingerprint)
            || self.rows.is_empty()
            || self.rows.len() > MAX_ENTRIES
            || self.decisions.len() != self.rows.len()
            || self.imported.len() > MAX_ENTRIES
            || self.statement != STATEMENT
        {
            return Err(bad("invalid migration receipt"));
        }
        bounded_json::preflight(self, MAX_REPORT_BYTES)?;
        let mut ids = std::collections::BTreeSet::new();
        let imported_ids = self
            .imported
            .iter()
            .map(|record| record.document_id.as_str())
            .collect::<std::collections::BTreeSet<_>>();
        if imported_ids.len() != self.imported.len() {
            return Err(bad("duplicate imported document identity"));
        }
        for (index, (row, decision)) in self.rows.iter().zip(&self.decisions).enumerate() {
            row.validate()?;
            if row.index != index
                || !ids.insert(row.id.as_str())
                || decision.entry_id != row.id
                || decision.entry_revision != row.entry_revision
                || (decision.action == Action::Import && row.state != State::Ready)
            {
                return Err(bad("receipt decisions do not match reviewed entries"));
            }
            let records = self
                .imported
                .iter()
                .filter(|r| r.entry_id == row.id)
                .collect::<Vec<_>>();
            if records.len()
                != if decision.action == Action::Import {
                    row.record_count
                } else {
                    0
                }
            {
                return Err(bad("receipt record roster changed"));
            }
            for (ordinal, record) in records.into_iter().enumerate() {
                if record
                    .foreign_identity
                    .as_ref()
                    .is_some_and(|id| !token(id, 4096))
                    || record.foreign_references.len() > 128
                    || record.foreign_references.iter().any(|reference| {
                        !token(&reference.source_reference, 4096)
                            || reference.targets.len() > MAX_ENTRIES
                            || reference
                                .targets
                                .iter()
                                .any(|id| !token(id, 256) || !imported_ids.contains(id.as_str()))
                    })
                    || record.folder_path.len() > 32
                    || record.folder_path.iter().any(|part| {
                        !token(part, 512)
                            || part.contains(['/', '\\', ':'])
                            || matches!(part.as_str(), "." | "..")
                    })
                    || record.ordinal != ordinal
                    || !token(&record.document_id, 256)
                    || !token(&record.event_id, 256)
                    || !digest(&record.revision)
                {
                    return Err(bad("invalid imported record identity"));
                }
            }
        }
        if self
            .imported
            .iter()
            .any(|r| !ids.contains(r.entry_id.as_str()))
        {
            return Err(bad("unknown imported entry"));
        }
        Ok(())
    }
}
impl Row {
    pub fn validate(&self) -> Result<(), Error> {
        if !token(&self.id, 128)
            || !valid_name(&self.relative_name)
            || !digest(&self.source_hash)
            || !digest(&self.entry_revision)
            || self.source_bytes > 32 << 20
            || self.record_count > MAX_ENTRIES
            || self.warnings.len() > 128
            || self.warnings.iter().any(|w| w.len() > 8192)
            || (self.state == State::Ready && (self.profile.is_none() || self.record_count == 0))
        {
            return Err(bad("invalid entry summary"));
        }
        Ok(())
    }
}
pub(crate) fn valid_name(value: &str) -> bool {
    token(value, 1024)
        && !value.starts_with('/')
        && !value.contains(['\\', ':'])
        && value
            .split('/')
            .all(|p| !p.is_empty() && p != "." && p != "..")
}
pub const STATEMENT: &str = "Imported sequence references and original files. Source annotations and recorded history are documentary evidence, not verified chemistry, completed preparation or native material ancestry.";
// Molecule stays in the canonical ImportReport; summaries are read-only views.
#[derive(Deserialize)]
#[serde(transparent)]
struct ReferenceList(
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,String,128>")] Vec<String>,
);
pub(crate) fn source_references(encoded: &str) -> Result<Vec<String>, Error> {
    if encoded.len() > 1 << 20 {
        return Err(Error::TooLarge);
    }
    let value: ReferenceList =
        serde_json::from_str(encoded).map_err(|_| bad("invalid source reference inventory"))?;
    if value.0.iter().any(|reference| !token(reference, 4096)) {
        return Err(bad("invalid source reference"));
    }
    Ok(value.0)
}
pub(crate) fn folder_path(relative_name: &str, m: &Molecule) -> Result<Vec<String>, Error> {
    let mut path = relative_name
        .split('/')
        .map(str::to_owned)
        .collect::<Vec<_>>();
    path.pop();
    if let Some(member) = m.metadata.get("source:geneious:member_path") {
        if !valid_name(member) {
            return Err(bad("invalid source member path"));
        }
        let mut nested = member.split('/').map(str::to_owned).collect::<Vec<_>>();
        nested.pop();
        path.extend(nested);
    }
    if path.len() > 32 || path.iter().any(|part| !token(part, 512)) {
        return Err(Error::TooLarge);
    }
    Ok(path)
}
pub(crate) fn record(ordinal: usize, m: &Molecule, relative_name: &str) -> Result<Record, Error> {
    Ok(Record {
        folder_path: folder_path(relative_name, m)?,
        ordinal,
        name: m.name.clone(),
        alphabet: m.sequence.alphabet(),
        topology: m.topology,
        length: m.sequence.len(),
        revision: m.revision(),
    })
}

impl Progress {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        if self.context_revision != context
            || !digest(context)
            || self.total_entries == 0
            || self.total_entries > MAX_ENTRIES
            || self.next_index > self.total_entries
            || self.finished != (self.next_index == self.total_entries)
            || self
                .source_bytes
                .checked_add(self.retained_bytes)
                .is_none_or(|n| n > MAX_JOB_BYTES)
            || self.parse_bytes > 256 << 20
        {
            return Err(bad("invalid migration progress"));
        }
        Ok(())
    }
}
impl Inspection {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        self.row.validate()?;
        if self.context_revision != context
            || !digest(context)
            || self.records.iter().any(|record| {
                record.folder_path.len() > 32
                    || record.folder_path.iter().any(|part| {
                        !token(part, 512)
                            || part.contains(['/', '\\', ':'])
                            || matches!(part.as_str(), "." | "..")
                    })
            })
            || self.records.len() != self.row.record_count
            || self
                .records
                .iter()
                .enumerate()
                .any(|(i, r)| r.ordinal != i || r.name.len() > 1024 || !digest(&r.revision))
        {
            return Err(bad("invalid migration inspection"));
        }
        bounded_json::preflight(self, MAX_REPORT_BYTES)
    }
}
impl Applied {
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        self.workspace.validate()?;
        self.validate_receipt(context)
    }
    pub fn validate_receipt(&self, context: &str) -> Result<(), Error> {
        self.receipt.validate()?;
        self.workspace.validate_receipt()?;
        if self.receipt.context_revision != context || !digest(&self.receipt_hash) {
            return Err(bad("another migration application"));
        }
        let attachment = self
            .workspace
            .attachments
            .get(&self.receipt_hash)
            .ok_or_else(|| bad("missing migration receipt"))?;
        if attachment.kind != RECEIPT_KIND
            || attachment.media_type != "application/json"
            || serde_json::to_vec(&self.receipt).map_err(|_| Error::TooLarge)? != attachment.bytes
        {
            return Err(bad("migration receipt changed"));
        }
        for (row, decision) in self.receipt.rows.iter().zip(&self.receipt.decisions) {
            if decision.action == Action::Import
                && !self.workspace.attachments.contains_key(&row.source_hash)
            {
                return Err(bad("missing retained original file"));
            }
        }
        for imported in &self.receipt.imported {
            let document = self
                .workspace
                .documents
                .iter()
                .find(|d| d.id == imported.document_id)
                .ok_or_else(|| bad("missing imported document"))?;
            if document.head != imported.revision
                || document.head_event.as_deref() != Some(imported.event_id.as_str())
            {
                return Err(bad("imported document binding changed"));
            }
        }
        Ok(())
    }
}
