//! One bounded folder/document publication transaction, shared by hosted and
//! reliable offline writes. Existing records are never overwritten by name.
use super::*;
use std::collections::{BTreeMap, BTreeSet};

pub const MAX_TREE_DOCUMENTS: usize = 1000;
pub const MAX_TREE_FOLDERS: usize = 1000;
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TreeDocument {
    pub path: Vec<String>,
    pub name: String,
    pub payload: Payload,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImportedTree {
    pub documents: Vec<Document>,
    pub folders: Vec<Folder>,
    pub catalog_generation: u64,
}
impl TreeDocument {
    pub fn validate(&self) -> Result<()> {
        if self.path.len() > 32 {
            return Err(Error::Limit("import folder depth"));
        }
        for part in &self.path {
            valid_name(part)?;
        }
        valid_name(&self.name)?;
        self.payload.validate()
    }
}
impl Library {
    pub fn import_tree(
        &mut self,
        access: &LabAccess,
        parent: Option<&FolderId>,
        expected: u64,
        documents: &[TreeDocument],
    ) -> Result<ImportedTree> {
        validate_tree(documents)?;
        let tx = self
            .connection
            .transaction_with_behavior(TransactionBehavior::Immediate)?;
        let result = import(
            &tx,
            &access.lab,
            parent,
            expected,
            documents,
            self.options.max_lab_archive_bytes,
        )?;
        tx.commit()?;
        Ok(result)
    }
}
pub(super) fn validate_tree(documents: &[TreeDocument]) -> Result<()> {
    if documents.is_empty() || documents.len() > MAX_TREE_DOCUMENTS {
        return Err(Error::Limit("import document count"));
    }
    let mut bytes = 0usize;
    let mut unique = BTreeSet::new();
    let mut folders = BTreeSet::new();
    for document in documents {
        document.validate()?;
        bytes = bytes
            .checked_add(document.payload.bytes.len())
            .filter(|n| *n <= MAX_WORKSPACE_BYTES)
            .ok_or(Error::Limit("import total bytes"))?;
        if !unique.insert((&document.path, &document.name)) {
            return Err(Error::Invalid("duplicate import path"));
        }
        for end in 1..=document.path.len() {
            folders.insert(&document.path[..end]);
        }
        if folders.len() > MAX_TREE_FOLDERS {
            return Err(Error::Limit("import folder count"));
        }
    }
    Ok(())
}
pub(super) fn import(
    tx: &Transaction<'_>,
    lab: &LabId,
    parent: Option<&FolderId>,
    expected: u64,
    documents: &[TreeDocument],
    quota: u64,
) -> Result<ImportedTree> {
    validate_tree(documents)?;
    ensure_lab(tx, lab)?;
    snapshot(Some(expected), catalog_generation(tx, lab)?)?;
    parent_depth(tx, lab, parent, None)?;
    let mut folders = BTreeMap::<Vec<String>, Folder>::new();
    let mut imported = Vec::with_capacity(documents.len());
    for document in documents {
        let mut destination = parent.cloned();
        for end in 1..=document.path.len() {
            let path = &document.path[..end];
            if let Some(folder) = folders.get(path) {
                destination = Some(folder.id.clone());
                continue;
            }
            let name = &document.path[end - 1];
            let existing: Option<String> = tx
                .query_row(
                    "SELECT id FROM folders WHERE lab_id=?1 AND parent_id IS ?2 AND name=?3",
                    params![
                        lab.as_str(),
                        destination.as_ref().map(FolderId::as_str),
                        name
                    ],
                    |row| row.get(0),
                )
                .optional()?;
            let folder = if let Some(id) = existing {
                get_folder(tx, lab, &FolderId::parse(id)?)?
            } else {
                insert_folder(tx, lab, destination.as_ref(), name)?
            };
            destination = Some(folder.id.clone());
            folders.insert(path.to_vec(), folder);
        }
        imported.push(insert_document(
            tx,
            lab,
            destination.as_ref(),
            &document.name,
            &document.payload,
            quota,
        )?);
    }
    bump_catalog(tx, lab)?;
    Ok(ImportedTree {
        documents: imported,
        folders: folders.into_values().collect(),
        catalog_generation: catalog_generation(tx, lab)?,
    })
}
pub(super) fn insert_folder(
    tx: &Transaction<'_>,
    lab: &LabId,
    parent: Option<&FolderId>,
    name: &str,
) -> Result<Folder> {
    valid_name(name)?;
    ensure_lab(tx, lab)?;
    if parent_depth(tx, lab, parent, None)? + 1 > MAX_FOLDER_DEPTH {
        return Err(Error::Limit("folder depth"));
    }
    entity_capacity(tx, lab)?;
    unique_name(tx, lab, parent, name, None, None)?;
    let id = FolderId::parse(random_id(tx, "fld-")?)?;
    tx.execute(
        "INSERT INTO folders(id,lab_id,parent_id,name) VALUES(?1,?2,?3,?4)",
        params![
            id.as_str(),
            lab.as_str(),
            parent.map(FolderId::as_str),
            name
        ],
    )?;
    get_folder(tx, lab, &id)
}
pub(super) fn insert_document(
    tx: &Transaction<'_>,
    lab: &LabId,
    folder: Option<&FolderId>,
    name: &str,
    payload: &Payload,
    quota: u64,
) -> Result<Document> {
    valid_name(name)?;
    payload.validate()?;
    ensure_lab(tx, lab)?;
    parent_depth(tx, lab, folder, None)?;
    entity_capacity(tx, lab)?;
    unique_name(tx, lab, folder, name, None, None)?;
    let id = DocumentId::parse(random_id(tx, "doc-")?)?;
    charge_archive(tx, lab, payload.bytes.len(), quota)?;
    let revision = revision_id(&id, None, payload)?;
    tx.execute(
        "INSERT INTO documents(id,lab_id,folder_id,name,head_revision) VALUES(?1,?2,?3,?4,?5)",
        params![
            id.as_str(),
            lab.as_str(),
            folder.map(FolderId::as_str),
            name,
            revision.as_str()
        ],
    )?;
    insert_revision(tx, &id, &revision, None, 1, payload)?;
    get_document(tx, lab, &id)
}
