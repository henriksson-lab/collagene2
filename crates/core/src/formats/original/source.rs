//! One immutable original file per imported package; sequence records carry references only.
use crate::documents::workspace::{WorkspaceAttachment, MAX_ATTACHMENTS};
use collagene_model::{Error, Molecule};
use serde::de::{Error as _, MapAccess, Visitor};
use std::{collections::BTreeMap, fmt};

pub const KIND: &str = "collagene-original-source-v1";
pub type Files = BTreeMap<String, WorkspaceAttachment>;
pub const RECORD_INDEX_KEY: &str = "legacy:record_index";
fn bad(message: &str) -> Error {
    Error::Format(message.into())
}

pub fn binding(molecule: &Molecule) -> Result<Option<(&str, usize)>, Error> {
    if molecule.metadata.contains_key("legacy:original_base64") {
        return Err(Error::Unsupported(
            "unsupported embedded Collagene original encoding".into(),
        ));
    }
    let fields = [super::SOURCE_HASH_KEY, super::KIND_KEY, RECORD_INDEX_KEY];
    if !fields
        .iter()
        .any(|key| molecule.metadata.contains_key(*key))
    {
        return Ok(None);
    }
    let hash = molecule
        .metadata
        .get(super::SOURCE_HASH_KEY)
        .ok_or_else(|| bad("missing original source hash"))?;
    let format = molecule
        .metadata
        .get(super::KIND_KEY)
        .ok_or_else(|| bad("missing original source format"))?;
    let index = molecule
        .metadata
        .get(RECORD_INDEX_KEY)
        .and_then(|value| value.parse::<usize>().ok())
        .filter(|index| *index < super::MAX_RECORDS)
        .ok_or_else(|| bad("invalid original source record"))?;
    if hash.len() != 64
        || !hash.bytes().all(|byte| byte.is_ascii_hexdigit())
        || !matches!(format.as_str(), "collagene-xml" | "xdna")
    {
        return Err(bad("invalid original source binding"));
    }
    Ok(Some((hash, index)))
}

pub fn package(bytes: &[u8]) -> Files {
    BTreeMap::from([(
        blake3::hash(bytes).to_hex().to_string(),
        WorkspaceAttachment {
            kind: KIND.into(),
            name: "Original Collagene input".into(),
            media_type: "application/octet-stream".into(),
            bytes: bytes.to_vec(),
        },
    )])
}

pub fn validate(files: &Files) -> Result<(), Error> {
    if files.len() > MAX_ATTACHMENTS {
        return Err(Error::TooLarge);
    }
    let mut total = 0usize;
    for (hash, file) in files {
        total = total.checked_add(file.bytes.len()).ok_or(Error::TooLarge)?;
        if file.kind != KIND
            || file.media_type != "application/octet-stream"
            || file.name.len() > 1024
            || file.name.chars().any(char::is_control)
            || blake3::hash(&file.bytes).to_hex().as_str() != hash
        {
            return Err(bad("invalid original source package"));
        }
    }
    if total > super::super::sequence::MAX_IMPORT_BYTES {
        return Err(Error::TooLarge);
    }
    Ok(())
}

/// Retained binary storage plus bounded descriptive metadata. This is accounting,
/// not format validation; workspace maps may contain other attachment kinds.
pub fn retained_bytes(files: &Files, limit: usize) -> Result<usize, Error> {
    let mut total = 0usize;
    for (hash, file) in files {
        total = total
            .checked_add(retained_file_bytes(hash, file, limit)?)
            .filter(|bytes| *bytes <= limit)
            .ok_or(Error::TooLarge)?;
    }
    Ok(total)
}

/// Admit a borrowed file before cloning or inserting it into a retained map.
pub fn retained_file_bytes(
    hash: &str,
    file: &WorkspaceAttachment,
    limit: usize,
) -> Result<usize, Error> {
    let metadata = crate::encoding::bounded_json::size(
        &(hash, &file.kind, &file.name, &file.media_type),
        limit,
    )?;
    file.bytes
        .len()
        .checked_add(metadata)
        .filter(|bytes| *bytes <= limit)
        .ok_or(Error::TooLarge)
}

pub fn original<'a>(molecule: &Molecule, files: &'a Files) -> Result<&'a [u8], Error> {
    let (hash, _) =
        binding(molecule)?.ok_or_else(|| bad("no original Collagene input retained"))?;
    let file = files
        .get(hash)
        .ok_or_else(|| bad("original Collagene input is unavailable"))?;
    if file.kind != KIND
        || file.media_type != "application/octet-stream"
        || file.bytes.len() > super::super::sequence::MAX_IMPORT_BYTES
        || blake3::hash(&file.bytes).to_hex().as_str() != hash
    {
        return Err(bad("original Collagene source does not match its binding"));
    }
    Ok(&file.bytes)
}

/// Check a collection's references while hashing each shared file only once.
pub fn validate_references<'a>(
    molecules: impl IntoIterator<Item = &'a Molecule>,
    files: &Files,
) -> Result<(), Error> {
    let mut checked = std::collections::BTreeSet::new();
    for molecule in molecules {
        if let Some((hash, _)) = binding(molecule)? {
            if checked.insert(hash) {
                original(molecule, files)?;
            }
        }
    }
    Ok(())
}

/// Borrow just this document's source without cloning another project's bytes.
pub fn required<'a>(
    molecule: &Molecule,
    files: &'a Files,
) -> Result<BTreeMap<&'a str, &'a WorkspaceAttachment>, Error> {
    let mut selected = BTreeMap::new();
    if let Some((hash, _)) = binding(molecule)? {
        original(molecule, files)?;
        let (key, file) = files
            .get_key_value(hash)
            .ok_or_else(|| bad("missing original source"))?;
        selected.insert(key.as_str(), file);
    }
    Ok(selected)
}

pub fn merge(target: &mut Files, sources: Files) -> Result<(), Error> {
    validate(&sources)?;
    for (hash, file) in &sources {
        if target.get(hash).is_some_and(|old| {
            old.kind != file.kind || old.media_type != file.media_type || old.bytes != file.bytes
        }) {
            return Err(bad(
                "original source attachment conflicts with retained data",
            ));
        }
    }
    if target
        .keys()
        .chain(sources.keys())
        .collect::<std::collections::BTreeSet<_>>()
        .len()
        > MAX_ATTACHMENTS
    {
        return Err(Error::TooLarge);
    }
    for (hash, file) in sources {
        target.entry(hash).or_insert(file);
    }
    Ok(())
}

pub fn deserialize<'de, D: serde::Deserializer<'de>>(deserializer: D) -> Result<Files, D::Error> {
    struct Sources;
    impl<'de> Visitor<'de> for Sources {
        type Value = Files;
        fn expecting(&self, formatter: &mut fmt::Formatter) -> fmt::Result {
            formatter.write_str("a bounded original-file map")
        }
        fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Files, A::Error> {
            let mut files = Files::new();
            while let Some((hash, file)) = map.next_entry::<String, WorkspaceAttachment>()? {
                if files.len() >= MAX_ATTACHMENTS || files.insert(hash, file).is_some() {
                    return Err(A::Error::custom("invalid original-file map"));
                }
            }
            Ok(files)
        }
    }
    deserializer.deserialize_map(Sources)
}

/// Inspect the actual indivisible source container for publication scope. Mutable
/// metadata counts and human-readable warnings never authorize disclosure.
#[cfg(not(target_arch = "wasm32"))]
pub fn publication_records(bytes: &[u8]) -> Result<(Vec<Molecule>, bool), Error> {
    if super::is_xdna(bytes) {
        let report = super::import_xdna(bytes, "Original XDNA")?;
        return Ok((report.molecules, false));
    }
    let report = super::collagene_lower_strand::import_with_policy(
        bytes,
        super::collagene_lower_strand::ReferencePolicy::AllowLowerOnly,
    )?;
    let doc = super::xml(bytes)?;
    let mut unmapped = false;
    for node in doc.descendants() {
        if node.is_comment()
            || node.is_pi()
            || (node.is_text() && node.text().is_some_and(|text| !text.trim().is_empty()))
        {
            unmapped = true;
        }
        if !node.is_element() {
            continue;
        }
        let tag = node.tag_name().name();
        if !matches!(
            tag,
            "madgene" | "f" | "oneseq" | "sequence" | "annotation" | "primer"
        ) {
            unmapped = true;
        }
        let known = super::known_attributes(tag);
        if node
            .attributes()
            .any(|attribute| !known.contains(&attribute.name()))
        {
            unmapped = true;
        }
        if matches!(tag, "sequence" | "annotation" | "primer")
            && node.children().any(|child| child.is_element())
        {
            unmapped = true;
        }
    }
    Ok((report.molecules, unmapped))
}
