//! One immutable original file per imported package; sequence records carry references only.
use crate::documents::workspace::{MAX_ATTACHMENTS, WorkspaceAttachment};
use collagene_model::{Error, Molecule};
use serde::de::{Error as _, MapAccess, Visitor};
use std::{collections::BTreeMap, fmt};

pub const KIND: &str = "collagene-original-source-v2";
pub type Files = BTreeMap<String, WorkspaceAttachment>;
pub const RECORD_INDEX_KEY: &str = "source:original:record_index";
fn bad(message: &str) -> Error {
    Error::Format(message.into())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Format {
    CollageneXml,
    Xdna,
    Geneious,
    Benchling,
}
impl Format {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::CollageneXml => "collagene-xml",
            Self::Xdna => "xdna",
            Self::Geneious => "geneious",
            Self::Benchling => "benchling-api-v2",
        }
    }
    fn parse(value: &str) -> Result<Self, Error> {
        match value {
            "collagene-xml" => Ok(Self::CollageneXml),
            "xdna" => Ok(Self::Xdna),
            "geneious" => Ok(Self::Geneious),
            "benchling-api-v2" => Ok(Self::Benchling),
            _ => Err(Error::Unsupported(
                "unsupported original source format".into(),
            )),
        }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Binding<'a> {
    pub hash: &'a str,
    pub format: Format,
    pub record_index: usize,
}
pub fn binding(molecule: &Molecule) -> Result<Option<Binding<'_>>, Error> {
    if [
        "legacy:original_base64",
        "legacy:format",
        "legacy:source_blake3",
        "legacy:record_index",
        "source:geneious:original_base64",
        "source:geneious:original_blake3",
        "source:benchling:original_base64",
        "source:benchling:original_blake3",
    ]
    .iter()
    .any(|key| molecule.metadata.contains_key(*key))
    {
        return Err(Error::Unsupported(
            "unsupported original source encoding".into(),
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
    let format = Format::parse(
        molecule
            .metadata
            .get(super::KIND_KEY)
            .ok_or_else(|| bad("missing original source format"))?,
    )?;
    let record_index = molecule
        .metadata
        .get(RECORD_INDEX_KEY)
        .and_then(|value| value.parse::<usize>().ok())
        .filter(|index| *index < super::MAX_RECORDS)
        .ok_or_else(|| bad("invalid original source record"))?;
    if hash.len() != 64 || !hash.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        return Err(bad("invalid original source binding"));
    }
    Ok(Some(Binding {
        hash,
        format,
        record_index,
    }))
}
/// Attach only a reference. The immutable bytes belong to the import package.
pub fn attach(
    molecule: &mut Molecule,
    hash: &str,
    format: Format,
    index: usize,
) -> Result<(), Error> {
    binding(molecule)?;
    if index >= super::MAX_RECORDS
        || hash.len() != 64
        || !hash.bytes().all(|byte| byte.is_ascii_hexdigit())
    {
        return Err(bad("invalid original source binding"));
    }
    molecule
        .metadata
        .insert(super::KIND_KEY.into(), format.as_str().into());
    molecule
        .metadata
        .insert(super::SOURCE_HASH_KEY.into(), hash.into());
    molecule
        .metadata
        .insert(RECORD_INDEX_KEY.into(), index.to_string());
    binding(molecule)?;
    Ok(())
}
pub fn has_format(molecule: &Molecule, format: Format) -> bool {
    binding(molecule)
        .ok()
        .flatten()
        .is_some_and(|binding| binding.format == format)
}

pub fn package(bytes: &[u8]) -> Files {
    BTreeMap::from([(
        blake3::hash(bytes).to_hex().to_string(),
        WorkspaceAttachment {
            kind: KIND.into(),
            name: "Original sequence input".into(),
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
        if file.kind != KIND {
            return Err(Error::Unsupported(
                "unsupported original source package".into(),
            ));
        }
        if file.media_type != "application/octet-stream"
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
    let binding = binding(molecule)?.ok_or_else(|| bad("no original input retained"))?;
    let hash = binding.hash;
    let file = files
        .get(hash)
        .ok_or_else(|| bad("original input is unavailable"))?;
    if file.kind != KIND {
        return Err(Error::Unsupported(
            "unsupported original source package".into(),
        ));
    }
    if file.media_type != "application/octet-stream"
        || file.bytes.len() > super::super::sequence::MAX_IMPORT_BYTES
        || blake3::hash(&file.bytes).to_hex().as_str() != hash
    {
        return Err(bad("original source does not match its binding"));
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
        if let Some(binding) = binding(molecule)? {
            let hash = binding.hash;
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
    if let Some(binding) = binding(molecule)? {
        let hash = binding.hash;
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
pub fn publication_records(format: Format, bytes: &[u8]) -> Result<(Vec<Molecule>, bool), Error> {
    if matches!(format, Format::Benchling | Format::Geneious) {
        let report = match format {
            Format::Benchling => crate::formats::benchling::try_import(bytes)?,
            Format::Geneious => crate::formats::geneious::try_import(bytes)?,
            _ => unreachable!(),
        }
        .ok_or_else(|| bad("unsupported original source profile"))?;
        let key = if format == Format::Benchling {
            "source:benchling:unmapped_field_count"
        } else {
            "source:geneious:unsupported_document_records"
        };
        let unmapped = report
            .molecules
            .iter()
            .any(|molecule| molecule.metadata.get(key).is_none_or(|value| value != "0"));
        return Ok((report.molecules, unmapped));
    }
    if format == Format::Xdna {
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
