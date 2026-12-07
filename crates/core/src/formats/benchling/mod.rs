//! Original bounded Benchling REST API-v2 sequence-response import, not ELN or stock migration.
mod json;
mod projection;
use crate::{
    encoding::bounded_json,
    formats::sequence::{ImportReport, MAX_IMPORT_BYTES},
};
use base64::{Engine as _, engine::general_purpose::STANDARD};
use collagene_model::{Alphabet, Error, Molecule};
use projection::{View, object, text};
use serde_json::{Map, Value};
use std::collections::BTreeSet;

pub const PROFILE: &str = "benchling-api-v2-sequence-reference-1";
pub const MAX_SOURCE_BYTES: usize = 2 * 1024 * 1024;
pub const MAX_RECORDS: usize = 100;
pub const ORIGINAL_BASE64_KEY: &str = "source:benchling:original_base64";
const ORIGINAL_HASH_KEY: &str = "source:benchling:original_blake3";
const SCOPE: &str = "Benchling API-v2 supplied sequence response only. Source IDs, annotations and links are documentary, not authenticated lineage, native material, chemical state, verified preparation or experimental results. Primers/tails, translations, parts and history are not reconstructed. Only the supplied response/page is imported; no whole-workspace or collection completeness is asserted.";
fn bad(message: impl Into<String>) -> Error {
    Error::Format(format!("Benchling API-v2: {}", message.into()))
}
fn unsupported(message: impl Into<String>) -> Error {
    Error::Unsupported(format!("Benchling API-v2: {}", message.into()))
}

/// Positively identify the documented endpoint path without fetching it. IDs and
/// URLs are documentary strings, never credentials, provider verification or IO.
fn url_alphabet(url: &str, id: &str) -> Result<Alphabet, Error> {
    if url.len() > 4096 {
        return Err(Error::TooLarge);
    }
    let remainder = url
        .strip_prefix("https://")
        .ok_or_else(|| bad("apiURL must name the documented HTTPS v2 endpoint"))?;
    let (host, path) = remainder
        .split_once('/')
        .ok_or_else(|| bad("apiURL has no endpoint path"))?;
    if !(host == "benchling.com" || host.ends_with(".benchling.com"))
        || host
            .split('.')
            .any(|label| label.is_empty() || label.starts_with('-') || label.ends_with('-'))
        || !host
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'-'))
    {
        return Err(bad("apiURL does not identify a Benchling host"));
    }
    for (prefix, alphabet) in [
        ("api/v2/dna-sequences/", Alphabet::Dna),
        ("api/v2/rna-sequences/", Alphabet::Rna),
    ] {
        if path.strip_prefix(prefix) == Some(id) {
            return Ok(alphabet);
        }
    }
    Err(unsupported(
        "apiURL version/entity/ID is not the selected sequence-response profile",
    ))
}
fn records(
    value: &Value,
) -> Result<Option<(Alphabet, Vec<&Map<String, Value>>, bool, BTreeSet<String>)>, Error> {
    let Some(root) = value.as_object() else {
        return Ok(None);
    };
    let dna = root.contains_key("dnaSequences");
    let rna = root.contains_key("rnaSequences");
    if dna && rna {
        return Err(bad("mixed DNA/RNA response wrappers"));
    }
    if dna || rna {
        let key = if dna { "dnaSequences" } else { "rnaSequences" };
        let values = root[key]
            .as_array()
            .ok_or_else(|| bad("sequence wrapper must contain an array"))?;
        if values.is_empty() {
            return Err(bad("response contains no sequence records"));
        }
        if values.len() > MAX_RECORDS {
            return Err(Error::TooLarge);
        }
        let mut extra = BTreeSet::new();
        for k in root
            .keys()
            .filter(|k| k.as_str() != key && k.as_str() != "nextToken")
        {
            extra.insert(format!("wrapper:{k}"));
        }
        let more = match root.get("nextToken") {
            None => false,
            Some(Value::String(token)) if token.len() <= 4096 => !token.is_empty(),
            _ => return Err(bad("nextToken must be the documented bounded string")),
        };
        let rows = values.iter().map(object).collect::<Result<Vec<_>, _>>()?;
        return Ok(Some((
            if dna { Alphabet::Dna } else { Alphabet::Rna },
            rows,
            more,
            extra,
        )));
    }
    if let Some(url) = root.get("apiURL").and_then(Value::as_str) {
        // A DNA-like arbitrary/internal JSON object is never a positive profile.
        if !url.contains("/api/") || !url.contains("benchling.com") {
            return Ok(None);
        }
        let alphabet = url_alphabet(url, text(root, "id")?)?;
        return Ok(Some((alphabet, vec![root], false, BTreeSet::new())));
    }
    Ok(None)
}
fn admitted(value: &Value) -> Result<Option<(Vec<View<'_>>, bool, BTreeSet<String>)>, Error> {
    let Some((alphabet, rows, more, extra)) = records(value)? else {
        return Ok(None);
    };
    let mut views = Vec::with_capacity(rows.len());
    let mut features = 0usize;
    for row in rows {
        let view = View::admit(row, alphabet)?;
        if let Some(url) = row.get("apiURL") {
            if url_alphabet(
                url.as_str().ok_or_else(|| bad("nonstring apiURL"))?,
                view.id,
            )? != alphabet
            {
                return Err(bad("apiURL alphabet differs from wrapper"));
            }
        }
        features += view.annotations.map_or(0, Vec::len);
        if features > 4096 {
            return Err(Error::TooLarge);
        }
        views.push(view);
    }
    Ok(Some((views, more, extra)))
}
/// Positive content dispatch. Unknown JSON is not decoded as a native Molecule or
/// workspace, and no returning-filter omission supplies topology or coordinates.
pub fn try_import(bytes: &[u8]) -> Result<Option<ImportReport>, Error> {
    let first = bytes.iter().copied().find(|b| !b.is_ascii_whitespace());
    if first != Some(b'{') {
        return Ok(None);
    }
    let value = json::parse(bytes)?;
    let Some((views, more, mut unmapped)) = admitted(&value)? else {
        return Ok(None);
    };
    let encoded_len = bytes
        .len()
        .div_ceil(3)
        .checked_mul(4)
        .ok_or(Error::TooLarge)?;
    let retention = encoded_len
        .checked_add(512)
        .and_then(|n| n.checked_mul(views.len()))
        .ok_or(Error::TooLarge)?;
    if retention > MAX_IMPORT_BYTES {
        return Err(Error::TooLarge);
    }
    let mut report = ImportReport {
        sources: Default::default(),
        molecules: Vec::with_capacity(views.len()),
        warnings: vec![SCOPE.into()],
    };
    let mut unresolved = 0;
    let mut lower_case = false;
    for (ordinal, view) in views.iter().enumerate() {
        lower_case |= view.bases.bytes().any(|b| b.is_ascii_lowercase());
        let (mut molecule, count, extra) = view.project()?;
        unresolved += count;
        unmapped.extend(extra);
        molecule
            .metadata
            .insert("source:format".into(), PROFILE.into());
        molecule.metadata.insert(
            "source:benchling:record_ordinal".into(),
            ordinal.to_string(),
        );
        molecule
            .metadata
            .insert("source:benchling:scope".into(), SCOPE.into());
        report.molecules.push(molecule);
    }
    if more {
        report.warnings.push("A nonempty nextToken states further source pages exist; this import does not fetch or include them.".into());
    }
    if lower_case {
        report.warnings.push("Sequence letter case was normalized; exact original case remains in the retained response.".into());
    }
    if unresolved > 0 {
        report.warnings.push(format!("{unresolved} source annotations retain unresolved direction/equal-endpoint geometry; exact source coordinates remain in their qualifiers."));
    }
    if !unmapped.is_empty() {
        let fields = unmapped
            .iter()
            .take(16)
            .map(String::as_str)
            .collect::<Vec<_>>()
            .join(", ");
        report.warnings.push(format!("Unmapped source fields retained only in the exact original response: {fields}. No associated objects, primer/annealing domains, ELN content, history or chemistry are reconstructed."));
        if unmapped.len() > 16 {
            report.warnings.push(format!(
                "{} more unmapped field names remain in the original response.",
                unmapped.len() - 16
            ));
        }
    }
    // This describes the complete retained response, including every projected
    // record. Publication recomputes it from original bytes rather than trusting
    // mutable molecule metadata as permission to expose foreign objects.
    let unmapped_count = unmapped.len().to_string();
    for molecule in &mut report.molecules {
        molecule.metadata.insert(
            "source:benchling:unmapped_field_count".into(),
            unmapped_count.clone(),
        );
    }
    // ALL repeated exact originals are admitted before base64 encoding/cloning.
    report.validate_bounds()?;
    if bounded_json::size(&report, MAX_IMPORT_BYTES)?
        .checked_add(retention)
        .is_none_or(|n| n > MAX_IMPORT_BYTES)
    {
        return Err(Error::TooLarge);
    }
    let encoded = STANDARD.encode(bytes);
    let hash = blake3::hash(bytes).to_hex().to_string();
    let last = report.molecules.len() - 1;
    let mut attachment = Some(encoded);
    for (index, molecule) in report.molecules.iter_mut().enumerate() {
        let source = if index == last {
            attachment
                .take()
                .ok_or_else(|| bad("missing admitted original"))?
        } else {
            attachment
                .as_ref()
                .ok_or_else(|| bad("missing admitted original"))?
                .clone()
        };
        molecule.metadata.insert(ORIGINAL_BASE64_KEY.into(), source);
        molecule
            .metadata
            .insert(ORIGINAL_HASH_KEY.into(), hash.clone());
    }
    report.validate_bounds()?;
    Ok(Some(report))
}
pub fn import_api_v2(bytes: &[u8]) -> Result<ImportReport, Error> {
    try_import(bytes)?.ok_or_else(|| unsupported("no documented DNA/RNA v2 response marker"))
}
/// Integrity and profile admission, not authenticity. Metadata and a matching
/// checksum never establish a provider account, current sequence or native state.
pub fn original_bytes(molecule: &Molecule) -> Result<Vec<u8>, Error> {
    let encoded = molecule
        .metadata
        .get(ORIGINAL_BASE64_KEY)
        .ok_or_else(|| bad("no retained original response"))?;
    if encoded.len() > MAX_SOURCE_BYTES.div_ceil(3) * 4 {
        return Err(Error::TooLarge);
    }
    let bytes = STANDARD
        .decode(encoded)
        .map_err(|_| bad("invalid original base64"))?;
    if bytes.len() > MAX_SOURCE_BYTES {
        return Err(Error::TooLarge);
    }
    let hash = molecule
        .metadata
        .get(ORIGINAL_HASH_KEY)
        .ok_or_else(|| bad("missing original checksum"))?;
    if blake3::hash(&bytes).to_hex().as_str() != hash {
        return Err(bad("original checksum mismatch"));
    }
    if admitted(&json::parse(&bytes)?)?.is_none() {
        return Err(bad("original is not the selected response profile"));
    }
    Ok(bytes)
}
