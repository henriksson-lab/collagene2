//! Bounded ZIP framing for measured Geneious documents and folder exports.
//! All names are display paths; no member is extracted to the filesystem.
use super::{bad, unsupported};
use collagene_model::Error;
use std::{collections::BTreeSet, io::Read};

pub(super) const MAX_XML_BYTES: usize = 16 << 20;
const MAX_MEMBERS: usize = 1000;
pub(super) struct Member {
    pub name: String,
    pub xml: Vec<u8>,
}
#[derive(Default)]
struct Budget {
    expanded: usize,
    members: usize,
}
fn u16_at(bytes: &[u8], offset: usize) -> Result<u16, Error> {
    Ok(u16::from_le_bytes(
        bytes
            .get(offset..offset + 2)
            .ok_or_else(|| bad("truncated ZIP field"))?
            .try_into()
            .unwrap(),
    ))
}
fn u32_at(bytes: &[u8], offset: usize) -> Result<u32, Error> {
    Ok(u32::from_le_bytes(
        bytes
            .get(offset..offset + 4)
            .ok_or_else(|| bad("truncated ZIP field"))?
            .try_into()
            .unwrap(),
    ))
}
fn signature(bytes: &[u8], at: usize, expected: &[u8]) -> bool {
    bytes.get(at..at + expected.len()) == Some(expected)
}
fn safe_name(bytes: &[u8]) -> Result<String, Error> {
    let name = std::str::from_utf8(bytes).map_err(|_| bad("Geneious member name is not UTF-8"))?;
    if name.is_empty()
        || name.len() > 4096
        || name.starts_with('/')
        || name.contains(['\\', ':'])
        || name.chars().any(char::is_control)
        || name
            .trim_end_matches('/')
            .split('/')
            .any(|p| p.is_empty() || matches!(p, "." | ".."))
    {
        return Err(bad("invalid Geneious member path"));
    }
    Ok(name.into())
}
/// Positive dispatch uses the entire bounded directory, not just its first entry.
pub(super) fn decode(bytes: &[u8]) -> Result<Option<Vec<Member>>, Error> {
    if !bytes.starts_with(b"PK\x03\x04") || bytes.len() < 30 {
        return Ok(None);
    }
    let mut budget = Budget::default();
    members(bytes, &mut budget, 0, None)
}
fn members(
    bytes: &[u8],
    budget: &mut Budget,
    depth: usize,
    source: Option<&str>,
) -> Result<Option<Vec<Member>>, Error> {
    if bytes.len() > super::MAX_IMPORT_BYTES || depth > 3 {
        return Err(Error::TooLarge);
    }
    let end = bytes
        .len()
        .checked_sub(22)
        .ok_or_else(|| bad("missing ZIP directory"))?;
    if !signature(bytes, end, b"PK\x05\x06") {
        return Ok(None);
    }
    let count = u16_at(bytes, end + 10)? as usize;
    if u16_at(bytes, end + 4)? != 0
        || u16_at(bytes, end + 6)? != 0
        || u16_at(bytes, end + 8)? as usize != count
        || count == 0
        || count > MAX_MEMBERS
        || u16_at(bytes, end + 20)? != 0
    {
        return Err(unsupported("unsupported Geneious ZIP directory"));
    }
    let directory = u32_at(bytes, end + 16)? as usize;
    let directory_len = u32_at(bytes, end + 12)? as usize;
    if directory.checked_add(directory_len) != Some(end) {
        return Err(bad("ZIP directory does not close exactly"));
    }
    let mut at = directory;
    let mut entries = Vec::new();
    let mut names = BTreeSet::new();
    let mut positive = false;
    for _ in 0..count {
        if !signature(bytes, at, b"PK\x01\x02") {
            return Err(bad("invalid ZIP member directory"));
        }
        let name_len = u16_at(bytes, at + 28)? as usize;
        let extra = u16_at(bytes, at + 30)? as usize;
        let comment = u16_at(bytes, at + 32)? as usize;
        let close = at
            .checked_add(46)
            .and_then(|n| n.checked_add(name_len))
            .and_then(|n| n.checked_add(extra))
            .and_then(|n| n.checked_add(comment))
            .ok_or(Error::TooLarge)?;
        if close > end {
            return Err(bad("truncated ZIP member directory"));
        }
        let name = safe_name(
            bytes
                .get(at + 46..at + 46 + name_len)
                .ok_or_else(|| bad("truncated ZIP name"))?,
        )?;
        positive |= name.ends_with(".geneious");
        if !names.insert(name.clone()) {
            return Err(bad("duplicate Geneious member path"));
        }
        entries.push((at, name));
        at = close;
    }
    if at != end {
        return Err(bad("ZIP directory member count mismatch"));
    }
    if !positive {
        return Ok(None);
    }
    budget.members = budget
        .members
        .checked_add(count)
        .filter(|n| *n <= MAX_MEMBERS)
        .ok_or(Error::TooLarge)?;
    let single = entries
        .iter()
        .filter(|(_, name)| !name.ends_with('/'))
        .count()
        == 1;
    let mut spans = Vec::new();
    let mut output = Vec::new();
    for (central, name) in entries {
        let flags = u16_at(bytes, central + 8)?;
        let method = u16_at(bytes, central + 10)?;
        let crc = u32_at(bytes, central + 16)?;
        let compressed = u32_at(bytes, central + 20)? as usize;
        let expanded = u32_at(bytes, central + 24)? as usize;
        let name_len = u16_at(bytes, central + 28)? as usize;
        let local = u32_at(bytes, central + 42)? as usize;
        if expanded > MAX_XML_BYTES || compressed > super::MAX_IMPORT_BYTES {
            return Err(Error::TooLarge);
        }
        if flags & !0x080e != 0
            || !matches!(method, 0 | 8)
            || u16_at(bytes, central + 30)? != 0
            || u16_at(bytes, central + 32)? != 0
            || u16_at(bytes, central + 34)? != 0
            || (u32_at(bytes, central + 38)? >> 16) & 0xf000 == 0xa000
        {
            return Err(unsupported(
                "unsupported Geneious ZIP flags, links or extra fields",
            ));
        }
        if !signature(bytes, local, b"PK\x03\x04")
            || u16_at(bytes, local + 6)? != flags
            || u16_at(bytes, local + 8)? != method
            || u16_at(bytes, local + 26)? as usize != name_len
            || u16_at(bytes, local + 28)? != 0
            || bytes.get(local + 30..local + 30 + name_len) != Some(name.as_bytes())
        {
            return Err(bad("ZIP local and central fields disagree"));
        }
        let start = local
            .checked_add(30)
            .and_then(|n| n.checked_add(name_len))
            .ok_or(Error::TooLarge)?;
        let data_end = start.checked_add(compressed).ok_or(Error::TooLarge)?;
        let data = bytes
            .get(start..data_end)
            .ok_or_else(|| bad("truncated ZIP member"))?;
        let descriptor = flags & 8 != 0;
        for (offset, expected) in [(14, crc), (18, compressed as u32), (22, expanded as u32)] {
            let value = u32_at(bytes, local + offset)?;
            if value != expected && !(descriptor && value == 0) {
                return Err(bad("ZIP local sizes or checksum disagree"));
            }
        }
        let close = if descriptor {
            let at = if signature(bytes, data_end, b"PK\x07\x08") {
                data_end + 4
            } else {
                data_end
            };
            if u32_at(bytes, at)? != crc
                || u32_at(bytes, at + 4)? as usize != compressed
                || u32_at(bytes, at + 8)? as usize != expanded
            {
                return Err(bad("invalid ZIP descriptor"));
            }
            at + 12
        } else {
            data_end
        };
        if close > directory {
            return Err(bad("ZIP member overlaps its directory"));
        }
        spans.push((local, close));
        budget.expanded = budget
            .expanded
            .checked_add(expanded)
            .filter(|n| *n <= super::MAX_IMPORT_BYTES)
            .ok_or(Error::TooLarge)?;
        let decoded = if method == 0 {
            if compressed != expanded {
                return Err(bad("stored ZIP size mismatch"));
            }
            data.to_vec()
        } else {
            let mut decoder = flate2::read::DeflateDecoder::new(data);
            let mut decoded = Vec::with_capacity(expanded.min(65536));
            decoder
                .by_ref()
                .take(expanded as u64 + 1)
                .read_to_end(&mut decoded)
                .map_err(|e| bad(format!("invalid Geneious deflate stream: {e}")))?;
            if decoded.len() != expanded || decoder.total_in() as usize != compressed {
                return Err(bad("ZIP size or compressed stream closure mismatch"));
            }
            decoded
        };
        if crc32fast::hash(&decoded) != crc {
            return Err(bad("Geneious ZIP CRC mismatch"));
        }
        if name.ends_with('/') {
            if !decoded.is_empty() {
                return Err(bad("directory member contains data"));
            }
            continue;
        }
        if !name.ends_with(".geneious") {
            return Err(unsupported("non-Geneious file in sequence folder archive"));
        }
        if decoded.starts_with(b"PK\x03\x04") {
            let path = match source {
                Some(prefix) if !single => format!("{prefix}/{name}"),
                Some(prefix) => prefix.to_owned(),
                None => name.clone(),
            };
            let nested = members(&decoded, budget, depth + 1, Some(&path))?
                .ok_or_else(|| unsupported("unrecognized nested Geneious document"))?;
            output.extend(nested);
        } else {
            output.push(Member {
                name: match source {
                    Some(prefix) if !single => format!("{prefix}/{name}"),
                    Some(prefix) => prefix.to_owned(),
                    None => name,
                },
                xml: decoded,
            });
        }
    }
    spans.sort_unstable();
    let mut cursor = 0;
    for (start, end) in spans {
        if start != cursor {
            return Err(bad("ZIP has hidden or overlapping member data"));
        }
        cursor = end;
    }
    if cursor != directory {
        return Err(bad("ZIP member data does not close exactly"));
    }
    Ok(Some(output))
}
