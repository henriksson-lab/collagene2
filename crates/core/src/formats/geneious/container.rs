//! Measured single-member ZIP profile. No filesystem paths are ever opened.
use super::{bad, unsupported};
use collagene_model::Error;
use std::io::Read;

pub(super) const MAX_XML_BYTES: usize = 16 << 20;
fn u16_at(bytes: &[u8], offset: usize) -> Result<u16, Error> {
    let raw = bytes
        .get(offset..offset + 2)
        .ok_or_else(|| bad("truncated ZIP field"))?;
    Ok(u16::from_le_bytes([raw[0], raw[1]]))
}
fn u32_at(bytes: &[u8], offset: usize) -> Result<u32, Error> {
    let raw = bytes
        .get(offset..offset + 4)
        .ok_or_else(|| bad("truncated ZIP field"))?;
    Ok(u32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]))
}
fn signature(bytes: &[u8], at: usize, expected: &[u8]) -> bool {
    bytes.get(at..at + expected.len()) == Some(expected)
}

/// None means this is not the positively named Geneious ZIP profile. A named
/// candidate is validated fully; malformed candidates never fall through.
pub(super) fn decode(bytes: &[u8]) -> Result<Option<Vec<u8>>, Error> {
    if !bytes.starts_with(b"PK\x03\x04") || bytes.len() < 30 {
        return Ok(None);
    }
    let name_len = u16_at(bytes, 26)? as usize;
    let name = bytes
        .get(30..30 + name_len)
        .ok_or_else(|| bad("truncated ZIP name"))?;
    if !name.ends_with(b".geneious") {
        return Ok(None);
    }
    if bytes.len() > super::MAX_IMPORT_BYTES || name_len > 1024 {
        return Err(Error::TooLarge);
    }
    if name.is_empty() || name.iter().any(|b| matches!(b, 0 | b'/' | b'\\' | b':')) {
        return Err(bad("Geneious member must have a plain filename"));
    }
    std::str::from_utf8(name).map_err(|_| bad("Geneious member filename is not UTF-8"))?;
    let end = bytes
        .len()
        .checked_sub(22)
        .ok_or_else(|| bad("missing ZIP directory"))?;
    if !signature(bytes, end, b"PK\x05\x06")
        || u16_at(bytes, end + 4)? != 0
        || u16_at(bytes, end + 6)? != 0
        || u16_at(bytes, end + 8)? != 1
        || u16_at(bytes, end + 10)? != 1
        || u16_at(bytes, end + 20)? != 0
    {
        return Err(unsupported(
            "only the measured single-member, single-disk ZIP profile is supported",
        ));
    }
    let directory = u32_at(bytes, end + 16)? as usize;
    let directory_len = u32_at(bytes, end + 12)? as usize;
    if directory.checked_add(directory_len) != Some(end)
        || !signature(bytes, directory, b"PK\x01\x02")
        || directory_len < 46
    {
        return Err(bad("ZIP directory does not close exactly"));
    }
    let flags = u16_at(bytes, directory + 8)?;
    let method = u16_at(bytes, directory + 10)?;
    let crc = u32_at(bytes, directory + 16)?;
    let compressed = u32_at(bytes, directory + 20)? as usize;
    let expanded = u32_at(bytes, directory + 24)? as usize;
    let central_name_len = u16_at(bytes, directory + 28)? as usize;
    if expanded > MAX_XML_BYTES || compressed > super::MAX_IMPORT_BYTES {
        return Err(Error::TooLarge);
    }
    if flags & !0x080e != 0
        || !matches!(method, 0 | 8)
        || u16_at(bytes, directory + 30)? != 0
        || u16_at(bytes, directory + 32)? != 0
        || u16_at(bytes, directory + 34)? != 0
        || u32_at(bytes, directory + 42)? != 0
        || central_name_len != name_len
        || directory_len != 46 + name_len
        || bytes.get(directory + 46..end) != Some(name)
        || (u32_at(bytes, directory + 38)? >> 16) & 0xf000 == 0xa000
    {
        return Err(unsupported(
            "unsupported Geneious ZIP flags, extra fields or member layout",
        ));
    }
    if u16_at(bytes, 6)? != flags || u16_at(bytes, 8)? != method || u16_at(bytes, 28)? != 0 {
        return Err(bad("ZIP local and central fields disagree"));
    }
    let data_start = 30 + name_len;
    let data_end = data_start.checked_add(compressed).ok_or(Error::TooLarge)?;
    let compressed_bytes = bytes
        .get(data_start..data_end)
        .ok_or_else(|| bad("truncated ZIP data"))?;
    let has_descriptor = flags & 8 != 0;
    for (at, expected) in [(14, crc), (18, compressed as u32), (22, expanded as u32)] {
        let local = u32_at(bytes, at)?;
        if local != expected && !(has_descriptor && local == 0) {
            return Err(bad("ZIP local sizes or checksum disagree"));
        }
    }
    let close = if has_descriptor {
        let at = if signature(bytes, data_end, b"PK\x07\x08") {
            data_end + 4
        } else {
            data_end
        };
        if u32_at(bytes, at)? != crc
            || u32_at(bytes, at + 4)? as usize != compressed
            || u32_at(bytes, at + 8)? as usize != expanded
        {
            return Err(bad("invalid ZIP data descriptor"));
        }
        at + 12
    } else {
        data_end
    };
    if close != directory {
        return Err(bad("ZIP has hidden or overlapping member data"));
    }
    let xml = if method == 0 {
        if compressed != expanded {
            return Err(bad("stored ZIP size mismatch"));
        }
        compressed_bytes.to_vec()
    } else {
        let mut decoder = flate2::read::DeflateDecoder::new(compressed_bytes);
        let mut xml = Vec::with_capacity(expanded.min(65536));
        decoder
            .by_ref()
            .take(expanded as u64 + 1)
            .read_to_end(&mut xml)
            .map_err(|e| bad(format!("invalid Geneious deflate stream: {e}")))?;
        if xml.len() != expanded || decoder.total_in() as usize != compressed {
            return Err(bad(
                "ZIP expanded size or compressed stream closure mismatch",
            ));
        }
        xml
    };
    if crc32fast::hash(&xml) != crc {
        return Err(bad("Geneious ZIP CRC mismatch"));
    }
    Ok(Some(xml))
}
