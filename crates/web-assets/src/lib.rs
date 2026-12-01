//! Bounded build-time cleanup of generated browser assets.
#![forbid(unsafe_code)]
use std::{
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};
pub const MAX_HTML_BYTES: u64 = 8 * 1024 * 1024;
static SERIAL: AtomicU64 = AtomicU64::new(0);
#[derive(Debug)]
pub enum Error {
    Io(std::io::Error),
    UnsafePath,
    InvalidWasm,
    InvalidHtml,
    ChangedInput,
    TooLarge {
        input: String,
        observed: u64,
        limit: u64,
    },
    TooManyStagingEntries {
        observed: usize,
        limit: usize,
    },
}
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io(e) => write!(f, "asset filesystem operation failed: {e}"),
            Self::UnsafePath => f.write_str("asset path must be ordinary and contain no symlinks"),
            Self::InvalidWasm => f.write_str("invalid WebAssembly asset"),
            Self::InvalidHtml => f.write_str("invalid generated HTML reference"),
            Self::ChangedInput => f.write_str("asset changed during staging"),
            Self::TooLarge {
                input,
                observed,
                limit,
            } => write!(f, "asset {input}: {observed} bytes exceeds {limit}"),
            Self::TooManyStagingEntries { observed, limit } => {
                write!(f, "asset count {observed} exceeds {limit}")
            }
        }
    }
}
impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            _ => None,
        }
    }
}
impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e)
    }
}
type Result<T> = std::result::Result<T, Error>;
fn reparse(m: &fs::Metadata) -> bool {
    #[cfg(windows)]
    {
        use std::os::windows::fs::MetadataExt;
        if m.file_attributes() & 0x400 != 0 {
            return true;
        }
    }
    m.file_type().is_symlink()
}
fn directory(path: &Path) -> Result<()> {
    let m = fs::symlink_metadata(path)?;
    if reparse(&m) || !m.is_dir() {
        return Err(Error::UnsafePath);
    }
    Ok(())
}
fn read_file(path: &Path, limit: u64, label: &'static str) -> Result<Vec<u8>> {
    let before = fs::symlink_metadata(path)?;
    if reparse(&before) || !before.is_file() {
        return Err(Error::UnsafePath);
    }
    if before.len() > limit {
        return Err(Error::TooLarge {
            input: label.into(),
            observed: before.len(),
            limit,
        });
    }
    let f = File::open(path)?;
    let opened = f.metadata()?;
    if !opened.is_file() || opened.len() != before.len() {
        return Err(Error::ChangedInput);
    }
    let capacity = usize::try_from(before.len()).map_err(|_| Error::TooLarge {
        input: label.into(),
        observed: before.len(),
        limit: usize::MAX as u64,
    })?;
    let mut bytes = Vec::with_capacity(capacity.saturating_add(1));
    f.take(limit + 1).read_to_end(&mut bytes)?;
    if bytes.len() as u64 > limit {
        return Err(Error::TooLarge {
            input: label.into(),
            observed: bytes.len() as u64,
            limit,
        });
    }
    let after = fs::symlink_metadata(path)?;
    if reparse(&after)
        || !after.is_file()
        || bytes.len() as u64 != before.len()
        || after.len() != before.len()
        || before.modified().ok() != after.modified().ok()
    {
        return Err(Error::ChangedInput);
    }
    Ok(bytes)
}
fn tag_end(text: &[u8], start: usize) -> Option<usize> {
    let mut quote = None;
    for (i, &b) in text.iter().enumerate().skip(start) {
        match quote {
            Some(q) if b == q => quote = None,
            None if matches!(b, b'\'' | b'"') => quote = Some(b),
            None if b == b'>' => return Some(i),
            _ => (),
        }
    }
    None
}

struct Temp {
    path: PathBuf,
}
impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}
fn temporary(parent: &Path, label: &str) -> Result<Temp> {
    for _ in 0..1024 {
        let serial = SERIAL.fetch_add(1, Ordering::Relaxed);
        let path = parent.join(format!(".{label}-{}-{serial}", std::process::id()));
        match OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(_) => return Ok(Temp { path }),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e.into()),
        }
    }
    Err(Error::UnsafePath)
}
/// Remove only the optional, non-executable WebAssembly `name` custom section.
/// Core sections, exports, split metadata and target features remain byte-exact.
/// This keeps non-LTO development previews small without optimizing their code.
pub fn strip_debug_names(staging: &Path) -> Result<Vec<(String, u64, u64)>> {
    use base64::Engine;
    use sha2::{Digest, Sha384};
    use std::io::{Seek, SeekFrom};
    directory(staging)?;
    let root = fs::canonicalize(staging)?;
    let mut stripped = Vec::new();
    let mut integrity = Vec::new();
    for (index, entry) in fs::read_dir(&root)?.enumerate() {
        if index >= 4096 {
            return Err(Error::TooManyStagingEntries {
                observed: index + 1,
                limit: 4096,
            });
        }
        let entry = entry?;
        let name = entry.file_name();
        let Some(name) = name.to_str().filter(|s| s.ends_with(".wasm")) else {
            continue;
        };
        if !name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
        {
            return Err(Error::UnsafePath);
        }
        let path = entry.path();
        let before = fs::symlink_metadata(&path)?;
        if reparse(&before) || !before.is_file() {
            return Err(Error::UnsafePath);
        }
        if before.len() > 1024 * 1024 * 1024 {
            return Err(Error::TooLarge {
                input: name.to_string(),
                observed: before.len(),
                limit: 1024 * 1024 * 1024,
            });
        }
        let mut input = File::open(&path)?;
        let mut header = [0u8; 8];
        input.read_exact(&mut header)?;
        if &header != b"\0asm\x01\0\0\0" {
            return Err(Error::InvalidWasm);
        }
        let mut remove = Vec::new();
        let mut sections = 0usize;
        loop {
            let start = input.stream_position()?;
            if start == before.len() {
                break;
            }
            sections += 1;
            if sections > 10_000 {
                return Err(Error::InvalidWasm);
            }
            let mut id = [0u8; 1];
            input.read_exact(&mut id)?;
            let length = wasm_u32(&mut input)? as u64;
            let end = input
                .stream_position()?
                .checked_add(length)
                .filter(|n| *n <= before.len())
                .ok_or(Error::InvalidWasm)?;
            if id[0] == 0 {
                let name_length = wasm_u32(&mut input)? as u64;
                let at = input.stream_position()?;
                if name_length > end.saturating_sub(at) || at > end {
                    return Err(Error::InvalidWasm);
                }
                if name_length == 4 {
                    let mut custom = [0u8; 4];
                    input.read_exact(&mut custom)?;
                    if &custom == b"name" {
                        remove.push((start, end));
                    }
                }
            }
            input.seek(SeekFrom::Start(end))?;
        }
        if remove.is_empty() {
            continue;
        }
        let temp = temporary(&root, "wasm-names")?;
        let mut output = OpenOptions::new()
            .write(true)
            .truncate(true)
            .open(&temp.path)?;
        input.seek(SeekFrom::Start(0))?;
        let mut at = 0;
        for (start, end) in remove {
            copy_wasm_bytes(&mut input, &mut output, start - at)?;
            input.seek(SeekFrom::Start(end))?;
            at = end;
        }
        copy_wasm_bytes(&mut input, &mut output, before.len() - at)?;
        output.sync_all()?;
        let after = output.metadata()?.len();
        drop(output);
        drop(input);
        let unchanged = fs::symlink_metadata(&path)?;
        if reparse(&unchanged)
            || unchanged.len() != before.len()
            || unchanged.modified().ok() != before.modified().ok()
        {
            return Err(Error::ChangedInput);
        }
        fs::rename(&temp.path, &path)?;
        let mut digest = Sha384::new();
        let mut file = File::open(&path)?;
        let mut buffer = [0u8; 64 * 1024];
        loop {
            let n = file.read(&mut buffer)?;
            if n == 0 {
                break;
            }
            digest.update(&buffer[..n]);
        }
        integrity.push((
            name.to_owned(),
            format!(
                "sha384-{}",
                base64::engine::general_purpose::STANDARD.encode(digest.finalize())
            ),
        ));
        stripped.push((name.to_owned(), before.len(), after));
    }
    if !integrity.is_empty() {
        let path = root.join("index.html");
        let bytes = read_file(&path, MAX_HTML_BYTES, "index.html")?;
        let html = std::str::from_utf8(&bytes).map_err(|_| Error::InvalidHtml)?;
        let mut replacements = Vec::new();
        let mut cursor = 0;
        while let Some(offset) = html[cursor..].find("<link") {
            let start = cursor + offset;
            let end = tag_end(html.as_bytes(), start + 5).ok_or(Error::InvalidHtml)?;
            let tag = &html[start..=end];
            let attributes = link_attributes(tag)?;
            if let (Some(href), Some(sri)) = (
                attributes.iter().find(|a| a.0 == "href"),
                attributes.iter().find(|a| a.0 == "integrity"),
            ) {
                if let Some((_, hash)) = integrity
                    .iter()
                    .find(|(name, _)| tag[href.1..href.2].ends_with(name))
                {
                    replacements.push((start + sri.1, start + sri.2, hash.clone()));
                }
            }
            cursor = end + 1;
        }
        let mut html = html.to_owned();
        for (start, end, value) in replacements.into_iter().rev() {
            html.replace_range(start..end, &value);
        }
        if html.as_bytes() != bytes {
            let temp = temporary(&root, "wasm-integrity")?;
            {
                let mut file = OpenOptions::new()
                    .write(true)
                    .truncate(true)
                    .open(&temp.path)?;
                file.write_all(html.as_bytes())?;
                file.sync_all()?;
            }
            fs::rename(&temp.path, path)?;
        }
    }
    Ok(stripped)
}
fn wasm_u32(reader: &mut impl Read) -> Result<u32> {
    let mut value = 0u32;
    for shift in (0..35).step_by(7) {
        let mut b = [0u8; 1];
        reader.read_exact(&mut b)?;
        if shift == 28 && b[0] & 0xf0 != 0 {
            return Err(Error::InvalidWasm);
        }
        value |= u32::from(b[0] & 0x7f) << shift;
        if b[0] & 0x80 == 0 {
            return Ok(value);
        }
    }
    Err(Error::InvalidWasm)
}
fn copy_wasm_bytes(reader: &mut File, writer: &mut File, length: u64) -> Result<()> {
    if std::io::copy(&mut reader.take(length), writer)? != length {
        return Err(Error::InvalidWasm);
    }
    Ok(())
}
// Trunk emits quoted link attributes. Preserve every value except the matching
// WASM preload integrity value; stylesheet/JavaScript integrity stays untouched.
fn link_attributes(tag: &str) -> Result<Vec<(&str, usize, usize)>> {
    let b = tag.as_bytes();
    let mut at = 5;
    let mut out = Vec::new();
    while at < b.len() {
        while b.get(at).is_some_and(u8::is_ascii_whitespace) {
            at += 1;
        }
        if matches!(b.get(at), Some(b'>') | Some(b'/') | None) {
            break;
        }
        let start = at;
        while b
            .get(at)
            .is_some_and(|v| v.is_ascii_alphanumeric() || b"_:-".contains(v))
        {
            at += 1;
        }
        if at == start {
            return Err(Error::InvalidHtml);
        }
        let name = &tag[start..at];
        while b.get(at).is_some_and(u8::is_ascii_whitespace) {
            at += 1;
        }
        if b.get(at) != Some(&b'=') {
            continue;
        }
        at += 1;
        while b.get(at).is_some_and(u8::is_ascii_whitespace) {
            at += 1;
        }
        let quote = b
            .get(at)
            .copied()
            .filter(|v| matches!(v, b'\'' | b'"'))
            .ok_or(Error::InvalidHtml)?;
        at += 1;
        let value = at;
        while b.get(at).is_some_and(|v| *v != quote) {
            at += 1;
        }
        if at >= b.len() {
            return Err(Error::InvalidHtml);
        }
        out.push((name, value, at));
        at += 1;
    }
    Ok(out)
}
