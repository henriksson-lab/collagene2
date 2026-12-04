//! Measured compression subsets; no external process and no unchecked dictionary allocation.
use super::{malformed, unsupported};
use collagene_model::Error;
use lzma_rust2::{Action, Status, XzStream};

pub(super) const MAX_EXPANDED: usize = 8 << 20;
const MAX_WORK: usize = 32 << 20;
const MAX_XZ_MEMORY_KIB: u32 = 16 * 1024;
#[derive(Default)]
pub(super) struct Budget {
    expanded: usize,
    work: usize,
    packets: usize,
}
impl Budget {
    pub(super) fn charge(&mut self, bytes: usize) -> Result<(), Error> {
        self.work = self
            .work
            .checked_add(bytes)
            .filter(|n| *n <= MAX_WORK)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    pub(super) fn expand(&mut self, bytes: usize) -> Result<(), Error> {
        self.expanded = self
            .expanded
            .checked_add(bytes)
            .filter(|n| *n <= MAX_EXPANDED)
            .ok_or(Error::TooLarge)?;
        self.charge(bytes)
    }
    pub(super) fn packet(&mut self) -> Result<(), Error> {
        self.packets += 1;
        if self.packets > 4096 {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}

pub(super) fn xz(bytes: &[u8], budget: &mut Budget) -> Result<Vec<u8>, Error> {
    if bytes.len() > 1 << 20 {
        return Err(Error::TooLarge);
    }
    budget.charge(bytes.len())?;
    // The library checks each block's memory requirement before constructing its
    // LZMA dictionary; the limit is active from the very first process call.
    let mut decoder = XzStream::new_mem_limit(false, MAX_XZ_MEMORY_KIB);
    let mut offset = 0;
    let mut output = Vec::new();
    loop {
        let mut block = [0u8; 4096];
        let step = decoder
            .process(&bytes[offset..], &mut block, Action::Finish)
            .map_err(|e| unsupported(format!("SnapGene bounded XZ decode: {e}")))?;
        offset += step.bytes_consumed;
        budget.expand(step.bytes_produced)?;
        if output
            .len()
            .checked_add(step.bytes_produced)
            .is_none_or(|n| n > 1 << 20)
        {
            return Err(Error::TooLarge);
        }
        output.extend_from_slice(&block[..step.bytes_produced]);
        if step.status == Status::StreamEnd {
            if offset != bytes.len() {
                return Err(malformed("trailing/concatenated SnapGene XZ data"));
            }
            return Ok(output);
        }
        if step.bytes_consumed == 0 && step.bytes_produced == 0 {
            return Err(malformed("truncated SnapGene XZ stream"));
        }
    }
}
fn integer(bytes: &[u8], offset: usize) -> Result<usize, Error> {
    Ok(u32::from_be_bytes(
        bytes
            .get(offset..offset + 4)
            .ok_or_else(|| malformed("truncated SnapGene compressed descriptor"))?
            .try_into()
            .unwrap(),
    ) as usize)
}
/// The section descriptor is shared by primary sequence and history payloads.
/// Its opaque stamp is never interpreted as topology or strand chemistry.
pub(super) fn dna(bytes: &[u8], budget: &mut Budget) -> Result<String, Error> {
    budget.charge(bytes.len())?;
    let length = integer(bytes, 0)?;
    let sections = integer(bytes, 5)?;
    let lowercases = integer(bytes, 9)?;
    if length == 0 || length > MAX_EXPANDED || sections == 0 || sections > 4096 || lowercases > 4096
    {
        return Err(Error::TooLarge);
    }
    budget.expand(length)?;
    let mut result = Vec::with_capacity(length);
    let mut offset = 13usize;
    for _ in 0..sections {
        let kind = *bytes
            .get(offset)
            .ok_or_else(|| malformed("missing compressed section marker"))?;
        let count = integer(bytes, offset + 1)?;
        offset = offset.checked_add(5).ok_or(Error::TooLarge)?;
        if count == 0 || result.len().checked_add(count).is_none_or(|n| n > length) {
            return Err(malformed("compressed section exceeds declared sequence"));
        }
        let packed = match kind {
            1 => count.div_ceil(4),
            2 => count.div_ceil(2),
            3 => 0,
            _ => return Err(unsupported("unknown SnapGene compressed sequence section")),
        };
        let end = offset.checked_add(packed).ok_or(Error::TooLarge)?;
        let data = bytes
            .get(offset..end)
            .ok_or_else(|| malformed("truncated compressed section"))?;
        match kind {
            1 => {
                for (i, &value) in data.iter().enumerate() {
                    let n = (count - i * 4).min(4);
                    for j in 0..n {
                        result.push(b"GATC"[((value >> (2 * (n - j - 1))) & 3) as usize]);
                    }
                }
            }
            2 => {
                for i in 0..count {
                    let code = if i % 2 == 0 {
                        data[i / 2] >> 4
                    } else {
                        data[i / 2] & 15
                    };
                    let base = match code {
                        4 => b'N',
                        5 => b'B',
                        6 => b'D',
                        7 => b'H',
                        8 => b'K',
                        9 => b'M',
                        10 => b'R',
                        11 => b'S',
                        12 => b'V',
                        13 => b'W',
                        14 => b'Y',
                        _ => return Err(malformed("invalid compressed IUPAC code")),
                    };
                    result.push(base);
                }
            }
            3 => result.resize(result.len() + count, b'N'),
            _ => unreachable!(),
        }
        offset = end;
    }
    if result.len() != length
        || offset.checked_add(lowercases.checked_mul(8).ok_or(Error::TooLarge)?)
            != Some(bytes.len())
    {
        return Err(malformed("SnapGene compressed sequence length mismatch"));
    }
    for at in (offset..bytes.len()).step_by(8) {
        let start = integer(bytes, at)?;
        let end = integer(bytes, at + 4)?;
        if start > end || end >= length {
            return Err(malformed("invalid compressed sequence lowercase range"));
        }
        budget.charge(end - start + 1)?;
        result[start..=end].make_ascii_lowercase();
    }
    String::from_utf8(result).map_err(|_| malformed("non-ASCII compressed DNA"))
}
