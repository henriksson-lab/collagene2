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
/// Observed single plain-DNA section only. The descriptor stamp is opaque,
/// never interpreted as topology, methylation or strand chemistry.
pub(super) fn dna(bytes: &[u8], budget: &mut Budget) -> Result<String, Error> {
    budget.charge(bytes.len())?;
    let length = integer(bytes, 0)?;
    let sections = integer(bytes, 5)?;
    let lowercases = integer(bytes, 9)?;
    if sections != 1 || bytes.get(13) != Some(&1) {
        return Err(unsupported(
            "SnapGene compressed snapshot requires one measured plain-DNA section; multi-section/IUPAC/N-run patterns remain source-only",
        ));
    }
    if length == 0 || length > MAX_EXPANDED || lowercases > 4096 || integer(bytes, 14)? != length {
        return Err(Error::TooLarge);
    }
    let packed = length.div_ceil(4);
    let expected = 18usize
        .checked_add(packed)
        .and_then(|n| lowercases.checked_mul(8).and_then(|m| n.checked_add(m)))
        .ok_or(Error::TooLarge)?;
    if bytes.len() != expected {
        return Err(malformed("SnapGene compressed snapshot length mismatch"));
    }
    budget.expand(length)?;
    let mut result = Vec::with_capacity(length);
    for &value in &bytes[18..18 + packed] {
        let count = (length - result.len()).min(4);
        // A partial final byte is right aligned, as independently checked
        // against the 8355/2283-base standard-sequence pairs.
        for index in 0..count {
            result.push(b"GATC"[((value >> (2 * (count - index - 1))) & 3) as usize]);
        }
    }
    for offset in (18 + packed..bytes.len()).step_by(8) {
        let start = integer(bytes, offset)?;
        let end = integer(bytes, offset + 4)?;
        if start > end || end >= length {
            return Err(malformed("invalid compressed snapshot lowercase range"));
        }
        budget.charge(end - start + 1)?;
        result[start..=end].make_ascii_lowercase();
    }
    String::from_utf8(result).map_err(|_| malformed("non-ASCII compressed DNA"))
}
