//! Bounded, checksummed current binary envelopes.
use super::schema::{
    AnalysisJob, CANDIDATE_SCHEMA_VERSION, ResourceProfile, WORKER_SCHEMA_VERSION,
};
use crate::formats::sequence::MAX_IMPORT_BYTES;
use collagene_model::Error;
use serde::{Deserialize, Serialize};

fn current_version(magic: &[u8; 4]) -> u16 {
    match magic {
        b"CGQ\0" | b"CGR\0" => WORKER_SCHEMA_VERSION,
        b"CGP\0" => CANDIDATE_SCHEMA_VERSION,
        b"CG2\0" => 2,
        _ => 1,
    }
}
pub(super) const HEADER: usize = 42;

pub const MAX_WORKSPACE_MESSAGE_BYTES: usize = 128 * 1024 * 1024;
struct BoundedPayload {
    bytes: Vec<u8>,
    limit: usize,
}
impl postcard::ser_flavors::Flavor for BoundedPayload {
    type Output = Vec<u8>;
    fn try_push(&mut self, byte: u8) -> Result<(), postcard::Error> {
        if self.bytes.len() >= self.limit {
            return Err(postcard::Error::SerializeBufferFull);
        }
        self.bytes.push(byte);
        Ok(())
    }
    fn try_extend(&mut self, bytes: &[u8]) -> Result<(), postcard::Error> {
        if bytes.len() > self.limit.saturating_sub(self.bytes.len()) {
            return Err(postcard::Error::SerializeBufferFull);
        }
        self.bytes.extend_from_slice(bytes);
        Ok(())
    }
    fn finalize(self) -> Result<Self::Output, postcard::Error> {
        Ok(self.bytes)
    }
}
struct PayloadCount {
    bytes: usize,
    limit: usize,
}
impl postcard::ser_flavors::Flavor for PayloadCount {
    type Output = usize;
    fn try_push(&mut self, _: u8) -> Result<(), postcard::Error> {
        self.try_extend(&[0])
    }
    fn try_extend(&mut self, bytes: &[u8]) -> Result<(), postcard::Error> {
        self.bytes = self
            .bytes
            .checked_add(bytes.len())
            .filter(|n| *n <= self.limit)
            .ok_or(postcard::Error::SerializeBufferFull)?;
        Ok(())
    }
    fn finalize(self) -> Result<usize, postcard::Error> {
        Ok(self.bytes)
    }
}
pub(super) fn payload_size<T: Serialize>(value: &T, limit: usize) -> Result<usize, Error> {
    postcard::serialize_with_flavor(value, PayloadCount { bytes: 0, limit }).map_err(|error| {
        match error {
            postcard::Error::SerializeBufferFull => Error::TooLarge,
            _ => Error::Format(error.to_string()),
        }
    })
}
pub(crate) fn encode<T: Serialize>(magic: &[u8; 4], value: &T) -> Result<Vec<u8>, Error> {
    encode_with_limit(magic, value, MAX_IMPORT_BYTES)
}
pub(super) fn encode_with_limit<T: Serialize>(
    magic: &[u8; 4],
    value: &T,
    maximum: usize,
) -> Result<Vec<u8>, Error> {
    let length = postcard::serialize_with_flavor(
        value,
        PayloadCount {
            bytes: 0,
            limit: maximum,
        },
    )
    .map_err(|error| match error {
        postcard::Error::SerializeBufferFull => Error::TooLarge,
        _ => Error::Format(error.to_string()),
    })?;
    let mut buffer = Vec::new();
    buffer
        .try_reserve_exact(length)
        .map_err(|_| Error::TooLarge)?;
    let payload = postcard::serialize_with_flavor(
        value,
        BoundedPayload {
            bytes: buffer,
            limit: maximum,
        },
    )
    .map_err(|error| {
        if matches!(error, postcard::Error::SerializeBufferFull) {
            Error::TooLarge
        } else {
            Error::Format(error.to_string())
        }
    })?;
    let mut bytes = Vec::with_capacity(HEADER + payload.len());
    bytes.extend_from_slice(magic);
    bytes.extend_from_slice(&current_version(magic).to_le_bytes());
    bytes.extend_from_slice(&(payload.len() as u32).to_le_bytes());
    bytes.extend_from_slice(blake3::hash(&payload).as_bytes());
    bytes.extend_from_slice(&payload);
    Ok(bytes)
}
fn envelope_info(
    magic: &[u8; 4],
    bytes: &[u8],
    frame_length: usize,
    maximum: usize,
) -> Result<(u16, usize), Error> {
    if bytes.len() < HEADER || &bytes[..4] != magic {
        return Err(Error::Format(
            "not a supported Collagene binary file/message".into(),
        ));
    }
    let version = u16::from_le_bytes([bytes[4], bytes[5]]);
    if version != current_version(magic) {
        return Err(Error::Unsupported(format!(
            "binary schema version {version}"
        )));
    }
    let len = u32::from_le_bytes(bytes[6..10].try_into().unwrap()) as usize;
    if len > maximum {
        return Err(Error::TooLarge);
    }
    if bytes.len() > frame_length || HEADER.checked_add(len) != Some(frame_length) {
        return Err(Error::Format("binary length mismatch".into()));
    }
    Ok((version, len))
}
pub(crate) fn decode<T: for<'de> Deserialize<'de>>(
    magic: &[u8; 4],
    bytes: &[u8],
) -> Result<T, Error> {
    decode_with_limit(magic, bytes, MAX_IMPORT_BYTES)
}
pub(super) fn decode_with_limit<T: for<'de> Deserialize<'de>>(
    magic: &[u8; 4],
    bytes: &[u8],
    maximum: usize,
) -> Result<T, Error> {
    envelope_info(magic, bytes, bytes.len(), maximum)?;
    if blake3::hash(&bytes[HEADER..]).as_bytes() != &bytes[10..42] {
        return Err(Error::Format("binary checksum mismatch".into()));
    }
    let outcome = collagene_model::decode::with_native_frame_budget(maximum, || {
        postcard::take_from_bytes(&bytes[HEADER..])
    });
    let (result, rest) = outcome.value.map_err(|e| {
        if outcome.resource_exhausted {
            Error::TooLarge
        } else {
            Error::Format(e.to_string())
        }
    })?;
    if !rest.is_empty() {
        return Err(Error::Format("unexpected trailing payload".into()));
    }
    Ok(result)
}
// Postcard structs encode their fields consecutively; the borrowed prefix probes only
// id/revision/variant and cannot allocate the untrusted large variant's payload.
pub(super) fn worker_limit(
    magic: &[u8; 4],
    bytes: &[u8],
    frame_length: usize,
    profile_for_selector: fn(u32) -> Option<ResourceProfile>,
) -> Result<usize, Error> {
    let (_, len) = envelope_info(magic, bytes, frame_length, MAX_WORKSPACE_MESSAGE_BYTES)?;
    let ((_, revision, variant), _) =
        postcard::take_from_bytes::<(u32, &str, u32)>(&bytes[HEADER..])
            .map_err(|e| Error::Format(e.to_string()))?;
    if revision.len() > 128 {
        return Err(Error::TooLarge);
    }
    if len <= MAX_IMPORT_BYTES {
        return Ok(MAX_IMPORT_BYTES);
    }
    if profile_for_selector(variant) != Some(ResourceProfile::Workspace) {
        return Err(Error::TooLarge);
    }
    Ok(MAX_WORKSPACE_MESSAGE_BYTES)
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::{Molecule, Topology};

    #[test]
    fn library_primer_workspace_frames_do_not_expand_row_only_requests() {
        let payload_len = MAX_IMPORT_BYTES + 1;
        let frame_len = HEADER + payload_len;
        for selector in 215u32..=218 {
            let mut bytes = b"CGQ\0".to_vec();
            bytes.extend_from_slice(&WORKER_SCHEMA_VERSION.to_le_bytes());
            bytes.extend_from_slice(&(payload_len as u32).to_le_bytes());
            bytes.extend_from_slice(&[0; 32]);
            bytes.extend(postcard::to_allocvec(&(1u32, "a".repeat(64), selector)).unwrap());
            let admitted = worker_limit(
                b"CGQ\0",
                &bytes,
                frame_len,
                AnalysisJob::resource_profile_for_selector,
            );
            if matches!(selector, 215 | 218) {
                assert_eq!(admitted.unwrap(), MAX_WORKSPACE_MESSAGE_BYTES);
            } else {
                assert!(matches!(admitted, Err(Error::TooLarge)));
            }
        }
    }

    #[test]
    fn annotation_merge_request_prefix_admits_only_current_large_profiles() {
        let payload_len = MAX_IMPORT_BYTES + 1;
        let frame_len = HEADER + payload_len;
        let prefix = |selector| {
            let mut bytes = b"CGQ\0".to_vec();
            bytes.extend_from_slice(&WORKER_SCHEMA_VERSION.to_le_bytes());
            bytes.extend_from_slice(&(payload_len as u32).to_le_bytes());
            bytes.extend_from_slice(&[0; 32]);
            bytes.extend(postcard::to_allocvec(&(1u32, "a".repeat(64), selector)).unwrap());
            bytes
        };
        for selector in [23u32, 25] {
            let bytes = prefix(selector);
            assert!(bytes.len() < 256);
            assert_eq!(
                worker_limit(
                    b"CGQ\0",
                    &bytes,
                    frame_len,
                    AnalysisJob::resource_profile_for_selector
                )
                .unwrap(),
                MAX_WORKSPACE_MESSAGE_BYTES
            );
            let mut obsolete = bytes;
            obsolete[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
            assert!(matches!(
                worker_limit(
                    b"CGQ\0",
                    &obsolete,
                    frame_len,
                    AnalysisJob::resource_profile_for_selector
                ),
                Err(Error::Unsupported(_))
            ));
        }
        assert!(matches!(
            worker_limit(
                b"CGQ\0",
                &prefix(0),
                frame_len,
                AnalysisJob::resource_profile_for_selector
            ),
            Err(Error::TooLarge)
        ));
    }

    #[test]
    fn assembly_route_workspace_prefix_is_large_but_documentary_reply_stays_ordinary() {
        let payload_len = MAX_IMPORT_BYTES + 1;
        let frame_len = HEADER + payload_len;
        let prefix = |magic: &[u8; 4], selector| {
            let mut bytes = magic.to_vec();
            bytes.extend_from_slice(&WORKER_SCHEMA_VERSION.to_le_bytes());
            bytes.extend_from_slice(&(payload_len as u32).to_le_bytes());
            bytes.extend_from_slice(&[0; 32]);
            bytes.extend(postcard::to_allocvec(&(1u32, "a".repeat(64), selector)).unwrap());
            bytes
        };
        let request = prefix(b"CGQ\0", 221u32);
        assert!(request.len() < 256);
        assert_eq!(
            worker_limit(
                b"CGQ\0",
                &request,
                frame_len,
                AnalysisJob::resource_profile_for_selector
            )
            .unwrap(),
            MAX_WORKSPACE_MESSAGE_BYTES
        );
        let mut obsolete = request;
        obsolete[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
        assert!(matches!(
            worker_limit(
                b"CGQ\0",
                &obsolete,
                frame_len,
                AnalysisJob::resource_profile_for_selector
            ),
            Err(Error::Unsupported(_))
        ));
        assert!(matches!(
            crate::protocol::response::Response::admitted_frame_limit(
                &prefix(b"CGR\0", 211u32),
                frame_len
            ),
            Err(Error::TooLarge)
        ));
    }

    #[test]
    fn native_model_resource_rejections_preserve_too_large_and_malformed_is_format() {
        let mut molecule = Molecule::dna("source", "A", Topology::Linear).unwrap();
        molecule
            .metadata
            .insert("source-evidence".into(), "x".repeat(1024 * 1024 + 1));
        // Construct a current, checksummed hostile frame directly, bypassing the
        // public saver whose borrowed admission correctly refuses this model.
        let oversized = encode(b"CG2\0", &molecule).unwrap();
        assert!(matches!(
            decode::<Molecule>(b"CG2\0", &oversized),
            Err(Error::TooLarge)
        ));
        let malformed = encode(b"CG2\0", &0u8).unwrap();
        assert!(matches!(
            decode::<Molecule>(b"CG2\0", &malformed),
            Err(Error::Format(_))
        ));
        let valid = Molecule::dna("valid", "A", Topology::Linear).unwrap();
        assert_eq!(
            decode::<Molecule>(b"CG2\0", &encode(b"CG2\0", &valid).unwrap()).unwrap(),
            valid
        );
    }
}
