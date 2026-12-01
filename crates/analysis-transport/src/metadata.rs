//! Immutable public selector metadata, independent of scientific sessions.
use super::{Error, decode, encode};
use collagene_library_protocol::{Blob, Digest};
use serde::{Deserialize, Deserializer, Serialize};

pub const PATH: &str = "/api/metadata";
pub const MEDIA_TYPE: &str = "application/vnd.collagene.metadata";
pub const MAX_REQUEST_BYTES: usize = 64;
pub const MAX_RESPONSE_BYTES: usize = 1024 * 1024;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Snapshot {
    pub revision: Digest,
    #[serde(deserialize_with = "antibody")]
    pub antibody: Vec<u8>,
    #[serde(deserialize_with = "enzymes")]
    pub enzymes: Vec<u8>,
    #[serde(deserialize_with = "ligation")]
    pub ligation: Vec<u8>,
}
fn antibody<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<u8>, D::Error> {
    Blob::<{ 64 * 1024 }>::deserialize(d).map(Blob::into_vec)
}
fn enzymes<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<u8>, D::Error> {
    Blob::<{ 512 * 1024 }>::deserialize(d).map(Blob::into_vec)
}
fn ligation<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<u8>, D::Error> {
    Blob::<{ 64 * 1024 }>::deserialize(d).map(Blob::into_vec)
}
impl Snapshot {
    pub fn new(antibody: Vec<u8>, enzymes: Vec<u8>, ligation: Vec<u8>) -> Result<Self, Error> {
        let revision = content_revision(&antibody, &enzymes, &ligation)?;
        let snapshot = Self {
            revision,
            antibody,
            enzymes,
            ligation,
        };
        snapshot.validate()?;
        Ok(snapshot)
    }
    pub fn validate(&self) -> Result<(), Error> {
        if self.antibody.is_empty()
            || self.antibody.len() > 64 * 1024
            || self.enzymes.is_empty()
            || self.enzymes.len() > 512 * 1024
            || self.ligation.is_empty()
            || self.ligation.len() > 64 * 1024
        {
            return Err(Error::TooLarge);
        }
        if self.revision != content_revision(&self.antibody, &self.enzymes, &self.ligation)? {
            return Err(Error::Mismatch);
        }
        Ok(())
    }
}
fn content_revision(antibody: &[u8], enzymes: &[u8], ligation: &[u8]) -> Result<Digest, Error> {
    let mut hash = blake3::Hasher::new();
    hash.update(b"collagene-public-descriptors-v1\0");
    for bytes in [antibody, enzymes, ligation] {
        hash.update(&(bytes.len() as u64).to_le_bytes());
        hash.update(bytes);
    }
    Digest::new(hash.finalize().to_hex().as_str()).map_err(|_| Error::Invalid)
}
pub fn encode_request() -> Result<Vec<u8>, Error> {
    encode(b"CMQ\0", &(), MAX_REQUEST_BYTES)
}
pub fn decode_request(bytes: &[u8]) -> Result<(), Error> {
    decode(b"CMQ\0", bytes, MAX_REQUEST_BYTES)
}
pub fn encode_response(snapshot: &Snapshot) -> Result<Vec<u8>, Error> {
    snapshot.validate()?;
    encode(b"CMR\0", snapshot, MAX_RESPONSE_BYTES)
}
pub fn decode_response(bytes: &[u8]) -> Result<Snapshot, Error> {
    let snapshot: Snapshot = decode(b"CMR\0", bytes, MAX_RESPONSE_BYTES)?;
    snapshot.validate()?;
    Ok(snapshot)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn snapshot_integrity_covers_all_three_descriptor_packs() {
        decode_request(&encode_request().unwrap()).unwrap();
        let mut snapshot = Snapshot::new(vec![1], vec![2], vec![3]).unwrap();
        let frame = encode_response(&snapshot).unwrap();
        let restored = decode_response(&frame).unwrap();
        assert_eq!(restored.revision, snapshot.revision);
        assert_eq!(restored.enzymes, [2]);
        snapshot.ligation[0] = 4;
        assert!(encode_response(&snapshot).is_err());
        let mut corrupt = frame;
        *corrupt.last_mut().unwrap() ^= 1;
        assert!(decode_response(&corrupt).is_err());
    }
}
