//! Hash canonical postcard bytes without allocating an encoded body.
use collagene_model::Error;
use serde::Serialize;

struct HashBytes {
    hash: blake3::Hasher,
    remaining: usize,
}
impl postcard::ser_flavors::Flavor for HashBytes {
    type Output = blake3::Hash;
    fn try_push(&mut self, byte: u8) -> Result<(), postcard::Error> {
        self.try_extend(&[byte])
    }
    fn try_extend(&mut self, bytes: &[u8]) -> Result<(), postcard::Error> {
        self.remaining = self
            .remaining
            .checked_sub(bytes.len())
            .ok_or(postcard::Error::SerializeBufferFull)?;
        self.hash.update(bytes);
        Ok(())
    }
    fn finalize(self) -> Result<Self::Output, postcard::Error> {
        Ok(self.hash.finalize())
    }
}
/// `prefix` is the existing format-domain prefix; the bound covers body bytes.
pub(crate) fn postcard<T: Serialize>(
    value: &T,
    prefix: &[u8],
    maximum: usize,
) -> Result<String, Error> {
    let mut hash = blake3::Hasher::new();
    hash.update(prefix);
    postcard::serialize_with_flavor(
        value,
        HashBytes {
            hash,
            remaining: maximum,
        },
    )
    .map(|hash| hash.to_hex().to_string())
    .map_err(|error| match error {
        postcard::Error::SerializeBufferFull => Error::TooLarge,
        other => Error::Format(other.to_string()),
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn streaming_hash_retains_canonical_bytes_and_rejects_the_first_excess_byte() {
        let value = ("source", vec![1u8, 2, 255], Some("bases"));
        let body = postcard::to_allocvec(&value).unwrap();
        let mut expected = b"CGWF".to_vec();
        expected.extend_from_slice(&body);
        assert_eq!(
            postcard(&value, b"CGWF", body.len()).unwrap(),
            blake3::hash(&expected).to_hex().to_string()
        );
        assert!(matches!(
            postcard(&value, b"CGWF", body.len() - 1),
            Err(Error::TooLarge)
        ));
    }
}
