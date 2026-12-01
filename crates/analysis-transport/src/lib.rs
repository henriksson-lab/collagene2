//! Bounded session transport around the single scientific request/response format.
pub mod metadata;
use collagene_desktop_protocol::OperationId;
use collagene_library_protocol::{Blob, Digest, Text};
use serde::{Deserialize, Serialize};
pub const PATH: &str = "/api/analysis";
pub const MEDIA_TYPE: &str = "application/vnd.collagene.analysis";
pub const MAX_FRAME_BYTES: usize = (128 << 20) + 42;
pub const MAX_REQUEST_BYTES: usize = MAX_FRAME_BYTES + 256;
pub const MAX_RESPONSE_BYTES: usize = MAX_FRAME_BYTES + 256;
pub const MAX_CONTROL_BYTES: usize = 256;
pub const MAX_ARTIFACT_BYTES: usize = 64 << 20;
const HEADER: usize = 42;
const VERSION: u16 = 1;
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(try_from = "[u8;16]", into = "[u8;16]")]
pub struct SessionId([u8; 16]);
impl SessionId {
    pub fn new(bytes: [u8; 16]) -> Result<Self, Error> {
        Self::try_from(bytes)
    }
}
impl TryFrom<[u8; 16]> for SessionId {
    type Error = Error;
    fn try_from(value: [u8; 16]) -> Result<Self, Error> {
        if value == [0; 16] {
            Err(Error::Invalid)
        } else {
            Ok(Self(value))
        }
    }
}
impl From<SessionId> for [u8; 16] {
    fn from(value: SessionId) -> Self {
        value.0
    }
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Command {
    Execute {
        frame: Blob<MAX_FRAME_BYTES>,
    },
    Library {
        frame: Blob<MAX_FRAME_BYTES>,
    },
    PrepareArtifact {
        frame: Blob<MAX_FRAME_BYTES>,
    },
    FetchArtifact {
        artifact: Digest,
    },
    CommitArtifact {
        artifact: Digest,
        operation_id: OperationId,
    },
    KeepAlive,
    Close,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub request_id: u64,
    pub session: SessionId,
    pub command: Command,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ErrorCode {
    Invalid,
    Busy,
    Limit,
    Expired,
    Cancelled,
    Unavailable,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ArtifactMetadata {
    pub id: Digest,
    pub content_hash: Digest,
    pub context_revision: Text<128>,
    pub source_revision: Text<128>,
    pub filename: Text<256>,
    pub mime: Text<128>,
    pub bytes: u64,
    #[serde(deserialize_with = "decode_warnings")]
    pub warnings: Vec<Text<4096>>,
}
fn decode_warnings<'de, D: serde::Deserializer<'de>>(
    deserializer: D,
) -> Result<Vec<Text<4096>>, D::Error> {
    struct Warnings;
    impl<'de> serde::de::Visitor<'de> for Warnings {
        type Value = Vec<Text<4096>>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("at most4096 export warnings")
        }
        fn visit_seq<A: serde::de::SeqAccess<'de>>(
            self,
            mut sequence: A,
        ) -> Result<Self::Value, A::Error> {
            if sequence.size_hint().is_some_and(|n| n > 4096) {
                return Err(serde::de::Error::custom("export warning bound"));
            }
            let mut result = vec![];
            while let Some(warning) = sequence.next_element()? {
                if result.len() == 4096 {
                    return Err(serde::de::Error::custom("export warning bound"));
                }
                result.push(warning);
            }
            Ok(result)
        }
    }
    deserializer.deserialize_seq(Warnings)
}
impl ArtifactMetadata {
    pub fn validate(&self) -> Result<(), Error> {
        if self.bytes > MAX_ARTIFACT_BYTES as u64
            || self.context_revision.is_empty()
            || self.source_revision.is_empty()
            || self.warnings.len() > 4096
            || self.mime.is_empty()
            || self.mime.chars().any(char::is_control)
        {
            return Err(Error::Invalid);
        }
        collagene_desktop_protocol::validate_export_name(&self.filename).map_err(|_| Error::Invalid)
    }
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Outcome {
    Executed(Blob<MAX_FRAME_BYTES>),
    Prepared(ArtifactMetadata),
    ArtifactBytes {
        artifact: Digest,
        bytes: Blob<MAX_ARTIFACT_BYTES>,
    },
    Saved {
        artifact: Digest,
        name: Text<256>,
        hash: Digest,
        bytes: u64,
    },
    Alive,
    Closed,
    Failed(ErrorCode),
    Rejected {
        code: ErrorCode,
        message: Text<4096>,
    },
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Response {
    pub request_id: u64,
    pub session: SessionId,
    pub outcome: Outcome,
}
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("Invalid analysis frame")]
    Invalid,
    #[error("Analysis frame exceeds its bound")]
    TooLarge,
    #[error("Unsupported analysis transport version")]
    Version,
    #[error("Analysis response belongs to another request")]
    Mismatch,
}
fn encode<T: Serialize>(magic: &[u8; 4], value: &T, limit: usize) -> Result<Vec<u8>, Error> {
    let body = postcard::to_allocvec(value).map_err(|_| Error::Invalid)?;
    if body.len() > limit - HEADER {
        return Err(Error::TooLarge);
    }
    let mut bytes = Vec::with_capacity(HEADER + body.len());
    bytes.extend(magic);
    bytes.extend(VERSION.to_le_bytes());
    bytes.extend((body.len() as u32).to_le_bytes());
    bytes.extend(blake3::hash(&body).as_bytes());
    bytes.extend(body);
    Ok(bytes)
}
fn decode<T: for<'a> Deserialize<'a>>(
    magic: &[u8; 4],
    bytes: &[u8],
    limit: usize,
) -> Result<T, Error> {
    if bytes.len() > limit {
        return Err(Error::TooLarge);
    }
    if bytes.len() < HEADER || &bytes[..4] != magic {
        return Err(Error::Invalid);
    }
    if u16::from_le_bytes(bytes[4..6].try_into().unwrap()) != VERSION {
        return Err(Error::Version);
    }
    if u32::from_le_bytes(bytes[6..10].try_into().unwrap()) as usize != bytes.len() - HEADER
        || blake3::hash(&bytes[HEADER..]).as_bytes() != &bytes[10..HEADER]
    {
        return Err(Error::Invalid);
    }
    let (value, remaining) =
        postcard::take_from_bytes(&bytes[HEADER..]).map_err(|_| Error::Invalid)?;
    if !remaining.is_empty() {
        return Err(Error::Invalid);
    }
    Ok(value)
}
pub fn encode_request(request: &Request) -> Result<Vec<u8>, Error> {
    if request.request_id == 0 {
        return Err(Error::Invalid);
    }
    encode(b"ANQ\0", request, MAX_REQUEST_BYTES)
}
pub fn decode_request(bytes: &[u8]) -> Result<Request, Error> {
    let request: Request = decode(b"ANQ\0", bytes, MAX_REQUEST_BYTES)?;
    if request.request_id == 0 {
        return Err(Error::Invalid);
    }
    Ok(request)
}
pub fn is_control_frame(bytes: &[u8]) -> bool {
    bytes.len() <= MAX_CONTROL_BYTES
        && decode_request(bytes)
            .is_ok_and(|r| matches!(r.command, Command::Close | Command::KeepAlive))
}
impl Response {
    pub fn validate_for(&self, request: &Request) -> Result<(), Error> {
        if self.request_id != request.request_id || self.session != request.session {
            return Err(Error::Mismatch);
        }
        let matched = match (&request.command, &self.outcome) {
            (_, Outcome::Failed(_)) => true,
            (Command::PrepareArtifact { .. }, Outcome::Rejected { message, .. }) => {
                !message.is_empty()
            }
            (Command::Execute { .. }, Outcome::Executed(_))
            | (Command::Library { .. }, Outcome::Executed(_))
            | (Command::Close, Outcome::Closed)
            | (Command::KeepAlive, Outcome::Alive) => true,
            (Command::PrepareArtifact { .. }, Outcome::Prepared(metadata)) => {
                metadata.validate().is_ok()
            }
            (
                Command::FetchArtifact { artifact },
                Outcome::ArtifactBytes {
                    artifact: actual, ..
                },
            ) => artifact == actual,
            (
                Command::CommitArtifact { artifact, .. },
                Outcome::Saved {
                    artifact: actual,
                    name,
                    bytes,
                    ..
                },
            ) => {
                artifact == actual
                    && *bytes <= MAX_ARTIFACT_BYTES as u64
                    && collagene_desktop_protocol::validate_export_name(name).is_ok()
            }
            _ => false,
        };
        if !matched {
            return Err(Error::Mismatch);
        }
        Ok(())
    }
}
pub fn encode_response_for(response: &Response, request: &Request) -> Result<Vec<u8>, Error> {
    response.validate_for(request)?;
    encode(b"ANR\0", response, MAX_RESPONSE_BYTES)
}
pub fn decode_response_for(bytes: &[u8], request: &Request) -> Result<Response, Error> {
    let response: Response = decode(b"ANR\0", bytes, MAX_RESPONSE_BYTES)?;
    response.validate_for(request)?;
    Ok(response)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn current_frame_checks_version_integrity_and_reply_binding() {
        let request = Request {
            request_id: 1,
            session: SessionId::new([3; 16]).unwrap(),
            command: Command::Close,
        };
        let frame = encode_request(&request).unwrap();
        assert_eq!(decode_request(&frame).unwrap(), request);
        assert!(is_control_frame(&frame));
        let mut bad = frame.clone();
        bad[4] = 0;
        assert!(decode_request(&bad).is_err());
        let mut bad = frame.clone();
        *bad.last_mut().unwrap() ^= 1;
        assert!(decode_request(&bad).is_err());
        let response = Response {
            request_id: 2,
            session: request.session,
            outcome: Outcome::Closed,
        };
        assert!(encode_response_for(&response, &request).is_err());
        assert!(SessionId::new([0; 16]).is_err());
    }
}
