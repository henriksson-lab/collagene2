//! Native read-only Benchling API-v2 sequence acquisition. A host supplies one
//! exact tenant and its credential; neither is selected by an arbitrary URL.
//!
//! Authentication facts: https://docs.benchling.com/docs/authentication and
//! https://docs.benchling.com/docs/getting-started-1. The same API key or OAuth
//! token supports v2. App/token provisioning and application-user authorization
//! belong to the owning host, not this sequence reader.
use crate::{SourceError, native, validate_public_url};
use collagene_core::formats::{benchling, sequence::ImportReport};
use reqwest::{Client, header};
use url::Url;

/// Host-private credentials: deliberately neither serializable nor Debug.
/// An access token is already issued by the host; this reader never exchanges
/// client secrets or inherits browser cookies.
pub enum Credential {
    ApiKey(String),
    AccessToken(String),
}
impl Drop for Credential {
    fn drop(&mut self) {
        use zeroize::Zeroize;
        match self {
            Self::ApiKey(value) | Self::AccessToken(value) => value.zeroize(),
        }
    }
}
impl Credential {
    fn validate(&self) -> Result<(), SourceError> {
        let value = match self {
            Self::ApiKey(value) | Self::AccessToken(value) => value,
        };
        if value.is_empty()
            || value.len() > 4096
            || !value.bytes().all(|byte| byte.is_ascii_graphic())
            || matches!(self, Self::ApiKey(_)) && value.contains(':')
        {
            return Err(SourceError::InvalidConfig);
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SequenceKind {
    Dna,
    Rna,
}
impl SequenceKind {
    fn path(self) -> &'static str {
        match self {
            Self::Dna => "dna-sequences",
            Self::Rna => "rna-sequences",
        }
    }
}
/// One configured tenant. Construction performs no network access. The owning
/// server must authorize each application user before invoking this reader.
/// Do not put a shared tenant credential behind an unauthorised import endpoint.
pub struct SequenceClient {
    origin: Url,
    credential: Credential,
    client: Client,
}
fn tenant_origin(value: &str) -> Result<Url, SourceError> {
    if value.len() > 256 || !value.is_ascii() || value.trim() != value {
        return Err(SourceError::InvalidConfig);
    }
    let origin = Url::parse(value).map_err(|_| SourceError::InvalidConfig)?;
    validate_public_url(&origin)?;
    let tenant = origin
        .host_str()
        .and_then(|host| host.strip_suffix(".benchling.com"))
        .filter(|tenant| {
            !tenant.is_empty()
                && tenant.len() <= 63
                && !tenant.starts_with('-')
                && !tenant.ends_with('-')
                && tenant
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-')
        })
        .ok_or(SourceError::InvalidConfig)?;
    if tenant.is_empty()
        || origin.path() != "/"
        || origin.query().is_some()
        || origin.fragment().is_some()
    {
        return Err(SourceError::InvalidConfig);
    }
    Ok(origin)
}
impl SequenceClient {
    pub fn origin(&self) -> &str {
        self.origin.as_str()
    }
    pub fn new(origin: &str, credential: Credential) -> Result<Self, SourceError> {
        let origin = tenant_origin(origin)?;
        credential.validate()?;
        Ok(Self {
            origin,
            credential,
            client: native::public_client()?,
        })
    }
    fn endpoint(&self, kind: SequenceKind, id: &str) -> Result<Url, SourceError> {
        if !id.starts_with("seq_")
            || id.len() <= 4
            || id.len() > 128
            || !id
                .bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_')
        {
            return Err(SourceError::InvalidSource);
        }
        self.origin
            .join(&format!("api/v2/{}/{id}", kind.path()))
            .map_err(|_| SourceError::InvalidSource)
    }
    /// GET one exact sequence. No listing, pagination, redirects, attachments,
    /// ELN/inventory access, writes or arbitrary path/query parameters.
    pub async fn import(
        &self,
        kind: SequenceKind,
        id: &str,
        processing: crate::Processing,
    ) -> Result<ImportReport, SourceError> {
        let endpoint = self.endpoint(kind, id)?;
        let request = self
            .client
            .get(endpoint.clone())
            .header(header::ACCEPT, "application/json")
            .header(header::ACCEPT_ENCODING, "identity");
        let request = match &self.credential {
            Credential::ApiKey(key) => request.basic_auth(key, Some("")),
            Credential::AccessToken(token) => request.bearer_auth(token),
        };
        let mut response = request.send().await.map_err(|error| {
            if error.is_timeout() {
                SourceError::Timeout
            } else {
                SourceError::DownloadFailed
            }
        })?;
        let status = response.status().as_u16();
        // Redirects are never followed, even to the same tenant. No credential
        // can escape its configured origin through a returned Location header.
        if (300..400).contains(&status) {
            return Err(SourceError::RedirectRejected);
        }
        let retry_after_seconds = response
            .headers()
            .get(header::RETRY_AFTER)
            .and_then(|value| value.to_str().ok())
            .and_then(|value| value.parse().ok());
        if status == 429 {
            return Err(SourceError::RateLimited {
                retry_after_seconds,
            });
        }
        if status != 200 {
            return Err(SourceError::HttpStatus {
                status,
                retry_after_seconds,
            });
        }
        let media = response
            .headers()
            .get(header::CONTENT_TYPE)
            .and_then(|value| value.to_str().ok())
            .and_then(|value| value.split(';').next());
        if !media.is_some_and(|value| value.trim().eq_ignore_ascii_case("application/json"))
            || response
                .headers()
                .get(header::CONTENT_ENCODING)
                .is_some_and(|value| !value.as_bytes().eq_ignore_ascii_case(b"identity"))
        {
            return Err(SourceError::UnexpectedContent);
        }
        let declared_length = response.content_length();
        if declared_length.is_some_and(|length| length > benchling::MAX_SOURCE_BYTES as u64) {
            return Err(SourceError::TooLarge);
        }
        let mut bytes = Vec::new();
        while let Some(chunk) = response.chunk().await.map_err(|error| {
            if error.is_timeout() {
                SourceError::Timeout
            } else {
                SourceError::DownloadFailed
            }
        })? {
            if chunk.len() > benchling::MAX_SOURCE_BYTES.saturating_sub(bytes.len()) {
                return Err(SourceError::TooLarge);
            }
            bytes.extend_from_slice(&chunk);
        }
        if declared_length.is_some_and(|length| length != bytes.len() as u64) {
            return Err(SourceError::Truncated);
        }
        let id = id.to_owned();
        processing
            .run(move || parse_response(&bytes, &endpoint, &id))
            .await?
    }
}
fn parse_response(bytes: &[u8], endpoint: &Url, id: &str) -> Result<ImportReport, SourceError> {
    let mut report = benchling::import_api_v2(bytes).map_err(|error| match error {
        collagene_model::Error::TooLarge => SourceError::TooLarge,
        _ => SourceError::InvalidSequenceData,
    })?;
    if report.molecules.len() != 1 {
        return Err(SourceError::AmbiguousResponse {
            records: report.molecules.len(),
        });
    }
    let molecule = &mut report.molecules[0];
    if molecule
        .metadata
        .get("source:benchling:id")
        .map(String::as_str)
        != Some(id)
        || molecule
            .metadata
            .get("source:benchling:api_url")
            .map(String::as_str)
            != Some(endpoint.as_str())
    {
        return Err(SourceError::IdentifierMismatch);
    }
    molecule.metadata.insert(
        "source:benchling:retrieved_at".into(),
        chrono::Utc::now().to_rfc3339_opts(chrono::SecondsFormat::Nanos, true),
    );
    // Successful authenticated retrieval is still documentary source data, not
    // native lineage, chemical state, verified stock or an experimental result.
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn configured_tenant_and_credentials_cannot_be_replaced_by_a_source_url() {
        for value in [
            "https://benchling.com",
            "https://a.b.benchling.com",
            "https://example.org",
            "http://a.benchling.com",
            "https://a.benchling.com/api/v2",
            "https://a.benchling.com?key=secret",
            "https://secret@a.benchling.com",
        ] {
            assert!(tenant_origin(value).is_err());
        }
        let client = SequenceClient::new(
            "https://team.benchling.com",
            Credential::AccessToken("test".into()),
        )
        .unwrap();
        assert_eq!(
            client
                .endpoint(SequenceKind::Rna, "seq_test")
                .unwrap()
                .as_str(),
            "https://team.benchling.com/api/v2/rna-sequences/seq_test"
        );
        for id in ["seq_", "seq_a/other", "seq_a?key=secret", "../seq_a"] {
            assert!(client.endpoint(SequenceKind::Dna, id).is_err());
        }
        assert!(
            Credential::ApiKey("key:password".into())
                .validate()
                .is_err()
        );
        assert!(
            Credential::AccessToken("secret\nheader".into())
                .validate()
                .is_err()
        );
    }
    #[test]
    fn downloaded_reference_requires_exact_tenant_endpoint_and_id() {
        let endpoint =
            Url::parse("https://team.benchling.com/api/v2/dna-sequences/seq_test").unwrap();
        let bytes = br#"{"id":"seq_test","name":"Authored reference","bases":"ACGT","length":4,"isCircular":false,"apiURL":"https://team.benchling.com/api/v2/dna-sequences/seq_test"}"#;
        let report = parse_response(bytes, &endpoint, "seq_test").unwrap();
        assert_eq!(report.molecules[0].sequence.as_str(), "ACGT");
        let other =
            Url::parse("https://other.benchling.com/api/v2/dna-sequences/seq_test").unwrap();
        assert_eq!(
            parse_response(bytes, &other, "seq_test").unwrap_err(),
            SourceError::IdentifierMismatch
        );
        assert_eq!(
            parse_response(bytes, &endpoint, "seq_other").unwrap_err(),
            SourceError::IdentifierMismatch
        );
    }
}
