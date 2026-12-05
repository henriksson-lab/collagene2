//! Local synchronization bookkeeping. Never upload this attachment as part of
//! a plasmid's publication closure, and never interpret its server as a URL to fetch.
use collagene_library_protocol::{Digest, DocumentId, LabId, RevisionId};
use serde::{Deserialize, Serialize};

pub const ATTACHMENT_KIND: &str = "lab-library-bindings-v1";
const MAX_BYTES: usize = 1024 * 1024;
const MAX_BINDINGS: usize = 4096;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Remote {
    /// Canonical origin supplied by the connected transport, without credentials.
    pub server: String,
    pub lab: LabId,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Binding {
    pub remote: Remote,
    pub local_document: String,
    /// The exact local content last received from or successfully sent to this remote.
    pub local_revision: Digest,
    pub local_head_event: Option<String>,
    pub remote_document: DocumentId,
    /// CAS base belongs to the remote history, not the native molecule hash.
    pub remote_revision: RevisionId,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Bindings {
    version: u16,
    records: Vec<Binding>,
}

impl Default for Bindings {
    fn default() -> Self {
        Self {
            version: 1,
            records: Vec::new(),
        }
    }
}

impl Bindings {
    pub fn get(&self, remote: &Remote, local_document: &str) -> Option<&Binding> {
        self.records
            .iter()
            .find(|binding| &binding.remote == remote && binding.local_document == local_document)
    }

    pub fn contains_document(&self, remote: &Remote, local_document: &str) -> bool {
        self.get(remote, local_document).is_some()
    }

    /// Only record a validated server receipt. A different document requires an
    /// separate local document, never an accidental replacement of a CAS base.
    pub fn record(&mut self, binding: Binding) -> Result<(), String> {
        validate_binding(&binding)?;
        if let Some(previous) = self.records.iter_mut().find(|previous| {
            previous.remote == binding.remote && previous.local_document == binding.local_document
        }) {
            if previous.remote_document != binding.remote_document {
                return Err("This local plasmid is linked to another remote document; keep the existing link or use a separate local document.".into());
            }
            *previous = binding;
        } else {
            if self.records.len() >= MAX_BINDINGS {
                return Err("The workspace has reached its remote-link limit.".into());
            }
            self.records.push(binding);
        }
        Ok(())
    }

    pub fn encode(&self) -> Result<Vec<u8>, String> {
        self.validate()?;
        let bytes = serde_json::to_vec(self).map_err(|error| error.to_string())?;
        if bytes.len() > MAX_BYTES {
            return Err("Workspace remote links exceed their size limit.".into());
        }
        Ok(bytes)
    }

    pub fn decode(bytes: &[u8]) -> Result<Self, String> {
        if bytes.len() > MAX_BYTES {
            return Err("Workspace remote links exceed their size limit.".into());
        }
        let value: Self = serde_json::from_slice(bytes).map_err(|error| error.to_string())?;
        value.validate()?;
        Ok(value)
    }

    fn validate(&self) -> Result<(), String> {
        if self.version != 1 || self.records.len() > MAX_BINDINGS {
            return Err("Unsupported or oversized workspace remote links.".into());
        }
        let mut identities = std::collections::BTreeSet::new();
        for binding in &self.records {
            validate_binding(binding)?;
            if !identities.insert((
                &binding.remote.server,
                &binding.remote.lab,
                &binding.local_document,
            )) {
                return Err("Workspace contains duplicate remote links.".into());
            }
        }
        Ok(())
    }
}

fn validate_binding(binding: &Binding) -> Result<(), String> {
    fn native_id(value: &str) -> bool {
        !value.is_empty()
            && value.len() <= 128
            && value
                .bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-'))
    }
    let workflow = binding.local_document.strip_prefix("cloning-workflow:");
    let document_valid = if let Some(id) = workflow {
        id.parse::<u64>().is_ok_and(|value| value.to_string() == id)
            && binding.local_head_event.is_none()
    } else {
        native_id(&binding.local_document)
    };
    let server = &binding.remote.server;
    if server.is_empty()
        || server.len() > 2048
        || server.chars().any(char::is_control)
        || server.contains(['@', '?', '#'])
        || !document_valid
        || binding
            .local_head_event
            .as_deref()
            .is_some_and(|event| !native_id(event))
    {
        return Err("Invalid local library link metadata.".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn binding(id: &str) -> Binding {
        Binding {
            remote: Remote {
                server: "https://lab.example".into(),
                lab: LabId::new(format!("lab-{}", "0".repeat(32))).unwrap(),
            },
            local_document: id.into(),
            local_revision: Digest::new("0".repeat(64)).unwrap(),
            local_head_event: None,
            remote_document: DocumentId::new(format!("doc-{}", "1".repeat(32))).unwrap(),
            remote_revision: RevisionId::new("2".repeat(64)).unwrap(),
        }
    }
    #[test]
    fn workflow_links_round_trip_and_reject_noncanonical_identifiers() {
        let mut links = Bindings::default();
        let record = binding("cloning-workflow:7");
        links.record(record.clone()).unwrap();
        let reopened = Bindings::decode(&links.encode().unwrap()).unwrap();
        assert_eq!(
            reopened.get(&record.remote, &record.local_document),
            Some(&record)
        );
        for invalid in [
            "cloning-workflow:",
            "cloning-workflow:07",
            "cloning-workflow:-1",
            "cloning-workflow:18446744073709551616",
            "other:7",
        ] {
            assert!(validate_binding(&binding(invalid)).is_err());
        }
        let mut invalid = binding("cloning-workflow:7");
        invalid.local_head_event = Some("event-1".into());
        assert!(validate_binding(&invalid).is_err());
    }
}
