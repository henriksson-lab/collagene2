//! Plain record identities shared by persistence and its UI adapters.
use collagene_library_protocol as wire;

#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct LocalDocument {
    pub id: String,
    pub name: String,
    pub revision: wire::Digest,
    pub head_event: Option<String>,
    pub workspace_epoch: u64,
}
#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Captured {
    pub local: LocalDocument,
    pub payload: wire::Payload,
    pub context: String,
}
