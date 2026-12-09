//! Bounded binary chat boundary. Credentials travel only in administrator configuration.
use collagene_model::Molecule;
use serde::{Deserialize, Serialize};
mod connections;
pub use connections::*;
mod personal;
mod proposal;
pub use personal::*;
mod sources;
pub use proposal::{MAX_WORKFLOW_BYTES, MAX_WORKFLOW_NAME_BYTES, WorkflowProposal};
pub use sources::{
    CURRENT_SOURCE_ALIAS, MAX_SOURCES, Source, valid_source_alias, validate_sources,
};

pub const PATH: &str = "/api/chat";
pub const MEDIA_TYPE: &str = "application/vnd.collagene.chat";
pub const MAX_REQUEST_BYTES: usize = 16 << 20;
pub const MAX_RESPONSE_BYTES: usize = MAX_WORKFLOW_BYTES + (128 << 10);
pub const STREAM_MEDIA_TYPE: &str = "application/vnd.collagene.chat-stream";
pub const MAX_MODEL_REQUESTS: u32 = 12;
pub const MAX_TOOL_CALLS: usize = 48;
pub const MAX_TOOL_DETAIL_BYTES: usize = 4096;
pub const MAX_STREAM_BYTES: usize = MAX_RESPONSE_BYTES + (1 << 20);
pub const MAX_MESSAGES: usize = 12;
pub const MAX_MESSAGE_BYTES: usize = 8192;
pub const MAX_SEQUENCE_BASES: usize = 1_000_000;
pub const MAX_PLANNING_INSTRUCTION_BYTES: usize = 4096;
pub const DEFAULT_PLANNING_INSTRUCTION: &str = "For cloning designs, favour the simplest practical approach with as few steps and fragments as possible. Avoid gene synthesis unless I ask for it. Reuse suitable existing primers when it makes sense. Use the supplied context and available tools to check the information needed before proposing a design; ask me only for information you cannot obtain.";

pub fn validate_planning_instruction(value: &str) -> Result<(), Error> {
    if value.len() > MAX_PLANNING_INSTRUCTION_BYTES {
        return Err(Error::TooLarge);
    }
    if value
        .chars()
        .any(|ch| ch.is_control() && !matches!(ch, '\n' | '\r' | '\t'))
    {
        return Err(Error::Invalid);
    }
    Ok(())
}
fn planning_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, MAX_PLANNING_INSTRUCTION_BYTES>(d)
}
const REQUEST_MAGIC: &[u8] = b"CG2CHATQ\x0a";
const RESPONSE_MAGIC: &[u8] = b"CG2CHATR\x0b";

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("Chat request exceeds its size limit")]
    TooLarge,
    #[error("Unsupported chat encoding")]
    Version,
    #[error("Invalid chat request")]
    Invalid,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Role {
    User,
    Assistant,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Message {
    pub role: Role,
    #[serde(deserialize_with = "message_text")]
    pub content: String,
}

// Deliberately no Debug: Configure can carry a provider credential.
#[derive(Clone, Serialize, Deserialize)]
pub enum Request {
    AvailableSettings,
    PersonalSettings,
    ConfigurePersonal {
        #[serde(deserialize_with = "connections::input_rows")]
        connections: Vec<ConnectionInput>,
        #[serde(deserialize_with = "connections::optional_id_text")]
        default_connection: Option<String>,
        enabled: bool,
    },
    StartChatGpt {
        #[serde(deserialize_with = "connections::optional_id_text")]
        account: Option<String>,
    },
    PollChatGpt {
        #[serde(deserialize_with = "connections::id_text")]
        attempt: String,
    },
    CancelChatGpt {
        #[serde(deserialize_with = "connections::id_text")]
        attempt: String,
    },
    DisconnectChatGpt {
        #[serde(deserialize_with = "connections::id_text")]
        account: String,
    },
    RemoveChatGpt {
        #[serde(deserialize_with = "connections::id_text")]
        account: String,
    },
    Settings,
    UserPreferences,
    SaveUserPreferences {
        #[serde(deserialize_with = "planning_text")]
        planning_instruction: String,
    },
    Models {
        refresh: bool,
    },
    Configure {
        #[serde(deserialize_with = "connections::input_rows")]
        connections: Vec<ConnectionInput>,
        #[serde(deserialize_with = "connections::optional_id_text")]
        default_connection: Option<String>,
        enabled: bool,
    },
    TestConnection {
        selection: ModelChoice,
    },
    Chat {
        #[serde(deserialize_with = "conversation_text")]
        conversation_id: String,
        molecule: Molecule,
        #[serde(deserialize_with = "sources::source_rows")]
        sources: Vec<Source>,
        selection: Option<(usize, usize)>,
        selected_feature: Option<usize>,
        #[serde(deserialize_with = "message_rows")]
        messages: Vec<Message>,
        selection_model: ModelChoice,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ToolStage {
    Started,
    Completed,
    Failed,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ToolCall {
    pub index: u32,
    #[serde(deserialize_with = "tool_text")]
    pub name: String,
    pub stage: ToolStage,
    #[serde(deserialize_with = "detail_text")]
    pub details: String,
}
fn tool_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, 128>(d)
}
fn detail_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, MAX_TOOL_DETAIL_BYTES>(d)
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Progress {
    ModelRequestStarted { count: u32 },
    ToolCall(ToolCall),
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Response {
    PersonalSettings(PersonalSettings),
    ChatGptSignIn {
        attempt: String,
        url: String,
    },
    ChatGptPending,
    Progress(Progress),
    Settings(Settings),
    UserPreferences {
        #[serde(deserialize_with = "planning_text")]
        planning_instruction: String,
    },
    Models(ModelCatalog),
    ConnectionTest {
        #[serde(deserialize_with = "message_text")]
        message: String,
        tool_calling: bool,
    },
    Answer {
        #[serde(deserialize_with = "message_text")]
        message: String,
        #[serde(deserialize_with = "model_text")]
        model: String,
        #[serde(deserialize_with = "tool_rows")]
        tools_used: Vec<String>,
        proposal: Option<WorkflowProposal>,
    },
    /// Native work succeeded, but the model did not supply a usable summary.
    NativeProposal {
        proposal: WorkflowProposal,
        #[serde(deserialize_with = "model_text")]
        model: String,
        #[serde(deserialize_with = "tool_rows")]
        tools_used: Vec<String>,
    },
    Failed {
        #[serde(deserialize_with = "message_text")]
        message: String,
    },
}

pub fn validate_chat(
    molecule: &Molecule,
    sources: &[Source],
    selection: Option<(usize, usize)>,
    selected_feature: Option<usize>,
    messages: &[Message],
) -> Result<(), Error> {
    validate_sources(molecule, sources)?;
    if selection.is_some_and(|(start, end)| start > end || end > molecule.sequence.len())
        || selected_feature.is_some_and(|index| index >= molecule.features.len())
        || messages.is_empty()
        || messages.len() > MAX_MESSAGES
        || messages
            .last()
            .is_none_or(|message| message.role != Role::User)
    {
        return Err(Error::Invalid);
    }
    let mut total = 0usize;
    for (index, message) in messages.iter().enumerate() {
        if message.content.trim().is_empty()
            || message.content.len() > MAX_MESSAGE_BYTES
            || (index > 0 && messages[index - 1].role == message.role)
        {
            return Err(Error::Invalid);
        }
        total = total
            .checked_add(message.content.len())
            .ok_or(Error::TooLarge)?;
    }
    if messages[0].role != Role::User || total > 32 << 10 {
        return Err(Error::TooLarge);
    }
    Ok(())
}

impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        match self {
            Self::PersonalSettings | Self::AvailableSettings => Ok(()),
            Self::ConfigurePersonal {
                connections,
                default_connection,
                ..
            } => connections::validate_connections(connections, default_connection),
            Self::StartChatGpt { account } => {
                if account.as_ref().is_none_or(|id| valid_id(id)) {
                    Ok(())
                } else {
                    Err(Error::Invalid)
                }
            }
            Self::PollChatGpt { attempt } | Self::CancelChatGpt { attempt } => {
                if valid_id(attempt) {
                    Ok(())
                } else {
                    Err(Error::Invalid)
                }
            }
            Self::DisconnectChatGpt { account } | Self::RemoveChatGpt { account } => {
                if valid_id(account) {
                    Ok(())
                } else {
                    Err(Error::Invalid)
                }
            }
            Self::Settings | Self::UserPreferences | Self::Models { .. } => Ok(()),
            Self::SaveUserPreferences {
                planning_instruction,
            } => validate_planning_instruction(planning_instruction),
            Self::Configure {
                connections,
                default_connection,
                ..
            } => connections::validate_connections(connections, default_connection),
            Self::TestConnection { selection } => selection.validate(),
            Self::Chat {
                conversation_id,
                molecule,
                sources,
                selection,
                selected_feature,
                messages,
                selection_model,
            } => {
                if !valid_id(conversation_id) {
                    return Err(Error::Invalid);
                }
                selection_model.validate()?;
                validate_chat(molecule, sources, *selection, *selected_feature, messages)
            }
        }
    }
}

impl Response {
    fn validate(&self) -> Result<(), Error> {
        match self {
            Self::PersonalSettings(value) => {
                value.connections.validate()?;
                if value.connections.connections.len() > MAX_CONNECTIONS
                    || value.accounts.len() > MAX_CHATGPT_ACCOUNTS
                    || value
                        .accounts
                        .iter()
                        .any(|a| !valid_id(&a.id) || a.label.len() > 256)
                {
                    return Err(Error::Invalid);
                }
            }
            Self::ChatGptSignIn { attempt, url } => {
                if !valid_id(attempt)
                    || url.len() > 8192
                    || !url.starts_with("https://auth.openai.com/api/accounts/authorize?")
                {
                    return Err(Error::Invalid);
                }
            }
            Self::ChatGptPending => {}
            Self::Progress(Progress::ModelRequestStarted { count }) => {
                if !(1..=MAX_MODEL_REQUESTS).contains(count) {
                    return Err(Error::Invalid);
                }
            }
            Self::Progress(Progress::ToolCall(call)) => {
                if call.index == 0
                    || call.index as usize > MAX_TOOL_CALLS
                    || call.name.is_empty()
                    || call.name.len() > 128
                    || call.details.len() > MAX_TOOL_DETAIL_BYTES
                {
                    return Err(Error::Invalid);
                }
            }
            Self::Settings(settings) => settings.validate()?,
            Self::UserPreferences {
                planning_instruction,
            } => validate_planning_instruction(planning_instruction)?,
            Self::Models(catalog) => catalog.validate()?,
            Self::ConnectionTest { message, .. } => {
                if message.len() > MAX_MESSAGE_BYTES {
                    return Err(Error::TooLarge);
                }
            }
            Self::Answer {
                message,
                model,
                tools_used,
                proposal,
            } => {
                if let Some(proposal) = proposal {
                    proposal.validate()?;
                }
                if message.len() > MAX_MESSAGE_BYTES
                    || model.len() > 256
                    || tools_used.len() > 32
                    || tools_used.iter().any(|tool| tool.len() > 128)
                {
                    return Err(Error::TooLarge);
                }
            }
            Self::NativeProposal {
                proposal,
                model,
                tools_used,
            } => {
                proposal.validate()?;
                if model.len() > 256
                    || tools_used.len() > 32
                    || tools_used.iter().any(|tool| tool.len() > 128)
                {
                    return Err(Error::TooLarge);
                }
            }
            Self::Failed { message } => {
                if message.len() > MAX_MESSAGE_BYTES {
                    return Err(Error::TooLarge);
                }
            }
        }
        Ok(())
    }
}

pub fn encode_request(request: &Request) -> Result<Vec<u8>, Error> {
    request.validate()?;
    encode(REQUEST_MAGIC, request, MAX_REQUEST_BYTES)
}
pub fn decode_request(bytes: &[u8]) -> Result<Request, Error> {
    let request: Request = decode(REQUEST_MAGIC, bytes, MAX_REQUEST_BYTES)?;
    request.validate()?;
    Ok(request)
}
pub fn encode_response(response: &Response) -> Result<Vec<u8>, Error> {
    response.validate()?;
    encode(RESPONSE_MAGIC, response, MAX_RESPONSE_BYTES)
}
pub fn decode_response(bytes: &[u8]) -> Result<Response, Error> {
    let response: Response = decode(RESPONSE_MAGIC, bytes, MAX_RESPONSE_BYTES)?;
    response.validate()?;
    Ok(response)
}
pub fn encode_stream_frame(response: &Response) -> Result<Vec<u8>, Error> {
    let body = encode_response(response)?;
    let mut frame = Vec::with_capacity(body.len() + 4);
    frame.extend_from_slice(&(body.len() as u32).to_le_bytes());
    frame.extend(body);
    Ok(frame)
}
#[derive(Default)]
pub struct StreamDecoder {
    pending: Vec<u8>,
    total: usize,
    terminal: bool,
    calls: Vec<(String, bool)>,
    model_requests: u32,
}
impl StreamDecoder {
    pub fn push(&mut self, bytes: &[u8]) -> Result<Vec<Response>, Error> {
        self.total = self.total.checked_add(bytes.len()).ok_or(Error::TooLarge)?;
        if self.total > MAX_STREAM_BYTES {
            return Err(Error::TooLarge);
        }
        self.pending.extend_from_slice(bytes);
        let mut responses = Vec::new();
        let mut offset = 0;
        while self.pending.len() - offset >= 4 {
            let length = u32::from_le_bytes(
                self.pending[offset..offset + 4]
                    .try_into()
                    .map_err(|_| Error::Invalid)?,
            ) as usize;
            if length > MAX_RESPONSE_BYTES {
                return Err(Error::TooLarge);
            }
            if self.pending.len() - offset - 4 < length {
                break;
            }
            if self.terminal {
                return Err(Error::Invalid);
            }
            let response = decode_response(&self.pending[offset + 4..offset + 4 + length])?;
            match &response {
                Response::Progress(Progress::ModelRequestStarted { count }) => {
                    if *count != self.model_requests + 1 {
                        return Err(Error::Invalid);
                    }
                    self.model_requests = *count;
                }
                Response::Progress(Progress::ToolCall(call)) => match call.stage {
                    ToolStage::Started => {
                        if call.index as usize != self.calls.len() + 1 {
                            return Err(Error::Invalid);
                        }
                        self.calls.push((call.name.clone(), false));
                    }
                    ToolStage::Completed | ToolStage::Failed => {
                        let (name, done) = self
                            .calls
                            .get_mut(call.index as usize - 1)
                            .ok_or(Error::Invalid)?;
                        if *done || name != &call.name {
                            return Err(Error::Invalid);
                        }
                        *done = true;
                    }
                },
                Response::Answer { .. } | Response::NativeProposal { .. } => {
                    if self.calls.iter().any(|(_, done)| !*done) {
                        return Err(Error::Invalid);
                    }
                    self.terminal = true;
                }
                Response::Failed { .. } => self.terminal = true,
                Response::Settings(_)
                | Response::PersonalSettings(_)
                | Response::ChatGptSignIn { .. }
                | Response::ChatGptPending
                | Response::UserPreferences { .. }
                | Response::Models(_)
                | Response::ConnectionTest { .. } => {
                    return Err(Error::Invalid);
                }
            }
            responses.push(response);
            offset += 4 + length;
        }
        if offset > 0 {
            self.pending.drain(..offset);
        }
        Ok(responses)
    }
    pub fn finish(&self) -> Result<(), Error> {
        if self.terminal && self.pending.is_empty() {
            Ok(())
        } else {
            Err(Error::Invalid)
        }
    }
}
fn encode(magic: &[u8], value: &impl Serialize, max: usize) -> Result<Vec<u8>, Error> {
    let payload = postcard::to_allocvec(value).map_err(|_| Error::Invalid)?;
    if payload.len().saturating_add(magic.len()) > max {
        return Err(Error::TooLarge);
    }
    let mut bytes = Vec::with_capacity(magic.len() + payload.len());
    bytes.extend_from_slice(magic);
    bytes.extend(payload);
    Ok(bytes)
}
fn decode<T: serde::de::DeserializeOwned>(
    magic: &[u8],
    bytes: &[u8],
    max: usize,
) -> Result<T, Error> {
    if bytes.len() > max {
        return Err(Error::TooLarge);
    }
    let payload = bytes.strip_prefix(magic).ok_or(Error::Version)?;
    let (value, rest) = postcard::take_from_bytes(payload).map_err(|_| Error::Invalid)?;
    if !rest.is_empty() {
        return Err(Error::Invalid);
    }
    Ok(value)
}

fn bounded_text<'de, D: serde::Deserializer<'de>, const N: usize>(
    d: D,
) -> Result<String, D::Error> {
    struct Bounded<const N: usize>;
    impl<'de, const N: usize> serde::de::Visitor<'de> for Bounded<N> {
        type Value = String;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            write!(f, "at most {N} UTF-8 bytes")
        }
        fn visit_str<E: serde::de::Error>(self, value: &str) -> Result<String, E> {
            if value.len() > N {
                return Err(E::custom("Chat text exceeds its bound"));
            }
            Ok(value.to_owned())
        }
    }
    d.deserialize_str(Bounded::<N>)
}
fn conversation_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, 64>(d)
}
fn message_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, MAX_MESSAGE_BYTES>(d)
}
fn endpoint_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, 2048>(d)
}
fn model_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    bounded_text::<D, 256>(d)
}
fn key_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Option<String>, D::Error> {
    #[derive(Deserialize)]
    struct Key(#[serde(deserialize_with = "secret_text")] String);
    fn secret_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
        bounded_text::<D, 8192>(d)
    }
    Ok(Option::<Key>::deserialize(d)?.map(|key| key.0))
}
fn bounded_rows<'de, D: serde::Deserializer<'de>, T: Deserialize<'de>, const N: usize>(
    d: D,
) -> Result<Vec<T>, D::Error> {
    struct Rows<T, const N: usize>(std::marker::PhantomData<T>);
    impl<'de, T: Deserialize<'de>, const N: usize> serde::de::Visitor<'de> for Rows<T, N> {
        type Value = Vec<T>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            write!(f, "at most {N} rows")
        }
        fn visit_seq<A: serde::de::SeqAccess<'de>>(self, mut seq: A) -> Result<Vec<T>, A::Error> {
            if seq.size_hint().is_some_and(|size| size > N) {
                return Err(serde::de::Error::custom("Chat row bound exceeded"));
            }
            let mut rows = Vec::new();
            while let Some(row) = seq.next_element()? {
                if rows.len() == N {
                    return Err(serde::de::Error::custom("Chat row bound exceeded"));
                }
                rows.push(row);
            }
            Ok(rows)
        }
    }
    d.deserialize_seq(Rows::<T, N>(std::marker::PhantomData))
}
fn message_rows<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<Message>, D::Error> {
    bounded_rows::<D, Message, MAX_MESSAGES>(d)
}
fn tool_rows<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<String>, D::Error> {
    #[derive(Deserialize)]
    struct Tool(#[serde(deserialize_with = "tool_text")] String);
    fn tool_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
        bounded_text::<D, 128>(d)
    }
    Ok(bounded_rows::<D, Tool, 32>(d)?
        .into_iter()
        .map(|tool| tool.0)
        .collect())
}

#[cfg(test)]
mod tests {
    #[test]
    fn planning_preferences_are_bounded_and_roundtrip_without_changing_connections() {
        for instruction in ["", DEFAULT_PLANNING_INSTRUCTION, "Use PCR.\nReuse primers."] {
            let request = Request::SaveUserPreferences {
                planning_instruction: instruction.into(),
            };
            assert!(
                matches!(decode_request(&encode_request(&request).unwrap()).unwrap(),Request::SaveUserPreferences{planning_instruction} if planning_instruction==instruction)
            );
            let response = Response::UserPreferences {
                planning_instruction: instruction.into(),
            };
            assert_eq!(
                decode_response(&encode_response(&response).unwrap()).unwrap(),
                response
            );
        }
        assert!(
            encode_request(&Request::SaveUserPreferences {
                planning_instruction: "x".repeat(MAX_PLANNING_INSTRUCTION_BYTES + 1)
            })
            .is_err()
        );
        assert!(validate_planning_instruction("bad\0text").is_err());
    }
    use super::*;
    fn request() -> Request {
        Request::Chat {
            conversation_id: "conversation-test".into(),
            molecule: Molecule::dna("p", "ATGGCTTAA", collagene_model::Topology::Circular).unwrap(),
            sources: Vec::new(),
            selection: Some((3, 3)),
            selected_feature: None,
            selection_model: ModelChoice {
                connection_id: "scilifelab".into(),
                model: "Qwen3-235B-A22B".into(),
            },
            messages: vec![Message {
                role: Role::User,
                content: "Is the selection in frame?".into(),
            }],
        }
    }
    #[test]
    fn current_frame_roundtrips_and_rejects_other_versions_and_suffixes() {
        let bytes = encode_request(&request()).unwrap();
        assert!(matches!(
            decode_request(&bytes).unwrap(),
            Request::Chat {
                selection: Some((3, 3)),
                ..
            }
        ));
        let mut wrong = bytes.clone();
        wrong[REQUEST_MAGIC.len() - 1] = 9;
        assert!(matches!(decode_request(&wrong), Err(Error::Version)));
        let mut old_response = encode_response(&Response::Models(ModelCatalog::default())).unwrap();
        old_response[RESPONSE_MAGIC.len() - 1] = 10;
        assert!(matches!(
            decode_response(&old_response),
            Err(Error::Version)
        ));
        let mut suffixed = bytes;
        suffixed.push(0);
        assert!(decode_request(&suffixed).is_err());
    }
    #[test]
    fn conversation_ids_are_required_bounded_ascii_identifiers() {
        for id in [
            String::new(),
            "not allowed".into(),
            "é".into(),
            "x".repeat(65),
        ] {
            let mut request = request();
            if let Request::Chat {
                conversation_id, ..
            } = &mut request
            {
                *conversation_id = id;
            }
            assert!(encode_request(&request).is_err());
            let payload = postcard::to_allocvec(&request).unwrap();
            assert!(decode_request(&[REQUEST_MAGIC, payload.as_slice()].concat()).is_err());
        }
    }
    #[test]
    fn explicit_donor_snapshots_roundtrip_and_reject_oversized_raw_rosters() {
        let mut request = request();
        let Request::Chat { sources, .. } = &mut request else {
            unreachable!()
        };
        sources.push(Source {
            alias: "donor".into(),
            molecule: Molecule::dna("Donor", "ATGGCT", collagene_model::Topology::Linear).unwrap(),
        });
        let decoded = decode_request(&encode_request(&request).unwrap()).unwrap();
        assert!(
            matches!(decoded, Request::Chat {sources,..} if sources.len()==1 && sources[0].alias=="donor" && sources[0].molecule.name=="Donor")
        );
        let Request::Chat { sources, .. } = &mut request else {
            unreachable!()
        };
        *sources = (0..MAX_SOURCES)
            .map(|index| Source {
                alias: format!("donor_{index}"),
                molecule: Molecule::dna("Donor", "ATGC", collagene_model::Topology::Linear)
                    .unwrap(),
            })
            .collect();
        assert!(encode_request(&request).is_err());
        let raw = postcard::to_allocvec(&request).unwrap();
        assert!(decode_request(&[REQUEST_MAGIC, raw.as_slice()].concat()).is_err());
    }
    #[test]
    fn malicious_history_lengths_are_rejected_on_decode() {
        let mut request = request();
        if let Request::Chat { messages, .. } = &mut request {
            *messages = (0..13)
                .map(|index| Message {
                    role: if index % 2 == 0 {
                        Role::User
                    } else {
                        Role::Assistant
                    },
                    content: "x".into(),
                })
                .collect();
        }
        let payload = postcard::to_allocvec(&request).unwrap();
        let bytes = [REQUEST_MAGIC, payload.as_slice()].concat();
        assert!(decode_request(&bytes).is_err());
        if let Request::Chat { messages, .. } = &mut request {
            *messages = vec![Message {
                role: Role::User,
                content: "x".repeat(MAX_MESSAGE_BYTES + 1),
            }];
        }
        let payload = postcard::to_allocvec(&request).unwrap();
        assert!(decode_request(&[REQUEST_MAGIC, payload.as_slice()].concat()).is_err());
    }
    #[test]
    fn empty_catalog_is_valid_and_selection_and_connection_bounds_are_checked() {
        let response = Response::Models(ModelCatalog::default());
        assert_eq!(
            decode_response(&encode_response(&response).unwrap()).unwrap(),
            response
        );
        let bad = Request::TestConnection {
            selection: ModelChoice {
                connection_id: "unknown".into(),
                model: String::new(),
            },
        };
        assert!(encode_request(&bad).is_err());
        let input = ConnectionInput {
            id: "local".into(),
            name: "Local".into(),
            kind: ConnectionKind::OpenAiCompatible,
            endpoint: "http://127.0.0.1:8000/v1".into(),
            default_model: String::new(),
            api_key: None,
            clear_api_key: false,
            enabled: true,
        };
        let request = Request::Configure {
            connections: vec![input; MAX_CONNECTIONS + 1],
            default_connection: None,
            enabled: true,
        };
        let payload = postcard::to_allocvec(&request).unwrap();
        assert!(decode_request(&[REQUEST_MAGIC, payload.as_slice()].concat()).is_err());
        let response = Response::Models(ModelCatalog {
            connections: vec![ConnectionModels {
                connection_id: "local".into(),
                models: (0..MAX_MODELS + 1).map(|i| format!("model-{i}")).collect(),
                error: None,
            }],
        });
        assert!(encode_response(&response).is_err());
    }
    #[test]
    fn stream_rejects_skipped_repeated_and_out_of_range_model_request_counts() {
        let request = |count| Response::Progress(Progress::ModelRequestStarted { count });
        assert!(encode_stream_frame(&request(0)).is_err());
        assert!(encode_stream_frame(&request(MAX_MODEL_REQUESTS + 1)).is_err());
        let first = encode_stream_frame(&request(1)).unwrap();
        let second = encode_stream_frame(&request(2)).unwrap();
        let mut decoder = StreamDecoder::default();
        assert!(decoder.push(&second).is_err());
        let mut decoder = StreamDecoder::default();
        assert_eq!(decoder.push(&first).unwrap(), vec![request(1)]);
        assert_eq!(decoder.push(&second).unwrap(), vec![request(2)]);
        assert!(decoder.push(&second).is_err());
    }

    #[test]
    fn stream_handles_split_frames_and_rejects_missing_or_repeated_completion() {
        let events = vec![
            Response::Progress(Progress::ToolCall(ToolCall {
                index: 1,
                name: "translate_cds".into(),
                stage: ToolStage::Started,
                details: "Feature: 1".into(),
            })),
            Response::Progress(Progress::ToolCall(ToolCall {
                index: 1,
                name: "translate_cds".into(),
                stage: ToolStage::Completed,
                details: "Protein length: 10".into(),
            })),
            Response::Answer {
                message: "Done".into(),
                model: "model".into(),
                tools_used: vec!["translate_cds".into()],
                proposal: None,
            },
        ];
        let bytes: Vec<_> = events
            .iter()
            .flat_map(|event| encode_stream_frame(event).unwrap())
            .collect();
        for chunk in [1, 3, 7, bytes.len()] {
            let mut decoder = StreamDecoder::default();
            let mut decoded = vec![];
            for part in bytes.chunks(chunk) {
                decoded.extend(decoder.push(part).unwrap());
            }
            decoder.finish().unwrap();
            assert_eq!(decoded, events);
        }
        let mut decoder = StreamDecoder::default();
        decoder
            .push(&encode_stream_frame(&events[0]).unwrap())
            .unwrap();
        assert!(
            decoder
                .push(&encode_stream_frame(&events[2]).unwrap())
                .is_err()
        );
        let mut decoder = StreamDecoder::default();
        decoder
            .push(&encode_stream_frame(&events[0]).unwrap())
            .unwrap();
        decoder
            .push(&encode_stream_frame(&events[1]).unwrap())
            .unwrap();
        assert!(
            decoder
                .push(&encode_stream_frame(&events[1]).unwrap())
                .is_err()
        );
        assert!(
            StreamDecoder::default()
                .push(&u32::MAX.to_le_bytes())
                .is_err()
        );
    }
}
