//! Thin current-Workflow tools. Native jobs own resolution and protocol output.
use serde::{Deserialize, Serialize};
const MAX_REQUEST: usize = 64 * 1024;
const MAX_CHUNK: usize = 16 * 1024;
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Pin {
    pub workspace_epoch: u64,
    pub connection_epoch: u64,
    pub workflow_id: u64,
    pub authored_revision: u64,
    pub fingerprint: String,
}
impl Pin {
    fn require(&self, current: &Self) -> Result<(), String> {
        if self == current {
            Ok(())
        } else {
            Err("Workflow, workspace or connection changed; read workflow context again.".into())
        }
    }
}
fn arguments<T: serde::de::DeserializeOwned>(text: &str) -> Result<T, String> {
    if text.len() > MAX_REQUEST || !text.trim_start().starts_with('{') {
        return Err("Workflow arguments require an object of at most 64 KiB.".into());
    }
    serde_json::from_str(text).map_err(|error| error.to_string())
}
fn chunk(
    value: &impl Serialize,
    offset: usize,
    maximum: usize,
) -> Result<serde_json::Value, String> {
    if maximum == 0 || maximum > MAX_CHUNK {
        return Err("Read at most 16 KiB per chunk.".into());
    }
    collagene_core::encoding::bounded_json::preflight(value, 32 * 1024 * 1024)
        .map_err(|error| error.to_string())?;
    let encoded = serde_json::to_string(value).map_err(|error| error.to_string())?;
    encoded_chunk(&encoded, offset, maximum)
}
fn encoded_chunk(
    encoded: &str,
    offset: usize,
    maximum: usize,
) -> Result<serde_json::Value, String> {
    if maximum == 0 || maximum > MAX_CHUNK {
        return Err("Read at most 16 KiB per chunk.".into());
    }
    if offset > encoded.len() || !encoded.is_char_boundary(offset) {
        return Err("Use the previous chunk's next_offset.".into());
    }
    let mut end = offset.saturating_add(maximum).min(encoded.len());
    while !encoded.is_char_boundary(end) {
        end -= 1;
    }
    if end == offset && offset < encoded.len() {
        return Err("Increase maximum to fit the next character.".into());
    }
    Ok(
        serde_json::json!({"encoding":"json-text","offset":offset,"next_offset":end,"total_bytes":encoded.len(),"complete":end==encoded.len(),"text":&encoded[offset..end]}),
    )
}
pub(crate) fn definitions() -> String {
    let object = serde_json::json!({"type":"object"});
    let expected = serde_json::json!({"expected":object});
    let schemas = [
        (
            "schema",
            "Read native Workflow schema",
            "Fetch canonical native JSON Schema for Builder, StepEdit or LabSettings, then poll this tool and concatenate bounded JSON-text chunks. No browser schema generator is used.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["subject","offset","maximum"],"properties":{"subject":{"enum":["Builder","StepEdit","LabSettings"]},"offset":{"type":"integer","minimum":0},"maximum":{"type":"integer","minimum":1,"maximum":16384}}}),
            true,
        ),
        (
            "context",
            "Read current Workflow tab",
            "Read active or named workflow context, exact edit pin, status and paged workflow/source-document identities. Source pins can be used by workflow_collect without switching tabs.",
            serde_json::json!({"type":"object","additionalProperties":false,"properties":{"workflow_id":{"type":"integer","minimum":1},"offset":{"type":"integer","minimum":0},"limit":{"type":"integer","minimum":1,"maximum":100},"source_offset":{"type":"integer","minimum":0},"source_limit":{"type":"integer","minimum":1,"maximum":25}}}),
            true,
        ),
        (
            "create",
            "Create Workflow tab",
            "Create and open a workflow using the normal controller. Collect components before declaring the builder or steps.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["name"],"properties":{"name":{"type":"string","minLength":1,"maxLength":256}}}),
            false,
        ),
        (
            "read",
            "Read pinned Workflow data",
            "Read shared Rust workflow JSON in bounded UTF-8 chunks. Start at offset zero, concatenate text, continue at next_offset. Section: workflow, builder, or settings.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["expected","section","offset","maximum"],"properties":{"expected":object,"section":{"enum":["workflow","builder","settings"]},"offset":{"type":"integer","minimum":0},"maximum":{"type":"integer","minimum":1,"maximum":16384}}}),
            true,
        ),
        (
            "update",
            "Edit pinned Workflow",
            "change.kind is name, builder, settings, or steps, with matching name/builder/settings/steps field. Use the exact shared Rust JSON from read. Steps must explicitly choose retain_builder; keeping intent retains its target but disables automatic builder writes. Edits invalidate calculations.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["expected","change"],"properties":{"expected":object,"change":object}}),
            false,
        ),
        (
            "collect",
            "Collect pinned DNA component",
            "Collect whole DNA or a nonempty half-open range from an exact source-document pin returned by workflow_context or collagene_current_context. Poll context until collecting is false.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["expected","source","range"],"properties":{"expected":object,"source":object,"range":{"oneOf":[{"type":"null"},{"type":"array","minItems":2,"maxItems":2,"items":{"type":"integer","minimum":0}}]}}}),
            false,
        ),
        (
            "resolve",
            "Resolve pinned Workflow",
            "Start the existing native calculation for the exact workflow edit. Poll status using the returned job token.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["expected"],"properties":expected}),
            false,
        ),
        (
            "status",
            "Read Workflow job status",
            "Poll exact resolve/export job token. Authored edits, workspace/connection replacement or newer jobs invalidate it. Successful resolution returns a fresh pin.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["job"],"properties":{"job":object}}),
            true,
        ),
        (
            "export",
            "Export pinned protocol",
            "Export resolved workflow PDF or HTML through the existing native artifact/download path. Poll status with the returned job token.",
            serde_json::json!({"type":"object","additionalProperties":false,"required":["expected","format"],"properties":{"expected":object,"format":{"enum":["pdf","html"]}}}),
            false,
        ),
    ];
    serde_json::to_string(
        &schemas
            .into_iter()
            .map(|(suffix, title, description, schema, read)| {
                serde_json::json!([
                    format!("collagene_workflow_{suffix}"),
                    title,
                    description,
                    schema,
                    read
                ])
            })
            .collect::<Vec<_>>(),
    )
    .expect("fixed schemas serialize")
}
#[cfg(target_arch = "wasm32")]
mod browser {
    use super::*;
    use crate::{
        workflow::view::{Controller, Handle},
        workspace::session::WorkspaceSession,
    };
    use collagene_core::planning::workflow::authoring::SchemaSubject;
    use collagene_core::{
        planning::{
            plan::Operation,
            workflow::{Builder, Workflow, lab_settings::LabSettings},
        },
        protocol::request::Request,
    };
    use leptos::prelude::*;
    use std::collections::BTreeMap;
    use std::sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    };
    use wasm_bindgen_futures::spawn_local;
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Schema {
        subject: SchemaSubject,
        offset: usize,
        maximum: usize,
    }
    #[derive(Clone)]
    struct SchemaState {
        result: Option<Result<String, String>>,
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Context {
        workflow_id: Option<u64>,
        #[serde(default)]
        offset: usize,
        limit: Option<usize>,
        #[serde(default)]
        source_offset: usize,
        source_limit: Option<usize>,
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Expected {
        expected: Pin,
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Create {
        name: String,
    }
    #[derive(Deserialize)]
    #[serde(rename_all = "snake_case")]
    enum Section {
        Workflow,
        Builder,
        Settings,
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Read {
        expected: Pin,
        section: Section,
        offset: usize,
        maximum: usize,
    }
    #[derive(Deserialize)]
    #[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
    enum Change {
        Name {
            name: String,
        },
        Builder {
            builder: Builder,
        },
        Settings {
            settings: LabSettings,
        },
        Steps {
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Operation,256>")]
            steps: Vec<Operation>,
            retain_builder: bool,
        },
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct UpdateRequest {
        expected: Pin,
        change: Change,
    }
    fn explicit_range<'de, D: serde::Deserializer<'de>>(
        deserializer: D,
    ) -> Result<Option<(usize, usize)>, D::Error> {
        Option::<(usize, usize)>::deserialize(deserializer)
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Collect {
        expected: Pin,
        source: crate::ai::web_mcp::Pin,
        #[serde(deserialize_with = "explicit_range")]
        range: Option<(usize, usize)>,
    }
    #[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
    #[serde(rename_all = "snake_case")]
    enum Kind {
        Resolve,
        Export,
    }
    #[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Job {
        expected: Pin,
        kind: Kind,
        ticket: u64,
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Status {
        job: Job,
    }
    #[derive(Deserialize)]
    #[serde(rename_all = "snake_case")]
    enum Format {
        Pdf,
        Html,
    }
    #[derive(Deserialize)]
    #[serde(deny_unknown_fields)]
    struct Export {
        expected: Pin,
        format: Format,
    }
    #[derive(Clone)]
    struct ExportState {
        job: Job,
        result: Option<Result<String, String>>,
    }
    #[derive(Clone, Copy)]
    pub(crate) struct Bridge {
        workflows: Controller,
        session: WorkspaceSession,
        exports: RwSignal<Option<ExportState>>,
        next_export: StoredValue<u64>,
        alive: StoredValue<Arc<AtomicBool>>,
        schemas: RwSignal<BTreeMap<String, SchemaState>>,
        schema_epoch: StoredValue<Option<u64>>,
    }
    impl Bridge {
        pub(crate) fn new(workflows: Controller, session: WorkspaceSession) -> Self {
            let alive = Arc::new(AtomicBool::new(true));
            let cleanup = alive.clone();
            on_cleanup(move || cleanup.store(false, Ordering::Relaxed));
            Self {
                workflows,
                session,
                exports: RwSignal::new(None),
                next_export: StoredValue::new(0),
                alive: StoredValue::new(alive),
                schemas: RwSignal::new(BTreeMap::new()),
                schema_epoch: StoredValue::new(None),
            }
        }
        fn pin(self, id: u64) -> Result<Pin, String> {
            if self.session.workspace_restoring.get_untracked() {
                return Err("Workspace is busy".into());
            }
            self.workflows.entries.with_untracked(|entries| {
                let entry = entries
                    .iter()
                    .find(|entry| entry.id == id)
                    .ok_or("Workflow is unavailable")?;
                Ok(Pin {
                    workspace_epoch: self.session.workspace_epoch.get_untracked(),
                    connection_epoch: untrack(crate::library::library_client::analysis_connection)
                        .0,
                    workflow_id: id,
                    authored_revision: entry.revision,
                    fingerprint: entry.data.fingerprint()?,
                })
            })
        }
        fn guard(self, expected: &Pin) -> Result<Handle, String> {
            expected.require(&self.pin(expected.workflow_id)?)?;
            if !untrack(crate::library::library_client::analysis_connection).1 {
                return Err("Connect to the lab before updating a workflow.".into());
            }
            Ok(Handle {
                controller: self.workflows,
                id: expected.workflow_id,
            })
        }
        fn context(self, id: Option<u64>) -> Result<serde_json::Value, String> {
            self.context_page(id, 0, 50)
        }
        fn context_page(
            self,
            id: Option<u64>,
            offset: usize,
            limit: usize,
        ) -> Result<serde_json::Value, String> {
            if limit == 0 || limit > 100 {
                return Err("List at most 100 workflows per page.".into());
            }
            let (listed, total) = self.workflows.entries.with_untracked(|entries| {
                let rows=entries.iter().skip(offset).take(limit).map(|entry|serde_json::json!({
                    "id":entry.id,"name":entry.data.name.chars().take(256).collect::<String>()
                })).collect::<Vec<_>>();
                (rows, entries.len())
            });
            if offset > total {
                return Err("Workflow page offset is outside the current list.".into());
            }
            let current = if let Some(id) = id {
                let pin = self.pin(id)?;
                self.workflows.entries.with_untracked(|entries| {
                    let entry=entries.iter().find(|entry|entry.id==id).ok_or("Workflow is unavailable")?;
                    let assessment=entry.assessment.as_ref().map(|assessment|serde_json::json!({
                        "label":assessment.label(),"detail":assessment.detail
                    }));
                    Ok::<_,String>(serde_json::json!({
                        "pin":pin,"name":entry.data.name,"builder_enabled":entry.data.builder_enabled(),
                        "component_count":entry.data.components.len(),"step_count":entry.data.plan.steps.len(),
                        "collecting":self.workflows.collecting(id),"running":entry.running,
                        "error":entry.error,"assessment":assessment
                    }))
                })?
            } else {
                serde_json::Value::Null
            };
            let next = offset.saturating_add(limit);
            Ok(serde_json::json!({
                "scope":"workflow_documents","current":current,"workflows":listed,
                "workflow_count":total,"next_offset":(next<total).then_some(next)
            }))
        }
        fn job_status(self, job: Job, current: Pin) -> Result<serde_json::Value, String> {
            if job.kind == Kind::Export {
                self.exports.with_untracked(|state| {
                    let state=state.as_ref().filter(|state|state.job==job)
                        .ok_or("The export job was superseded")?;
                    Ok(match &state.result {
                        None=>serde_json::json!({"phase":"running","pin":current}),
                        Some(Ok(filename))=>serde_json::json!({"phase":"downloaded","filename":filename,"pin":current}),
                        Some(Err(error))=>serde_json::json!({"phase":"failed","error":error,"pin":current}),
                    })
                })
            } else {
                let (id, phase) = self.workflows.entries.with_untracked(|entries| {
                    let entry = entries
                        .iter()
                        .find(|entry| entry.id == current.workflow_id)
                        .ok_or("Workflow is unavailable")?;
                    if entry.ticket != job.ticket {
                        return Err("The calculation job was superseded.".to_string());
                    }
                    Ok((
                        entry.id,
                        if entry.running {
                            "running"
                        } else if !entry.error.is_empty() {
                            "failed"
                        } else {
                            "complete"
                        },
                    ))
                })?;
                Ok(serde_json::json!({"phase":phase,"workflow":self.context(Some(id))?}))
            }
        }
        fn schema(self, request: Schema) -> Result<serde_json::Value, String> {
            if request.maximum == 0 || request.maximum > MAX_CHUNK {
                return Err("Read at most 16 KiB per chunk.".into());
            }
            let connection = untrack(crate::library::library_client::analysis_connection);
            if !connection.1 {
                return Err("Connect to the lab to read Workflow schemas.".into());
            }
            if self.schema_epoch.get_value() != Some(connection.0) {
                self.schemas.set(BTreeMap::new());
                self.schema_epoch.set_value(Some(connection.0));
            }
            let key = format!("{:?}", request.subject);
            let cached = self.schemas.with_untracked(|schemas| {
                schemas.get(&key).map(|state| {
                    let failed = state.result.as_ref().is_some_and(Result::is_err);
                    let result = match &state.result {
                        None => Ok(serde_json::json!({"phase":"running","subject":key})),
                        Some(Err(error)) => Err(error.clone()),
                        Some(Ok(json)) => encoded_chunk(json, request.offset, request.maximum),
                    };
                    (failed, result)
                })
            });
            if let Some((failed, result)) = cached {
                if failed {
                    self.schemas.update(|schemas| {
                        schemas.remove(&key);
                    });
                }
                return result;
            }
            self.schemas.update(|schemas| {
                schemas.insert(key.clone(), SchemaState { result: None });
            });
            let alive = self.alive.get_value();
            spawn_local(async move {
                let result = async {
                    use collagene_library_sharing::service;
                    let frame = service::Request::WorkflowSchema {
                        subject: request.subject,
                    }
                    .encode()?;
                    let session = crate::platform::analysis::NativeAnalysisSession::new()?;
                    let reply = session.library(frame.clone()).await?;
                    match service::Response::decode(&reply, &frame)? {
                        service::Outcome::WorkflowSchema { json } => {
                            if json.len() > 8 * 1024 * 1024 {
                                return Err("Workflow schema exceeds 8 MiB.".into());
                            }
                            Ok(json)
                        }
                        _ => Err("Unexpected native Workflow schema response.".into()),
                    }
                }
                .await;
                if alive.load(Ordering::Relaxed)
                    && self.schema_epoch.get_value() == Some(connection.0)
                    && untrack(crate::library::library_client::analysis_connection) == connection
                {
                    self.schemas.update(|schemas| {
                        schemas.insert(
                            key,
                            SchemaState {
                                result: Some(result),
                            },
                        );
                    });
                }
            });
            Ok(serde_json::json!({"phase":"started"}))
        }
        pub(crate) fn execute(self, tool: &str, text: &str) -> Result<String, String> {
            let value = match tool {
                "collagene_workflow_schema" => self.schema(arguments(text)?)?,
                "collagene_workflow_context" => {
                    let request: Context = arguments(text)?;
                    let mut context = self.context_page(
                        request.workflow_id.or_else(|| self.workflows.active_id()),
                        request.offset,
                        request.limit.unwrap_or(50),
                    )?;
                    let source_limit = request.source_limit.unwrap_or(25);
                    if source_limit == 0 || source_limit > 25 {
                        return Err("List at most 25 source documents per page.".into());
                    }
                    let (sources,count)=self.session.documents.with_untracked(|documents| {
                        let sources=documents.iter().skip(request.source_offset).take(source_limit).map(|document| {
                            let source=crate::workspace::session::current_event_binding(document);
                            serde_json::json!({"pin":crate::ai::web_mcp::Pin {workspace_epoch:self.session.workspace_epoch.get_untracked(),source},
                                "name":document.molecule.name.chars().take(128).collect::<String>(),
                                "length":document.molecule.sequence.len(),"alphabet":document.molecule.sequence.alphabet(),"topology":document.molecule.topology})
                        }).collect::<Vec<_>>();
                        (sources,documents.len())
                    });
                    if request.source_offset > count {
                        return Err("Source page offset is outside the current workspace.".into());
                    }
                    context["source_documents"] = serde_json::json!(sources);
                    context["source_document_count"] = serde_json::json!(count);
                    let next = request.source_offset.saturating_add(source_limit);
                    context["next_source_offset"] =
                        serde_json::json!((next < count).then_some(next));
                    context
                }
                "collagene_workflow_create" => {
                    let request: Create = arguments(text)?;
                    if request.name.trim().is_empty() || request.name.len() > 256 {
                        return Err("Use a workflow name of 1–256 bytes.".into());
                    }
                    if self.session.workspace_restoring.get_untracked()
                        || !untrack(crate::library::library_client::analysis_connection).1
                    {
                        return Err("Wait for the connected workspace to finish loading.".into());
                    }
                    let id = self.workflows.insert(
                        Workflow::new(request.name),
                        crate::workflow::view::ImportDisposition::Open,
                    )?;
                    self.context(Some(id))?
                }
                "collagene_workflow_read" => {
                    let request: Read = arguments(text)?;
                    let handle = self.guard(&request.expected)?;
                    let mut value = handle.with(|workflow| match request.section {
                        Section::Workflow => chunk(workflow, request.offset, request.maximum),
                        Section::Builder => {
                            chunk(&workflow.builder, request.offset, request.maximum)
                        }
                        Section::Settings => {
                            chunk(&workflow.lab_settings, request.offset, request.maximum)
                        }
                    })?;
                    value["pin"] = serde_json::to_value(request.expected)
                        .map_err(|error| error.to_string())?;
                    value
                }
                "collagene_workflow_update" => {
                    let request: UpdateRequest = arguments(text)?;
                    let handle = self.guard(&request.expected)?;
                    if self.workflows.collecting(handle.id) {
                        return Err("Wait for component collection to finish before editing workflow settings.".into());
                    }
                    handle.edit(|workflow| {
                        match request.change {
                            Change::Name { name } => workflow.name = name,
                            Change::Builder { builder } => {
                                if !builder.enabled {
                                    return Err(
                                        "Use a steps edit to author a manual workflow.".into()
                                    );
                                }
                                workflow.builder = Some(builder);
                            }
                            Change::Settings { settings } => workflow.lab_settings = settings,
                            Change::Steps {
                                steps,
                                retain_builder,
                            } => {
                                if retain_builder {
                                    if let Some(builder) = workflow.builder.as_mut() {
                                        builder.enabled = false;
                                    }
                                } else {
                                    workflow.builder = None;
                                }
                                workflow.plan.steps = steps;
                            }
                        }
                        Ok(())
                    })?;
                    self.context(Some(handle.id))?
                }
                "collagene_workflow_collect" => {
                    let request: Collect = arguments(text)?;
                    let handle = self.guard(&request.expected)?;
                    if request.source.workspace_epoch != request.expected.workspace_epoch {
                        return Err("The source belongs to a different workspace.".into());
                    }
                    let captured = self.session.workflow_capture_document(
                        &request.source.source.document_id,
                        request.range,
                    )?;
                    let actual = collagene_core::material::lineage::EventBinding {
                        document_id: captured.document.clone(),
                        event_id: captured.event.clone(),
                        revision: captured.molecule.revision(),
                    };
                    if actual != request.source.source {
                        return Err(
                            "The source event changed. Read its current context again.".into()
                        );
                    }
                    self.workflows
                        .send_capture(Some(handle.id), captured, None)?;
                    self.context(Some(handle.id))?
                }
                "collagene_workflow_resolve" => {
                    let request: Expected = arguments(text)?;
                    let handle = self.guard(&request.expected)?;
                    if self.workflows.collecting(handle.id) {
                        return Err(
                            "Wait for component collection to finish before resolving.".into()
                        );
                    }
                    let before = self.workflows.entries.with_untracked(|entries| {
                        entries
                            .iter()
                            .find(|entry| entry.id == handle.id)
                            .map(|entry| entry.ticket)
                    });
                    handle.check();
                    let ticket = self
                        .workflows
                        .entries
                        .with_untracked(|entries| {
                            entries
                                .iter()
                                .find(|entry| entry.id == handle.id)
                                .map(|entry| entry.ticket)
                        })
                        .ok_or("Workflow is unavailable")?;
                    if Some(ticket) == before {
                        return Err("Complete the workflow settings before resolving.".into());
                    }
                    serde_json::json!({"phase":"started","job":Job{expected:request.expected,kind:Kind::Resolve,ticket}})
                }
                "collagene_workflow_status" => {
                    let request: Status = arguments(text)?;
                    let current = self.pin(request.job.expected.workflow_id)?;
                    if current.workspace_epoch != request.job.expected.workspace_epoch
                        || current.connection_epoch != request.job.expected.connection_epoch
                        || current.authored_revision != request.job.expected.authored_revision
                    {
                        return Err("The workflow job was superseded.".into());
                    }
                    self.job_status(request.job, current)?
                }
                "collagene_workflow_export" => {
                    let request: Export = arguments(text)?;
                    let handle = self.guard(&request.expected)?;
                    if self.exports.with_untracked(|state| {
                        state.as_ref().is_some_and(|state| state.result.is_none())
                    }) {
                        return Err("A protocol export is already running.".into());
                    }
                    let (revision, job) =
                        handle.protocol_job(matches!(request.format, Format::Pdf))?;
                    let ticket = self
                        .next_export
                        .get_value()
                        .checked_add(1)
                        .ok_or("Export identity limit reached")?;
                    self.next_export.set_value(ticket);
                    let token = Job {
                        expected: request.expected,
                        kind: Kind::Export,
                        ticket,
                    };
                    self.exports.set(Some(ExportState {
                        job: token.clone(),
                        result: None,
                    }));
                    let alive = self.alive.get_value();
                    let expected = token.expected.clone();
                    let result_token = token.clone();
                    spawn_local(async move {
                        let result = async {
                            let guard_alive = alive.clone();
                            let current = move || -> Result<(), String> {
                                if !guard_alive.load(Ordering::Relaxed) {
                                    return Err("Workflow tools closed".into());
                                }
                                self.guard(&expected)?;
                                Ok(())
                            };
                            current()?;
                            let artifact = crate::platform::analysis::prepare_artifact(Request {
                                id: 0,
                                revision,
                                job,
                            })
                            .await?;
                            current()?;
                            artifact.save(current).await
                        }
                        .await;
                        if alive.load(Ordering::Relaxed) {
                            self.exports.update(|state| {
                                if let Some(state) =
                                    state.as_mut().filter(|state| state.job == result_token)
                                {
                                    state.result = Some(result);
                                }
                            });
                        }
                    });
                    serde_json::json!({"phase":"started","job":token})
                }
                _ => return Err("Unknown Workflow tool.".into()),
            };
            crate::ai::web_mcp::response(&value)
        }
    }
}
#[cfg(target_arch = "wasm32")]
pub(crate) use browser::Bridge;
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pins_bind_workspace_connection_document_revision_and_content() {
        let pin = Pin {
            workspace_epoch: 1,
            connection_epoch: 2,
            workflow_id: 3,
            authored_revision: 4,
            fingerprint: "a".repeat(64),
        };
        assert!(pin.require(&pin).is_ok());
        for changed in [
            Pin {
                workspace_epoch: 9,
                ..pin.clone()
            },
            Pin {
                connection_epoch: 9,
                ..pin.clone()
            },
            Pin {
                workflow_id: 9,
                ..pin.clone()
            },
            Pin {
                authored_revision: 9,
                ..pin.clone()
            },
            Pin {
                fingerprint: "b".repeat(64),
                ..pin.clone()
            },
        ] {
            assert!(pin.require(&changed).is_err());
        }
    }
    #[test]
    fn chunks_preserve_unicode_boundaries_and_exact_json() {
        let value = serde_json::json!({"name":"αβγ","builder":null});
        let mut offset = 0;
        let mut rebuilt = String::new();
        loop {
            let part = chunk(&value, offset, 5).unwrap();
            rebuilt.push_str(part["text"].as_str().unwrap());
            offset = part["next_offset"].as_u64().unwrap() as usize;
            if part["complete"] == true {
                break;
            }
        }
        assert_eq!(
            serde_json::from_str::<serde_json::Value>(&rebuilt).unwrap(),
            value
        );
        assert!(chunk(&value, usize::MAX, 5).is_err());
        assert!(chunk(&value, 0, MAX_CHUNK + 1).is_err());
    }
}
