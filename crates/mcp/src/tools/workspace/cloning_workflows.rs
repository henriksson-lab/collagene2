//! Current cloning documents in immutable MCP workspace snapshots.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, output},
    },
    session::references::WorkspaceRef,
};
use collagene_core::{
    documents::{
        workflow_session::{self, Session},
        workspace::Workspace,
    },
    material::{lineage::EventBinding, workflow_outputs},
    planning::workflow::{self, Builder, Workflow, authoring, lab_settings::LabSettings},
};
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{Value, json};

#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum Action {
    List,
    Schema {
        subject: authoring::SchemaSubject,
    },
    Read {
        id: u64,
    },
    Create {
        name: String,
    },
    Capture {
        id: u64,
        expected: String,
        source: EventBinding,
        range: Option<(usize, usize)>,
        #[schemars(with = "Option<serde_json::Value>")]
        selection: Option<collagene_core::material::run::MaterialSelection>,
        reverse: bool,
    },
    Update {
        id: u64,
        expected: String,
        name: Option<String>,
        #[schemars(with = "Option<serde_json::Value>")]
        builder: Option<Builder>,
        settings: Option<LabSettings>,
    },
    EditSteps {
        id: u64,
        expected: String,
        #[schemars(with = "serde_json::Value")]
        edit: authoring::Edit,
    },
    Resolve {
        id: u64,
        expected: String,
    },
    Export {
        id: u64,
        expected: String,
        format: Format,
    },
}
#[derive(Debug, Clone, Copy, Deserialize, JsonSchema)]
pub enum Format {
    Html,
    Pdf,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub workspace: WorkspaceRef,
    pub action: Action,
}

fn document<'a>(
    state: &'a Session,
    id: u64,
    expected: Option<&str>,
) -> Result<&'a Workflow, ErrorData> {
    let workflow = &state
        .documents
        .iter()
        .find(|document| document.id == id)
        .ok_or_else(|| bad("Cloning workflow is unavailable."))?
        .workflow;
    if let Some(expected) = expected {
        if workflow.fingerprint().map_err(bad)? != expected {
            return Err(bad("Cloning workflow changed."));
        }
    }
    Ok(workflow)
}
fn summary(id: u64, workflow: &Workflow) -> Result<Value, ErrorData> {
    Ok(
        json!({"id":id,"name":workflow.name,"revision":workflow.fingerprint().map_err(bad)?,
        "builder_enabled":workflow.builder_enabled(),"components":workflow.components.len(),
        "steps":workflow.plan.steps.len()}),
    )
}
fn prepare(frame: Workspace, mut workflow: Workflow) -> Result<Workflow, ErrorData> {
    // Native persistence keeps derived steps synchronized with the builder.
    // An incomplete draft clears stale steps through this same core operation.
    let _ = workflow.refresh_builder();
    use collagene_library_sharing::service::{Outcome, Request};
    match (Request::CaptureWorkflow {
        workspace: frame,
        workflow,
    })
    .execute()
    .map_err(bad)?
    {
        Outcome::WorkflowCaptured { workflow, .. } => Ok(workflow),
        _ => Err(bad("Unexpected workflow source preparation result.")),
    }
}
fn replace(state: &mut Session, id: u64, workflow: Workflow) -> Result<(), ErrorData> {
    workflow.validate().map_err(bad)?;
    state
        .documents
        .iter_mut()
        .find(|document| document.id == id)
        .ok_or_else(|| bad("Cloning workflow is unavailable."))?
        .workflow = workflow;
    Ok(())
}

#[tool_router(router = cloning_workflow_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Read and edit current-format cloning Workflow documents retained in an exact immutable workspace snapshot. Schema returns the native builder/step/settings JSON schema as an artifact for precise authoring. List returns workflow IDs/revisions; Read returns a JSON artifact with the single native Workflow representation. Capture adds an exact source event/range using native lineage checks. Update changes the builder/settings; EditSteps uses the existing typed graph editor and disables the builder. Resolve deterministically regenerates/checks the design. Export reconstructs and produces HTML/PDF. Mutations return a NEW workspace reference, never overwrite the caller snapshot. Use that returned reference for subsequent calls. Saved documents are drafts, not inherited verification. Browser live-tab actions use WebMCP; native tools operate saved/imported workspace snapshots."
    )]
    pub(crate) async fn cloning_workflows(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        let server = self.clone();
        self.compute(move || server.workflow_documents(args)).await
    }
}
impl CollageneServer {
    fn workflow_documents(&self, args: Query) -> Result<CallToolResult, ErrorData> {
        let mut frame = self.session.restore_workspace(&args.workspace)?;
        let mut state = Session::from_attachments(&frame.attachments).map_err(bad)?;
        state.validate_workspace(&frame).map_err(bad)?;
        let (id, detail) = match args.action {
            Action::List => {
                let documents = state
                    .documents
                    .iter()
                    .map(|document| summary(document.id, &document.workflow))
                    .collect::<Result<Vec<_>, _>>()?;
                return output(json!({"workflows":documents,"workspace":args.workspace}));
            }
            Action::Schema { subject } => {
                let filename = match subject {
                    authoring::SchemaSubject::Builder => "workflow-builder.schema.json",
                    authoring::SchemaSubject::StepEdit => "workflow-steps.schema.json",
                    authoring::SchemaSubject::LabSettings => "workflow-settings.schema.json",
                };
                let schema = authoring::schema_json(subject).map_err(bad)?;
                let artifact_id =
                    self.session
                        .text_artifact(schema, "application/schema+json", filename)?;
                return output(json!({"schema_artifact_id":artifact_id,"subject":subject}));
            }
            Action::Read { id } => {
                let workflow = document(&state, id, None)?;
                let artifact = self.session.text_artifact(
                    bounded_json_limit(workflow, 32 << 20)?,
                    "application/json",
                    "cloning-workflow.json",
                )?;
                return output(
                    json!({"workflow":summary(id,workflow)?,"artifact_id":artifact,"workspace":args.workspace}),
                );
            }
            Action::Create { name } => {
                if state.documents.len() >= workflow_session::MAX_DOCUMENTS {
                    return Err(bad("Too many cloning workflows."));
                }
                let id = state
                    .documents
                    .iter()
                    .map(|document| document.id)
                    .max()
                    .unwrap_or(0)
                    .checked_add(1)
                    .filter(|id| *id < u64::MAX)
                    .ok_or_else(|| bad("Workflow IDs exhausted."))?;
                let workflow = Workflow::new(name);
                workflow.validate_structure().map_err(bad)?;
                state
                    .documents
                    .push(workflow_session::Document { id, workflow });
                let tab = format!("cloning-workflow:{id}");
                state.open_tabs.push(tab.clone());
                state.active_tab = Some(tab);
                state.destination = Some(id);
                (id, json!({"action":"created"}))
            }
            Action::Capture {
                id,
                expected,
                source,
                range,
                selection,
                reverse,
            } => {
                let workflow = document(&state, id, Some(&expected))?.clone();
                let request = workflow_outputs::Capture {
                    workspace: frame.clone(),
                    workflow,
                    source,
                    selection,
                    range,
                    reverse,
                };
                let captured = request.execute().map_err(bad)?;
                captured.validate_for(&request).map_err(bad)?;
                replace(&mut state, id, prepare(frame.clone(), captured.workflow)?)?;
                (id, json!({"action":"captured"}))
            }
            Action::Update {
                id,
                expected,
                name,
                builder,
                settings,
            } => {
                let mut workflow = document(&state, id, Some(&expected))?.clone();
                if let Some(name) = name {
                    workflow.plan.name = name.clone();
                    workflow.name = name;
                }
                if let Some(builder) = builder {
                    workflow.builder = Some(builder);
                }
                if let Some(settings) = settings {
                    workflow.lab_settings = settings;
                }
                let _ = workflow.refresh_builder();
                replace(&mut state, id, workflow)?;
                (id, json!({"action":"updated"}))
            }
            Action::EditSteps { id, expected, edit } => {
                let workflow = document(&state, id, Some(&expected))?.clone();
                let changed = authoring::Request { workflow, edit }.apply().map_err(bad)?;
                replace(&mut state, id, changed)?;
                (id, json!({"action":"edited"}))
            }
            Action::Resolve { id, expected } => {
                let workflow = document(&state, id, Some(&expected))?.clone();
                let result = workflow::resolve(workflow).map_err(bad)?;
                let detail = json!({"action":"resolved","assessment":result.assessment});
                replace(&mut state, id, result.workflow)?;
                (id, detail)
            }
            Action::Export {
                id,
                expected,
                format,
            } => {
                let workflow = document(&state, id, Some(&expected))?.clone();
                let resolved = workflow::resolve(workflow).map_err(bad)?;
                let revision = resolved.workflow.fingerprint().map_err(bad)?;
                let (format, mime, filename) = match format {
                    Format::Html => (
                        collagene_core::output::workflow_protocol::Format::Html,
                        "text/html",
                        "cloning-protocol.html",
                    ),
                    Format::Pdf => (
                        collagene_core::output::workflow_protocol::Format::Pdf,
                        "application/pdf",
                        "cloning-protocol.pdf",
                    ),
                };
                let artifact = collagene_core::output::workflow_protocol::export(
                    &resolved.workflow,
                    format,
                    &revision,
                )
                .map_err(bad)?;
                let length = artifact.bytes.len();
                let artifact_id = self
                    .session
                    .binary_artifact(artifact.bytes, mime, filename)?;
                return output(
                    json!({"artifact_id":artifact_id,"bytes":length,"mime":mime,"filename":filename,
                    "source_revision":expected,"resolved_revision":revision,"workspace":args.workspace}),
                );
            }
        };
        let receipt = json!({"workflow":summary(id,document(&state,id,None)?)?,"result":detail});
        state.store(&mut frame.attachments).map_err(bad)?;
        frame.validate().map_err(bad)?;
        let text = bounded_json_limit(&receipt, 1 << 20)?;
        self.session.commit_workspace_outputs_named(frame,Some((text,receipt)),None,"workflow-edit.json",
            "Current cloning document saved in a new immutable workspace snapshot; resolve/export reconstructs the design.")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::{Molecule, Topology};

    fn reference(value: &Value) -> WorkspaceRef {
        let id = value["workspace"]["id"].as_str().unwrap().to_string();
        WorkspaceRef {
            revision: id.clone(),
            id,
        }
    }
    fn synthetic(name: &str, length: usize, mut seed: u64) -> Molecule {
        let bases = (0..length)
            .map(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                b"ACGT"[(seed & 3) as usize] as char
            })
            .collect::<String>();
        Molecule::dna(name, &bases, Topology::Linear).unwrap()
    }
    #[test]
    fn current_workflow_tools_keep_snapshots_pinned_and_export_reconstructed_protocol() {
        let server = CollageneServer::default();
        let frame = Workspace::from_documents(
            "Cloning tools",
            vec![
                synthetic("Backbone", 1200, 731),
                synthetic("Insert", 500, 879),
            ],
            0,
        )
        .unwrap();
        let original = server
            .session
            .commit_workspace(frame.clone())
            .unwrap()
            .structured_content
            .unwrap();
        let original_ref = reference(&original);
        let call = |workspace: WorkspaceRef, action| {
            server
                .workflow_documents(Query { workspace, action })
                .unwrap()
                .structured_content
                .unwrap()
        };
        for subject in [
            authoring::SchemaSubject::Builder,
            authoring::SchemaSubject::StepEdit,
            authoring::SchemaSubject::LabSettings,
        ] {
            let schema = call(original_ref.clone(), Action::Schema { subject });
            assert!(schema["schema_artifact_id"].as_str().is_some());
        }
        let created = call(
            original_ref.clone(),
            Action::Create {
                name: "MCP Gibson".into(),
            },
        );
        let id = created["receipt"]["workflow"]["id"].as_u64().unwrap();
        let mut current = reference(&created);
        let mut expected = created["receipt"]["workflow"]["revision"]
            .as_str()
            .unwrap()
            .to_string();
        let unchanged = server.session.restore_workspace(&original_ref).unwrap();
        assert!(
            Session::from_attachments(&unchanged.attachments)
                .unwrap()
                .documents
                .is_empty()
        );
        assert!(
            server
                .workflow_documents(Query {
                    workspace: current.clone(),
                    action: Action::Update {
                        id,
                        expected: "0".repeat(64),
                        name: Some("Wrong".into()),
                        builder: None,
                        settings: None,
                    }
                })
                .is_err()
        );
        for (index, range) in [(0, (50, 1100)), (1, (40, 450))] {
            let document = &frame.documents[index];
            let event = frame
                .history
                .iter()
                .find(|event| Some(&event.id) == document.head_event.as_ref())
                .unwrap();
            let captured = call(
                current.clone(),
                Action::Capture {
                    id,
                    expected: expected.clone(),
                    source: EventBinding {
                        document_id: event.document_id.clone(),
                        event_id: event.id.clone(),
                        revision: event.revision.clone(),
                    },
                    range: Some(range),
                    selection: None,
                    reverse: false,
                },
            );
            current = reference(&captured);
            expected = captured["receipt"]["workflow"]["revision"]
                .as_str()
                .unwrap()
                .to_string();
        }
        let saved = server.session.restore_workspace(&current).unwrap();
        let state = Session::from_attachments(&saved.attachments).unwrap();
        let workflow = document(&state, id, None).unwrap();
        let builder = Builder {
            enabled: true,
            circular: true,
            method: Some(workflow::BuilderMethod::Overlap(
                workflow::overlap::Settings::new(
                    collagene_core::cloning::overlap::profiles::OverlapMethod::Gibson,
                    20,
                ),
            )),
            arrangement: workflow
                .components
                .iter()
                .map(|component| workflow::Placement::Component {
                    component: component.id.clone(),
                    reverse: false,
                })
                .collect(),
        };
        let updated = call(
            current,
            Action::Update {
                id,
                expected,
                name: None,
                builder: Some(builder),
                settings: None,
            },
        );
        let updated_ref = reference(&updated);
        let updated_revision = updated["receipt"]["workflow"]["revision"]
            .as_str()
            .unwrap()
            .to_string();
        let resolved = call(
            updated_ref,
            Action::Resolve {
                id,
                expected: updated_revision,
            },
        );
        assert_eq!(
            resolved["receipt"]["result"]["assessment"]["status"],
            "MatchesBuilder"
        );
        let resolved_ref = reference(&resolved);
        let revision = resolved["receipt"]["workflow"]["revision"]
            .as_str()
            .unwrap()
            .to_string();
        let exported = call(
            resolved_ref.clone(),
            Action::Export {
                id,
                expected: revision.clone(),
                format: Format::Pdf,
            },
        );
        assert!(exported["bytes"].as_u64().unwrap() > 1000);
        assert_eq!(exported["source_revision"], revision);
        let read = call(resolved_ref, Action::Read { id });
        assert!(read["artifact_id"].as_str().is_some());
    }
}
