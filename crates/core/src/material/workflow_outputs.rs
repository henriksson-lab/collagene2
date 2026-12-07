//! Capture workflow sources and publish native products without losing event lineage.
use crate::{
    documents::{history::DocumentHistory, workspace::Workspace},
    material::{
        lineage::{EventBinding, InputEventBinding},
        outputs, run,
    },
    planning::workflow::{self, Workflow},
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Capture {
    pub workspace: Workspace,
    pub workflow: Workflow,
    pub source: EventBinding,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub selection: Option<run::MaterialSelection>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub range: Option<(usize, usize)>,
    pub reverse: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Captured {
    pub context_revision: String,
    pub workflow: Workflow,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub workspace: Workspace,
    pub workflow: Workflow,
    pub options: outputs::Options,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Commit {
    pub context_revision: String,
    pub resolved: workflow::ResolvedWorkflow,
    pub output: outputs::Commit,
}
fn bad(message: impl Into<String>) -> Error {
    Error::Format(message.into())
}
fn resolve<'a>(workspace: &'a Workspace, binding: &EventBinding) -> Result<&'a Molecule, Error> {
    let event = workspace
        .history
        .iter()
        .find(|event| {
            event.id == binding.event_id
                && event.document_id == binding.document_id
                && event.revision == binding.revision
        })
        .ok_or_else(|| bad("The captured source event is unavailable."))?;
    workspace
        .revisions
        .get(&event.revision)
        .ok_or_else(|| bad("The captured source is unavailable."))
}
impl Capture {
    pub fn revision(&self) -> Result<String, Error> {
        self.workflow.fingerprint().map_err(bad)?;
        resolve(&self.workspace, &self.source)?;
        if let Some(selection) = &self.selection {
            selection.validate()?;
            if selection.event() != &self.source {
                return Err(bad(
                    "The selected material belongs to another source event.",
                ));
            }
        }
        crate::encoding::bounded_json::hash(&(
            "workflow-source-1",
            crate::material::lineage::workspace_receipt_fingerprint(&self.workspace)?,
            &self.workflow,
            &self.source,
            &self.selection,
            self.range,
            self.reverse,
        ))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Captured, Error> {
        let context_revision = self.revision()?;
        self.workflow.validate_captures_native().map_err(bad)?;
        let workspace = effective_workspace(&self.workspace, &self.workflow)?;
        validate_origins(&workspace, &self.workflow)?;
        let source = resolve(&workspace, &self.source)?;
        let mut workflow = self.workflow.clone();
        workflow
            .capture(
                source,
                self.source.document_id.clone(),
                self.source.event_id.clone(),
                self.range,
                self.reverse,
            )
            .map_err(bad)?;
        let discovery = run::inspect_material(&workspace, &self.source, &None)?;
        // A unique retained recipe identifies the product unambiguously. Never
        // reconstruct material from arbitrary imported sequence metadata.
        if self.selection.is_none() && discovery.origins.len() > 1 {
            return Err(bad(
                "Choose a single originating product before collecting this source.",
            ));
        }
        if let Some(selection) = self.selection.as_ref().or(discovery.origins.first()) {
            let inspection =
                run::inspect_material(&workspace, &self.source, &Some(selection.clone()))?;
            let origin = inspection
                .selected
                .ok_or_else(|| bad("The saved product could not be reconstructed."))?;
            workflow
                .components
                .last_mut()
                .ok_or_else(|| bad("Missing captured component."))?
                .material_origin = Some(origin);
        }
        let result = Captured {
            context_revision,
            workflow,
        };
        result.validate_for(self)?;
        Ok(result)
    }
}
impl Captured {
    pub fn validate_for(&self, request: &Capture) -> Result<(), Error> {
        if self.context_revision != request.revision()?
            || self.workflow.components.len() != request.workflow.components.len() + 1
        {
            return Err(bad("The workflow changed while collecting its source."));
        }
        self.workflow.validate_structure().map_err(bad)?;
        let component = self
            .workflow
            .components
            .last()
            .ok_or_else(|| bad("Missing source."))?;
        let input = self
            .workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == component.id)
            .ok_or_else(|| bad("Missing captured input."))?;
        if component.document != request.source.document_id
            || component.event != request.source.event_id
            || input.revision != request.source.revision
            || component.reverse != request.reverse
            || (component.start, component.end)
                != request.range.unwrap_or((0, input.molecule.sequence.len()))
        {
            return Err(bad("The captured source differs from the requested event."));
        }
        if let Some(origin) = &component.material_origin {
            origin.validate_workspace_receipt(&request.workspace, &request.source)?;
        }
        if let Some(selection) = &request.selection {
            if component
                .material_origin
                .as_ref()
                .map(run::MaterialOrigin::selection)
                .as_ref()
                != Some(selection)
            {
                return Err(bad(
                    "The collected product differs from the selected material.",
                ));
            }
        }
        let mut expected = request.workflow.clone();
        expected
            .capture(
                resolve(&request.workspace, &request.source)?,
                request.source.document_id.clone(),
                request.source.event_id.clone(),
                request.range,
                request.reverse,
            )
            .map_err(bad)?;
        let mut received = self.workflow.clone();
        received
            .components
            .last_mut()
            .ok_or_else(|| bad("Missing source."))?
            .material_origin = None;
        if received.fingerprint().map_err(bad)? != expected.fingerprint().map_err(bad)? {
            return Err(bad("The workflow changed during source capture."));
        }
        Ok(())
    }
}
impl Request {
    pub fn revision(&self) -> Result<String, Error> {
        self.options.validate()?;
        crate::encoding::bounded_json::hash(&(
            "workflow-products-1",
            crate::material::lineage::workspace_receipt_fingerprint(&self.workspace)?,
            self.workflow.fingerprint().map_err(bad)?,
            &self.options,
        ))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Commit, Error> {
        let context_revision = self.revision()?;
        let workspace = effective_workspace(&self.workspace, &self.workflow)?;
        validate_origins(&workspace, &self.workflow)?;
        let (resolved, evaluation) = workflow::resolve_for_protocol(self.workflow.clone())?;
        if !resolved
            .assessment
            .ready(resolved.workflow.builder_enabled())
        {
            return Err(bad("Finish the workflow before creating its product."));
        }
        let target = resolved
            .assessment
            .protocol_target
            .clone()
            .ok_or_else(|| bad("The workflow has no final product."))?;
        let mut plan = resolved.workflow.plan.clone();
        plan.target_revision = target.revision();
        plan.name = resolved.workflow.name.clone();
        crate::material::capsule::validate_plan_origins(&workspace, &plan)?;
        let mut workspace = workspace;
        let declaration = self.workflow.fingerprint().map_err(bad)?;
        let mut references = Vec::new();
        let mut bindings = Vec::new();
        for (index, input) in plan.inputs.iter().enumerate() {
            let captured = resolved
                .workflow
                .components
                .iter()
                .find(|component| component.id == input.id)
                .map(|component| EventBinding {
                    document_id: component.document.clone(),
                    event_id: component.event.clone(),
                    revision: input.revision.clone(),
                });
            let event = if let Some(event) = captured.filter(|binding| {
                resolve(&workspace, binding)
                    .is_ok_and(|molecule| molecule.revision() == input.revision)
            }) {
                event
            } else {
                // Frozen imports are independent references, never fabricated
                // replicas of the original source's historical event identity.
                if resolved.workflow.components.iter().any(|component| {
                    component.id == input.id && component.material_origin.is_some()
                }) {
                    return Err(bad(
                        "Open the source's retained history before reusing its saved material.",
                    ));
                }
                let binding = reference_event(
                    &mut workspace,
                    &format!("workflow-source-{}-{index}", &declaration[..24]),
                    input.molecule.clone(),
                )?;
                references.push(binding.document_id.clone());
                binding
            };
            bindings.push(InputEventBinding {
                input_id: input.id.clone(),
                event,
            });
        }
        let target_event = reference_event(
            &mut workspace,
            &format!("workflow-target-{}", &declaration[..24]),
            target,
        )?;
        references.push(target_event.document_id.clone());
        let mut output = if resolved.workflow.builder_enabled() {
            let evaluation =
                evaluation.ok_or_else(|| bad("The workflow has no current evaluation."))?;
            outputs::finalize_evaluated(
                &workspace,
                &plan,
                target_event,
                bindings,
                &self.options,
                evaluation,
            )?
        } else {
            // A builder-free reconstruction has no independent target. Binding
            // its calculated product creates a new verification request.
            outputs::finalize(&workspace, &plan, target_event, bindings, &self.options)?
        };
        output.hide_reference_documents(&references)?;
        let commit = Commit {
            context_revision,
            resolved,
            output,
        };
        commit.validate_for(self)?;
        Ok(commit)
    }
}
#[cfg(not(target_arch = "wasm32"))]
fn effective_workspace(workspace: &Workspace, workflow: &Workflow) -> Result<Workspace, Error> {
    if let Some(context) = &workflow.source_context {
        super::workflow_sources::merge(workspace, context)
    } else {
        workspace.validate()?;
        Ok(workspace.clone())
    }
}
fn resolve_request_source<'a>(
    request: &'a Request,
    binding: &EventBinding,
) -> Result<&'a Molecule, Error> {
    resolve(&request.workspace, binding).or_else(|_| {
        request
            .workflow
            .source_context
            .as_ref()
            .ok_or_else(|| bad("Source history is unavailable."))
            .and_then(|context| resolve(context, binding))
    })
}
/// Imported closed recipes cannot substitute for the configured lab's actual
/// retained history. Original sequence-only references can be staged separately.
#[cfg(not(target_arch = "wasm32"))]
fn validate_origins(workspace: &Workspace, workflow: &Workflow) -> Result<(), Error> {
    workflow.validate_structure().map_err(bad)?;
    let origins = workflow
        .components
        .iter()
        .flat_map(|component| {
            component
                .material_origin
                .iter()
                .chain(component.digest_capture.iter().filter_map(|capture| {
                    match &capture.recipe.origin {
                        crate::material::derivation::SourceOrigin::Saved(origin) => Some(origin),
                        _ => None,
                    }
                }))
                .map(move |origin| (component, origin))
        })
        .collect::<Vec<_>>();
    crate::material::capsule::material_origins_preflight(
        origins.iter().map(|(_, origin)| *origin),
    )?;
    for (component, origin) in origins {
        let input = workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == component.id)
            .ok_or_else(|| bad("Missing frozen material source."))?;
        let event = EventBinding {
            document_id: component.document.clone(),
            event_id: component.event.clone(),
            revision: input.revision.clone(),
        };
        origin.validate_for_workspace(workspace, &event)?;
    }
    crate::material::capsule::validate_operations_origins(workspace, &workflow.plan.steps)
}
/// Reuse immutable auxiliary references so creating the same construct reopens
/// its retained run instead of manufacturing another target event and run.
#[cfg(not(target_arch = "wasm32"))]
fn reference_event(
    workspace: &mut Workspace,
    base: &str,
    molecule: Molecule,
) -> Result<EventBinding, Error> {
    let revision = molecule.revision();
    let hidden = outputs::load_hidden(workspace)?;
    if let Some(event) = workspace.history.iter().find(|event| {
        let owned_id = event.document_id == base
            || event
                .document_id
                .strip_prefix(base)
                .and_then(|suffix| suffix.strip_prefix('-'))
                .is_some_and(|suffix| {
                    !suffix.is_empty() && suffix.bytes().all(|byte| byte.is_ascii_digit())
                });
        owned_id
            && hidden.contains(&event.document_id)
            && event.revision == revision
            && event.parents.is_empty()
            && matches!(
                event.transition,
                crate::documents::history::transition::Transition::IndependentReference
            )
    }) {
        return Ok(EventBinding {
            document_id: event.document_id.clone(),
            event_id: event.id.clone(),
            revision,
        });
    }
    let history = DocumentHistory::new(fresh_id(workspace, base), molecule)?;
    let binding = history.binding();
    history.contribute(workspace)?;
    Ok(binding)
}
#[cfg(not(target_arch = "wasm32"))]
fn fresh_id(workspace: &Workspace, base: &str) -> String {
    let mut id = base.to_owned();
    let mut suffix = 1usize;
    while workspace.documents.iter().any(|document| document.id == id) {
        id = format!("{base}-{suffix}");
        suffix += 1;
    }
    id
}
impl Commit {
    pub fn validate_for(&self, request: &Request) -> Result<(), Error> {
        if self.context_revision != request.revision()? {
            return Err(bad("The workflow changed while creating its product."));
        }
        self.resolved.validate_for(&request.workflow).map_err(bad)?;
        let target = self
            .resolved
            .assessment
            .protocol_target
            .as_ref()
            .ok_or_else(|| bad("Product response has no target."))?;
        if !self
            .resolved
            .assessment
            .ready(self.resolved.workflow.builder_enabled())
        {
            return Err(bad("Product response has no completed workflow."));
        }
        self.output
            .validate_binding(&self.output.receipt.context_revision)?;
        let run = crate::material::lineage::load_run_receipt(
            &self.output.workspace,
            &self.output.receipt.run.run_id,
        )?;
        let mut expected = self.resolved.workflow.plan.clone();
        expected.name = self.resolved.workflow.name.clone();
        expected.target_revision = target.revision();
        if run.plan.revision() != expected.revision()
            || resolve(&self.output.workspace, &run.target)?.revision() != target.revision()
            || self
                .output
                .workspace
                .head(&self.output.receipt.construct.document_id)?
                .name
                != request.options.name
            || self.output.receipt.primer_attachment.is_some() != request.options.save_primers
        {
            return Err(bad("The returned product implements a different workflow."));
        }
        #[cfg(not(target_arch = "wasm32"))]
        if self.resolved.workflow.builder_enabled()
            && self.resolved.workflow.target().map_err(bad)?.revision() != target.revision()
        {
            return Err(bad("The product target differs from the workflow builder."));
        }
        // Every input retains the requested original event, or is an explicitly
        // independent reference when that original history is unavailable.
        for binding in &run.inputs {
            let input = request
                .workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == binding.input_id)
                .ok_or_else(|| bad("Unexpected product source."))?;
            if resolve(&self.output.workspace, &binding.event)?.revision() != input.revision {
                return Err(bad(
                    "Product source revision differs from the requested source.",
                ));
            }
            let component = request
                .workflow
                .components
                .iter()
                .find(|component| component.id == input.id);
            let captured = component.map(|component| EventBinding {
                document_id: component.document.clone(),
                event_id: component.event.clone(),
                revision: input.revision.clone(),
            });
            if let Some(original) =
                captured.filter(|binding| resolve_request_source(request, binding).is_ok())
            {
                if binding.event != original {
                    return Err(bad("Product source lost its original event identity."));
                }
            } else {
                let event = self
                    .output
                    .workspace
                    .history
                    .iter()
                    .find(|event| event.id == binding.event.event_id)
                    .ok_or_else(|| bad("Missing independent source history."))?;
                if !event.parents.is_empty()
                    || !matches!(
                        event.transition,
                        crate::documents::history::transition::Transition::IndependentReference
                    )
                {
                    return Err(bad(
                        "An imported reference claims a source lineage it does not have.",
                    ));
                }
                if component.is_some_and(|component| component.material_origin.is_some()) {
                    return Err(bad(
                        "Retained source material requires its original history.",
                    ));
                }
            }
        }
        let retained = self
            .output
            .workspace
            .history
            .iter()
            .map(|event| (event.id.as_str(), event))
            .collect::<std::collections::BTreeMap<_, _>>();
        // Output capture may only extend the supplied source histories, retaining
        // complete event records rather than merely their identity labels.
        for event in request.workspace.history.iter().chain(
            request
                .workflow
                .source_context
                .iter()
                .flat_map(|context| &context.history),
        ) {
            let actual = retained
                .get(event.id.as_str())
                .ok_or_else(|| bad("Product capture lost a source event."))?;
            if crate::encoding::bounded_json::hash(*actual)?
                != crate::encoding::bounded_json::hash(event)?
            {
                return Err(bad("Product capture changed a source event."));
            }
        }
        for (hash, attachment) in request.workspace.attachments.iter().chain(
            request
                .workflow
                .source_context
                .iter()
                .flat_map(|context| &context.attachments),
        ) {
            if attachment.kind == outputs::VISIBILITY_KIND {
                continue;
            }
            let actual = self
                .output
                .workspace
                .attachments
                .get(hash)
                .ok_or_else(|| bad("Product capture lost a source attachment."))?;
            if actual.kind != attachment.kind
                || actual.media_type != attachment.media_type
                || actual.name != attachment.name
                || actual.bytes != attachment.bytes
            {
                return Err(bad("Product capture changed a source attachment."));
            }
        }
        if !request.options.allow_incomplete
            && run.assessment.status
                != crate::verification::evidence::Status::ConsistentUnderAssumptions
        {
            return Err(bad(
                "The product response contains an incomplete reconstruction.",
            ));
        }
        let last = run
            .products
            .last()
            .ok_or_else(|| bad("Missing final product."))?;
        for product in &run.products {
            let should_show =
                request.options.show_prepared || product.document_id == last.document_id;
            if self
                .output
                .receipt
                .visible_products
                .contains(&product.document_id)
                != should_show
            {
                return Err(bad(
                    "Product visibility differs from the requested output options.",
                ));
            }
        }
        Ok(())
    }
}
