//! Minimal original-event/material closure for a portable cloning workflow.
//! Frozen reference DNA remains inside the workflow; no unrelated workspace is shared.
use super::{Error, Graph, Selection, material_derivation_closure, project_inventory};
use collagene_core::{
    documents::workspace::Workspace,
    material::{derivation::SourceOrigin, lineage::EventBinding, run::MaterialOrigin},
    planning::workflow::{BuilderMethod, Workflow},
};

fn retain_origin<'a>(
    graph: &mut Graph<'a>,
    index: &material_derivation_closure::Index<'a>,
    origin: &MaterialOrigin,
) -> Result<(), Error> {
    origin.validate_for_workspace(graph.source, origin.event())?;
    graph.binding(origin.event())?;
    match origin {
        MaterialOrigin::Run(capsule) => graph.run(&capsule.selection.run_id)?,
        MaterialOrigin::Derived(capsule) => index.follow_capsule(graph, capsule)?,
    }
    Ok(())
}
fn retain_topo_preparation(
    graph: &mut Graph<'_>,
    preparation: &collagene_core::cloning::topo::preparation::PreparationRequest,
) -> Result<(), Error> {
    use collagene_core::cloning::topo::{graph_history, preparation::PreparationSource};
    match &preparation.source {
        PreparationSource::SavedVector { origin, .. }
        | PreparationSource::ResumeGraph { origin, .. } => {
            graph_history::validate_capsule_for_workspace(graph.source, origin)?;
            graph.topo_graph(&origin.selection)?;
        }
        PreparationSource::Original { .. } => (),
    }
    Ok(())
}
/// Build only the immutable source histories actually referenced by this workflow.
/// Empty drafts and standalone frozen imports require no workspace archive.
/// Retained native material must have a complete exact source closure.
pub fn project_workflow_sources(
    source: &Workspace,
    workflow: &Workflow,
) -> Result<Option<Workspace>, Error> {
    workflow
        .validate_structure()
        .map_err(|_| Error::Unresolved("invalid cloning workflow"))?;
    let merged;
    let source = if let Some(context) = &workflow.source_context {
        merged = collagene_core::material::workflow_sources::merge(source, context)?;
        &merged
    } else {
        source
    };
    let mut graph = Graph::new(source)?;
    let index = material_derivation_closure::Index::new(source)?;
    let mut primary = None;
    for component in &workflow.components {
        let input = workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == component.id)
            .ok_or(Error::Unresolved("workflow captured source"))?;
        let binding = EventBinding {
            document_id: component.document.clone(),
            event_id: component.event.clone(),
            revision: input.revision.clone(),
        };
        let retained = source.history.iter().any(|event| {
            event.id == binding.event_id
                && event.document_id == binding.document_id
                && event.revision == binding.revision
        });
        if retained {
            graph.binding(&binding)?;
            primary.get_or_insert(binding.clone());
        }
        if let Some(origin) = &component.material_origin {
            retain_origin(&mut graph, &index, origin)?;
            primary.get_or_insert(origin.event().clone());
        }
        if let Some(capture) = &component.digest_capture {
            capture
                .validate_source(&input.molecule)
                .map_err(|_| Error::Unresolved("workflow digest source"))?;
            if let SourceOrigin::Saved(origin) = &capture.recipe.origin {
                retain_origin(&mut graph, &index, origin)?;
                primary.get_or_insert(origin.event().clone());
            }
        }
    }
    for operation in &workflow.plan.steps {
        graph.operation(operation, &index)?;
    }
    for declaration in &workflow.topo_preparations {
        // validate_structure already binds every declaration to a unique
        // current request. Documentary scope need not replay an editable prefix;
        // protocol output still requires fresh scientific reconstruction.
        retain_topo_preparation(&mut graph, &declaration.preparation)?;
    }
    if let Some(BuilderMethod::Topo(settings)) = workflow
        .builder
        .as_ref()
        .and_then(|builder| builder.method.as_ref())
    {
        if let Some(preparation) = &settings.preparation {
            let bound = workflow.builder_enabled()
                || (0..workflow.plan.steps.len())
                    .any(|step| settings.matches_operation(workflow, step).unwrap_or(false));
            if bound {
                // An unfinished enabled builder owns its explicitly selected
                // source graph even before an orientation/operation is chosen.
                retain_topo_preparation(&mut graph, preparation)?;
            }
        }
    }

    if primary.is_none() {
        // Manually authored workflows can contain native reconstruction without
        // builder components. Its explicit event roots are selected, never a
        // convenient unrelated current plasmid.
        primary = graph
            .kept_events
            .iter()
            .next()
            .and_then(|id| graph.events.get(id.as_str()))
            .map(|event| EventBinding {
                document_id: event.document_id.clone(),
                event_id: event.id.clone(),
                revision: event.revision.clone(),
            });
        if primary.is_none() && !graph.pending_graphs.is_empty() {
            graph.resolve()?;
            primary = graph
                .kept_events
                .iter()
                .next()
                .and_then(|id| graph.events.get(id.as_str()))
                .map(|event| EventBinding {
                    document_id: event.document_id.clone(),
                    event_id: event.id.clone(),
                    revision: event.revision.clone(),
                });
        }
    }
    let Some(primary) = primary else {
        return Ok(None);
    };
    let selection = Selection {
        document_id: primary.document_id,
        revision: primary.revision,
        head_event: Some(primary.event_id),
    };
    let inventory = graph.finish_inventory(&selection, true)?;
    let mut projected = project_inventory(source, &selection, inventory)?;
    projected.workspace.history.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(Some(projected.workspace))
}

/// Recompute publication scope from the supplied exact source graph. The
/// portable archive cannot smuggle unrelated documents, UI state or candidates.
pub fn validate_workflow_sources(source: &Workspace, workflow: &Workflow) -> Result<(), Error> {
    let expected = project_workflow_sources(source, workflow)?
        .ok_or(Error::Unresolved("unexpected workflow source archive"))?;
    let actual = collagene_core::material::lineage::workspace_receipt_fingerprint(source)?;
    let expected = collagene_core::material::lineage::workspace_receipt_fingerprint(&expected)?;
    if actual != expected {
        return Err(Error::Unresolved(
            "workflow source archive exceeds required closure",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::{Molecule, Topology};
    #[test]
    fn selected_workflow_sources_omit_unrelated_plasmids_and_workspace_sidecars() {
        let source = Molecule::dna("Source", "ACGTACGTACGT", Topology::Circular).unwrap();
        let private = Molecule::dna("Private", "AAAACCCCGGGG", Topology::Circular).unwrap();
        let workspace =
            Workspace::from_documents("Private lab", vec![source.clone(), private], 0).unwrap();
        let document = &workspace.documents[0];
        let mut workflow = Workflow::new("Assembly".into());
        workflow
            .capture(
                &source,
                document.id.clone(),
                document.head_event.clone().unwrap(),
                Some((10, 14)),
                true,
            )
            .unwrap();
        let projected = project_workflow_sources(&workspace, &workflow)
            .unwrap()
            .unwrap();
        assert_eq!(projected.documents.len(), 1);
        assert_eq!(projected.history.len(), 1);
        assert!(projected.candidates.is_empty());
        assert_eq!(projected.documents[0].id, document.id);
        validate_workflow_sources(&projected, &workflow).unwrap();
        assert!(validate_workflow_sources(&workspace, &workflow).is_err());
        // A portable source closure must stay available when another lab opens
        // the workflow beside an entirely unrelated current plasmid.
        workflow.source_context = Some(projected.clone());
        let mut other = Workspace {
            name: "Other lab".into(),
            active_document: "elsewhere".into(),
            documents: vec![],
            revisions: Default::default(),
            history: vec![],
            candidates: vec![],
            active_candidate: None,
            attachments: Default::default(),
        };
        collagene_core::documents::history::DocumentHistory::new(
            "elsewhere",
            Molecule::dna("Elsewhere", "GATTACAGATTACA", Topology::Linear).unwrap(),
        )
        .unwrap()
        .contribute(&mut other)
        .unwrap();
        let reopened = project_workflow_sources(&other, &workflow)
            .unwrap()
            .unwrap();
        assert_eq!(
            collagene_core::material::lineage::workspace_receipt_fingerprint(&projected).unwrap(),
            collagene_core::material::lineage::workspace_receipt_fingerprint(&reopened).unwrap()
        );
    }
}
