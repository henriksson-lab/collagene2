//! Exact ownership of one asynchronous workflow calculation across restores.
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};

#[derive(Clone)]
pub(super) struct CalculationPin {
    pub(super) epoch: Option<u64>,
    pub(super) ticket: u64,
    pub(super) run: Arc<AtomicBool>,
}
impl CalculationPin {
    /// A reused workflow ID or ticket cannot transfer completion/cleanup authority
    /// to another editor epoch or another calculation's cancellation token.
    pub(super) fn current(
        &self,
        epoch: Option<u64>,
        ticket: u64,
        active_run: Option<&Arc<AtomicBool>>,
    ) -> bool {
        self.epoch == epoch
            && self.run.load(Ordering::Relaxed)
            && ticket == self.ticket
            && active_run.is_some_and(|run| Arc::ptr_eq(run, &self.run))
    }
}

/// Authored builder changes invalidate their implementation until native
/// resolution. Manual workflows (including committed method stages) own their
/// steps directly and retain them through ordinary document edits.
pub(super) fn invalidate_builder_derivation(
    workflow: &mut collagene_core::planning::workflow::Workflow,
) {
    if workflow.builder_enabled() {
        workflow.plan.steps.clear();
        workflow.topo_preparations.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matching_ticket_after_restore_cannot_authorize_old_completion_or_cleanup() {
        let run = Arc::new(AtomicBool::new(true));
        let pin = CalculationPin {
            epoch: Some(3),
            ticket: 1,
            run: run.clone(),
        };
        assert!(pin.current(Some(3), 1, Some(&run)));
        assert!(!pin.current(Some(4), 1, Some(&run)));
        assert!(!pin.current(None, 1, Some(&run)));
        assert!(!pin.current(Some(3), 2, Some(&run)));
        assert!(!pin.current(Some(3), 1, None));
        let replacement = Arc::new(AtomicBool::new(true));
        assert!(!pin.current(Some(3), 1, Some(&replacement)));
        run.store(false, Ordering::Relaxed);
        assert!(!pin.current(Some(3), 1, Some(&run)));
    }
    #[test]
    fn edits_clear_derived_builder_steps_and_preserve_manual_sources_and_stages() {
        use collagene_core::planning::{
            plan::{Operation, Source},
            workflow::Workflow,
        };
        let mut workflow = Workflow::new("Construct".into());
        let source =
            collagene_model::Molecule::dna("Source", "ACGT", collagene_model::Topology::Linear)
                .unwrap();
        workflow
            .capture(&source, "document".into(), "event".into(), None, false)
            .unwrap();
        let operation = Operation::Digest {
            template: Source::Input("component-1".into()),
            enzymes: vec!["EcoRI".into()],
            fragment_index: 0,
        };
        workflow.plan.steps.push(operation.clone());
        let inputs = postcard::to_allocvec(&workflow.plan.inputs).unwrap();
        invalidate_builder_derivation(&mut workflow);
        assert!(workflow.plan.steps.is_empty());
        assert_eq!(
            postcard::to_allocvec(&workflow.plan.inputs).unwrap(),
            inputs
        );
        workflow.builder.as_mut().unwrap().enabled = false;
        workflow.plan.steps.push(operation.clone());
        invalidate_builder_derivation(&mut workflow);
        assert_eq!(
            postcard::to_allocvec(&workflow.plan.steps).unwrap(),
            postcard::to_allocvec(&vec![operation.clone()]).unwrap()
        );
        workflow.builder = None;
        invalidate_builder_derivation(&mut workflow);
        assert_eq!(
            postcard::to_allocvec(&workflow.plan.steps).unwrap(),
            postcard::to_allocvec(&vec![operation]).unwrap()
        );
    }
    #[test]
    fn invalidation_discards_operation_topo_preparations_but_keeps_builder_declaration() {
        use collagene_core::{
            cloning::topo::{physical, preparation},
            planning::workflow::{BuilderMethod, Workflow, topo},
            sequence::analysis::Primer,
        };
        let preparation = preparation::PreparationRequest {
            mode: preparation::PreparationMode::Ta,
            source: preparation::PreparationSource::Original {
                vector: preparation::PreparedVectorDeclaration {
                    declaration_id: "Authored vector preparation".into(),
                    assumption: "Declared activated vector".into(),
                    strands: vec![],
                    pairing: vec![],
                },
                insert: preparation::ExactPcrDeclaration {
                    material_id: "Insert".into(),
                    template_role: "Template".into(),
                    forward: Primer::new("F", "ACGT", "").unwrap(),
                    reverse: Primer::new("R", "ACGT", "").unwrap(),
                    tail: None,
                },
            },
            engine_limits: physical::Limits::default(),
            projection_options: physical::projection::Options::default(),
        };
        let mut workflow = Workflow::new("TOPO draft".into());
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Topo(topo::Settings {
            preparation: Some(preparation.clone()),
            ..Default::default()
        }));
        let authored = postcard::to_allocvec(&workflow.builder).unwrap();
        workflow
            .topo_preparations
            .push(topo::PreparationDeclaration {
                request_revision: "superseded generated operation".into(),
                preparation,
            });
        invalidate_builder_derivation(&mut workflow);
        assert!(workflow.topo_preparations.is_empty());
        assert_eq!(postcard::to_allocvec(&workflow.builder).unwrap(), authored);
    }
}
