use super::*;
use crate::assembly::draft::assembly_standard_model::StandardDraft;
use collagene_assembly_standards::assessment::Outcome;
use collagene_core::{
    chemistry::Terminus,
    cloning::{
        assembly::{
            recipe::CleavagePolicy,
            standards::{
                self,
                declaration::{DeclaredReviewState, ProfileRef},
            },
        },
        ligation::recipe,
    },
    documents::workspace::Workspace,
};

fn fixture() -> (Workspace, Draft, Molecule) {
    let frame = Workspace::from_document_receipts(
        "source format fixture",
        vec![
            Molecule::dna("Promoter reference", "ACACAC", Topology::Linear).unwrap(),
            Molecule::dna("UTR reference", "CACACA", Topology::Linear).unwrap(),
        ],
        0,
    )
    .unwrap();
    let mut draft = Draft::default();
    draft.circular = false;
    draft.methods.mode = Mode::Ligation;
    for index in 0..2 {
        let document = &frame.documents[index];
        let molecule = frame.revisions[&document.head].clone();
        draft.slots[index].captured = Some(Arc::new(CapturedSource {
            source: SourceInfo {
                binding: collagene_core::material::lineage::EventBinding {
                    document_id: document.id.clone(),
                    event_id: document.head_event.clone().unwrap(),
                    revision: document.head.clone(),
                },
                name: molecule.name.clone(),
                length: 6,
                alphabet: Alphabet::Dna,
                topology: Topology::Linear,
            },
            molecule,
        }));
        draft.slots[index].selector = assembly_intent::Selector::ReferenceRange {
            start: 0,
            end: 6,
            reverse: false,
        };
        draft.methods.rows[index].preparation = OverlapPreparation::DeclaredDuplex;
        draft.methods.rows[index].left_terminus = Terminus::CLEAVED;
        draft.methods.rows[index].right_terminus = Terminus::CLEAVED;
    }
    draft.sync_rows();
    draft.methods.source_roles = Some(draft.methods.role_ids(draft.slots.len()).unwrap());
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|p| p.profile_id == collagene_assembly_standards::profile::RFC1000_L0_ID)
        .unwrap();
    let mut standard = StandardDraft::capture(
        &draft,
        ProfileRef {
            profile_id: profile.profile_id,
            profile_identity: profile.profile_identity,
        },
        "declared-parts".into(),
    )
    .unwrap();
    for (row, slot) in standard.reviews[0]
        .rows
        .iter_mut()
        .zip(["promoter", "five-prime-utr"])
    {
        row.slot = slot.into();
        row.body_start = "0".into();
        row.body_end = "6".into();
    }
    draft.methods.standard = Some(standard);
    draft.validate().unwrap();
    let target = Molecule::dna(
        "Independent literal target",
        "ACACACCACACA",
        Topology::Linear,
    )
    .unwrap();
    (frame, draft, target)
}
fn preview(draft: &Draft, target: &Molecule) -> recipe::Preview {
    let mut inputs = draft
        .slots
        .iter()
        .map(|slot| slot.captured.as_ref().unwrap().molecule.clone())
        .collect::<Vec<_>>();
    for (index, row) in draft.methods.rows.iter().enumerate() {
        if row.preparation == OverlapPreparation::AnnealedOligos {
            inputs.push(
                draft.slots[index]
                    .anneal_bottom
                    .as_ref()
                    .unwrap()
                    .molecule
                    .clone(),
            );
        }
    }
    let (inputs, request) = crate::cloning::preparation::cloning_preparations::ligation_request(
        &draft.methods,
        inputs,
        target,
    )
    .unwrap();
    recipe::preview(&inputs, target, &request, CleavagePolicy::AssumedComplete).unwrap()
}
#[test]
fn exact_standard_is_in_plan_before_hash_and_advisory_failure_preserves_actual_physical_products() {
    let (_, draft, target) = fixture();
    let good = preview(&draft, &target);
    let declaration = draft.methods.standard_declaration().unwrap();
    assert_eq!(good.compiled.plan.standard, declaration);
    assert_eq!(
        good.verification.plan_revision,
        good.compiled.plan.revision()
    );
    let DeclaredReviewState::Assessed(report) =
        &good.verification.standard_review.as_ref().unwrap().reviews[0].state
    else {
        panic!("fresh native advice required");
    };
    assert_eq!(report.assessment.outcome, Outcome::Conforms);
    let mut bad = draft.clone();
    bad.methods.standard.as_mut().unwrap().reviews[0].rows[0].slot = "terminator".into();
    let failed = preview(&bad, &target);
    let DeclaredReviewState::Assessed(report) = &failed
        .verification
        .standard_review
        .as_ref()
        .unwrap()
        .reviews[0]
        .state
    else {
        panic!("native violation evidence required");
    };
    assert_eq!(report.assessment.outcome, Outcome::Violations);
    assert_eq!(failed.verification.status, good.verification.status);
    let a = good.verification.final_product().unwrap();
    let b = failed.verification.final_product().unwrap();
    assert_eq!(
        (&a.sequence, a.topology, &a.features),
        (&b.sequence, b.topology, &b.features)
    );
    assert_eq!(a.sequence, target.sequence);
    assert_eq!(
        serde_json::to_value(&good.product_physical).unwrap(),
        serde_json::to_value(&failed.product_physical).unwrap()
    );
    assert_ne!(
        good.compiled.plan.revision(),
        failed.compiled.plan.revision()
    );
}
#[test]
fn role_reorder_changes_declared_grammar_order_without_guessing_new_body_geometry() {
    let (_, mut draft, _) = fixture();
    let source_bindings = draft.methods.standard.clone().unwrap();
    draft.slots.swap(0, 1);
    draft.methods.swap_rows(0, 1);
    draft.sync_rows();
    source_bindings.validate_sources(&draft).unwrap();
    let declaration = draft.methods.standard_declaration().unwrap().unwrap();
    assert_eq!(declaration.reviews[0].items[0].slot, "five-prime-utr");
    assert_eq!(declaration.reviews[0].items[1].slot, "promoter");
    assert!(
        declaration.reviews[0]
            .items
            .iter()
            .all(|part| part.body_start == 0 && part.body_end == 6)
    );
}
#[test]
fn stale_exact_event_selector_and_preparation_require_explicit_rebinding_but_remain_editable() {
    let (_, draft, _) = fixture();
    let bound = draft.methods.standard.clone().unwrap();
    let mut changed = draft.clone();
    let mut history = collagene_core::documents::history::DocumentHistory::new(
        "document-1",
        changed.slots[0].captured.as_ref().unwrap().molecule.clone(),
    )
    .unwrap();
    use collagene_core::documents::reference_edit::Operation;
    history
        .commit(
            vec![Operation::Rename {
                name: "temporary".into(),
            }],
            "rename",
        )
        .unwrap();
    history
        .commit(
            vec![Operation::Rename {
                name: "Promoter reference".into(),
            }],
            "rename back",
        )
        .unwrap();
    let mut capture = changed.slots[0].captured.as_ref().unwrap().as_ref().clone();
    assert_eq!(capture.source.binding.revision, history.molecule.revision());
    assert_ne!(capture.source.binding.event_id, history.binding().event_id);
    capture.source.binding = history.binding();
    changed.slots[0].captured = Some(Arc::new(capture));
    assert!(bound.validate_sources(&changed).is_err());
    assert!(
        changed.validate().is_ok(),
        "stale editable declarations are retained, not silently cleared"
    );
    let mut changed = draft.clone();
    changed.slots[0].selector = assembly_intent::Selector::ReferenceRange {
        start: 1,
        end: 6,
        reverse: false,
    };
    assert!(bound.validate_sources(&changed).is_err());
    let mut changed = draft.clone();
    changed.methods.rows[0].preparation = OverlapPreparation::WholeLinear;
    assert!(bound.validate_sources(&changed).is_err());
    let fresh = StandardDraft::capture(
        &draft,
        bound.reviews[0].profile.clone(),
        "declared-parts".into(),
    )
    .unwrap();
    assert!(
        fresh.reviews[0]
            .rows
            .iter()
            .all(|r| r.slot.is_empty() && r.body_start.is_empty() && r.body_end.is_empty())
    );
    assert!(
        fresh.declaration(&draft.methods).is_err(),
        "body bounds are explicit, never guessed from a profile or feature"
    );
}
#[test]
fn current_named_design_roundtrip_retains_exact_events_and_profile_but_no_review_authority() {
    let (frame, draft, _) = fixture();
    let bytes = encode(&draft).unwrap();
    let restored = decode(&bytes).unwrap();
    assert_eq!(restored.methods.standard, draft.methods.standard);
    let (saved, entry) = crate::assembly::library::assembly_saved_designs_model::save(
        &frame,
        "Standard source assembly",
        &draft,
    )
    .unwrap();
    let reopened =
        crate::assembly::library::assembly_saved_designs_model::load(&saved, &entry.id).unwrap();
    assert_eq!(reopened.methods.standard, draft.methods.standard);
    let raw = serde_json::to_value(&reopened).unwrap();
    assert!(raw["methods"]["standard"].is_object());
    assert!(raw.get("standard_review").is_none());
}
#[test]
fn html_and_pdf_bind_fresh_advisory_scope_and_same_canonical_plan() {
    let (_, draft, target) = fixture();
    let result = preview(&draft, &target);
    let plan = &result.compiled.plan;
    let html = collagene_core::verification::output::export_protocol_html(plan, &target);
    let review = result.verification.standard_review.as_ref().unwrap();
    assert!(html.contains(&review.declaration_revision));
    assert!(html.contains(&review.review_revision));
    assert!(
        html.contains(
            &draft.methods.standard.as_ref().unwrap().reviews[0]
                .profile
                .profile_identity
        )
    );
    assert!(html.contains("advisory"));
    assert!(html.contains(&draft.methods.standard.as_ref().unwrap().reviews[0].phase_id));
    assert!(!html.contains("full standard verified"));
    let pdf = collagene_core::output::pdf::export_protocol_pdf(plan, &target).unwrap();
    assert!(pdf.bytes.starts_with(b"%PDF-"));
    assert_eq!(pdf.plan_revision, plan.revision());
    assert_eq!(pdf.target_revision, target.revision());
    assert_eq!(pdf.status, result.verification.status);
}

#[test]
fn standard_binding_rejects_changed_full_pcr_settings_before_native_recipe_compilation() {
    let (_, mut draft, _) = fixture();
    draft.methods.rows[0].preparation = OverlapPreparation::ExactPcr;
    draft.methods.rows[0].forward = "ACAC".into();
    draft.methods.rows[0].reverse_primer = "GTGT".into();
    let profile = draft.methods.standard.as_ref().unwrap().reviews[0]
        .profile
        .clone();
    let bound = StandardDraft::capture(&draft, profile, "declared-parts".into()).unwrap();
    bound.validate_sources(&draft).unwrap();
    let mut changed = draft.clone();
    changed.methods.rows[0].forward_tail = "GGGG".into();
    assert!(bound.validate_sources(&changed).is_err());
    let mut changed = draft;
    changed.methods.rows[0].template_strand = collagene_core::chemistry::Strand::Bottom;
    assert!(bound.validate_sources(&changed).is_err());
}

#[test]
fn prepared_bottom_uses_explicit_full_axis_and_native_compiler_binding_without_length_guess() {
    use collagene_core::cloning::assembly::standards::declaration::{
        CoordinateBinding, PartAxis, PartInterval,
    };
    let (_, mut draft, target) = fixture();
    let original = preview(&draft, &target);
    let row = &mut draft.methods.standard.as_mut().unwrap().reviews[0].rows[0];
    row.axis = PartAxis::PreparedBottom;
    row.part_reverse = false;
    row.whole_axis = true;
    let intent = draft.methods.standard_declaration().unwrap().unwrap();
    assert_eq!(intent.reviews[0].views[0].axis, PartAxis::PreparedBottom);
    assert_eq!(intent.reviews[0].items[0].interval, PartInterval::Full);
    assert!(intent.reviews[0].views[0].prepared_source.is_none());
    let prepared = preview(&draft, &target);
    let compiled = prepared.compiled.plan.standard.as_ref().unwrap();
    compiled
        .validate_compiled_intent(&intent, &prepared.compiled.plan)
        .unwrap();
    assert!(compiled.reviews[0].views[0].prepared_source.is_some());
    let advice = prepared.verification.standard_review.as_ref().unwrap();
    assert!(matches!(
        advice.reviews[0].coordinates[0],
        CoordinateBinding::PreparedStrand {
            strand: collagene_core::chemistry::Strand::Bottom,
            ..
        }
    ));
    let DeclaredReviewState::Assessed(checked) = &advice.reviews[0].state else {
        panic!("literal prepared bottom format must be assessed");
    };
    // Independent literal reverse complement of the declared top ACACAC.
    assert_eq!(
        checked.assessment.input.axes[0].sequence_blake3,
        blake3::hash(b"GTGTGT").to_hex().as_str()
    );
    let intervals = advice.map_interval(0, 0, 1, 4).unwrap();
    assert_eq!(intervals.len(), 1);
    assert_eq!(intervals[0].axis, PartAxis::PreparedBottom);
    assert_eq!(
        (intervals[0].start, intervals[0].end, intervals[0].reverse),
        (1, 4, false)
    );
    assert_eq!(prepared.verification.status, original.verification.status);
    assert_eq!(
        prepared.verification.final_product().unwrap().sequence,
        target.sequence
    );
    assert_eq!(
        serde_json::to_value(&prepared.product_physical).unwrap(),
        serde_json::to_value(&original.product_physical).unwrap()
    );
}

#[test]
fn phytobrick_discovery_retains_every_explicit_span_and_distinguishes_alternative_fusions() {
    let installed = standards::catalogue().unwrap();
    let profile = installed
        .iter()
        .find(|profile| {
            profile.profile_id == collagene_assembly_standards::profile::PHYTOBRICK_2015_ID
        })
        .unwrap();
    let slots = &profile
        .definition
        .phases
        .iter()
        .find(|p| p.id == "declared-parts")
        .unwrap()
        .grammar
        .slots;
    assert_eq!(slots.len(), 65);
    let identities = slots
        .iter()
        .map(|slot| slot.id.as_str())
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(identities.len(), 65);
    let agcc = slots
        .iter()
        .find(|slot| slot.id == "span-aatg-agcc")
        .unwrap();
    let aggt = slots
        .iter()
        .find(|slot| slot.id == "span-aatg-aggt")
        .unwrap();
    // These biological class names are equal; the displayed junction labels
    // must distinguish the alternative boundary, rather than hiding one choice.
    assert_eq!(agcc.name, "B3 CDS1");
    assert_eq!(aggt.name, "B3 CDS1");
    assert_eq!(
        (
            &*agcc.interface.as_ref().unwrap().left_overhang,
            &*agcc.interface.as_ref().unwrap().right_overhang
        ),
        ("AATG", "AGCC")
    );
    assert_eq!(
        (
            &*aggt.interface.as_ref().unwrap().left_overhang,
            &*aggt.interface.as_ref().unwrap().right_overhang
        ),
        ("AATG", "AGGT")
    );
    assert!(identities.contains("span-ggag-cgct"));
    assert_eq!(
        profile
            .definition
            .phases
            .iter()
            .find(|p| p.id == "declared-parts")
            .unwrap()
            .grammar
            .maximum_parts,
        Some(10)
    );
}

#[test]
fn phytobrick_prepared_axes_and_branch_choice_survive_design_roundtrip_with_fresh_advice() {
    use collagene_core::cloning::assembly::standards::declaration::{PartAxis, PartInterval};
    let (frame, mut draft, target) = fixture();
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|profile| {
            profile.profile_id == collagene_assembly_standards::profile::PHYTOBRICK_2015_ID
        })
        .unwrap();
    let mut declaration = StandardDraft::capture(
        &draft,
        ProfileRef {
            profile_id: profile.profile_id,
            profile_identity: profile.profile_identity,
        },
        "declared-parts".into(),
    )
    .unwrap();
    for (row, (slot, axis)) in declaration.reviews[0].rows.iter_mut().zip([
        ("span-ggag-agcc", PartAxis::PreparedBottom),
        ("span-agcc-cgct", PartAxis::PreparedTop),
    ]) {
        row.slot = slot.into();
        row.axis = axis;
        row.whole_axis = true;
        row.part_reverse = false;
        row.body_start = "0".into();
        row.body_end = "6".into();
    }
    draft.methods.standard = Some(declaration);
    let intent = draft.methods.standard_declaration().unwrap().unwrap();
    assert_eq!(intent.reviews[0].views[0].axis, PartAxis::PreparedBottom);
    assert_eq!(intent.reviews[0].views[1].axis, PartAxis::PreparedTop);
    assert!(
        intent.reviews[0]
            .items
            .iter()
            .all(|part| part.interval == PartInterval::Full)
            && intent.reviews[0]
                .views
                .iter()
                .all(|view| view.prepared_source.is_none())
    );
    let restored = decode(&encode(&draft).unwrap()).unwrap();
    assert_eq!(restored.methods.standard, draft.methods.standard);
    let (saved, entry) = crate::assembly::library::assembly_saved_designs_model::save(
        &frame,
        "PhytoBrick explicit prepared axes",
        &restored,
    )
    .unwrap();
    let reopened =
        crate::assembly::library::assembly_saved_designs_model::load(&saved, &entry.id).unwrap();
    assert_eq!(reopened.methods.standard, draft.methods.standard);
    assert_eq!(
        reopened.methods.standard_declaration().unwrap(),
        Some(intent.clone())
    );
    let fresh = preview(&reopened, &target);
    let compiled = fresh.compiled.plan.standard.as_ref().unwrap();
    compiled
        .validate_compiled_intent(&intent, &fresh.compiled.plan)
        .unwrap();
    assert!(
        compiled.reviews[0]
            .views
            .iter()
            .all(|part| part.prepared_source.is_some())
    );
    let review = fresh.verification.standard_review.as_ref().unwrap();
    let DeclaredReviewState::Assessed(assessed) = &review.reviews[0].state else {
        panic!("fresh explicitly bound prepared axes must provide scoped advice");
    };
    assert_eq!(assessed.assessment.outcome, Outcome::Conforms);
    assert_eq!(assessed.assessment.input.items[0].slot, "span-ggag-agcc");
    assert_eq!(assessed.assessment.input.items[1].slot, "span-agcc-cgct");
    assert_eq!(
        assessed.assessment.input.axes[0].sequence_blake3,
        blake3::hash(b"GTGTGT").to_hex().as_str()
    );
    assert_eq!(
        fresh.verification.final_product().unwrap().sequence,
        target.sequence
    );
}

#[test]
fn contextual_draft_retains_shared_axis_membership_and_distinct_phase_ids_without_guessing_steps() {
    use crate::assembly::draft::assembly_standard_model::ContextRow;
    use collagene_core::cloning::assembly::standards::declaration::PartInterval;
    let (_, mut draft, _) = fixture();
    let standard = draft.methods.standard.as_mut().unwrap();
    let source = standard
        .source(&standard.reviews[0].rows[0].source_id)
        .unwrap()
        .clone();
    let review = &mut standard.reviews[0];
    review.rows[1].included = false; // Keep its exact source/preparation stale pin.
    review.rows[0].whole_axis = false;
    review.rows[0].interval_start = "0".into();
    review.rows[0].interval_length = "3".into();
    review.rows[0].body_end = "3".into();
    let mut second = review.rows[0].clone();
    second.id = "second-on-same-axis".into();
    second.slot = "five-prime-utr".into();
    second.interval_start = "3".into();
    review.rows.push(second);
    review.contexts.push(ContextRow {
        class_id: "declared-context".into(),
        view_id: review.rows[0].view_id(&source),
        whole_axis: true,
        start: String::new(),
        length: String::new(),
        reverse: false,
        members: vec![review.rows[0].id.clone(), "second-on-same-axis".into()],
    });
    let mut other = review.clone();
    other.id = "review-2".into();
    other.phase_id = "explicit-other-phase".into();
    standard.reviews.push(other);
    let restored = decode(&encode(&draft).unwrap()).unwrap();
    assert_eq!(restored.methods.standard, draft.methods.standard);
    let declaration = restored.methods.standard_declaration().unwrap().unwrap();
    assert_eq!(declaration.reviews.len(), 2);
    assert_eq!(declaration.reviews[0].views.len(), 1);
    assert_eq!(declaration.reviews[0].items.len(), 2);
    assert_eq!(
        declaration.reviews[0].contexts[0].interval,
        PartInterval::Full
    );
    assert_eq!(
        declaration.reviews[0].items[0].view_id,
        declaration.reviews[0].items[1].view_id
    );
    assert_eq!(declaration.reviews[1].phase_id, "explicit-other-phase");
    assert!(
        declaration
            .reviews
            .iter()
            .flat_map(|r| &r.views)
            .all(|v| v.prepared_source.is_none())
    );
    let mut changed = restored;
    changed.methods.rows[1].forward_tail = "changed inactive preparation text".into();
    assert!(
        changed
            .methods
            .standard
            .as_ref()
            .unwrap()
            .validate_sources(&changed)
            .is_err()
    );
}

#[test]
fn final_product_format_view_binds_complete_captured_root_roster_in_actual_compiler() {
    use collagene_core::cloning::assembly::standards::declaration::PartAxis;
    let (_, mut draft, target) = fixture();
    let original = preview(&draft, &target);
    let review = &mut draft.methods.standard.as_mut().unwrap().reviews[0];
    let mut product = review.rows[0].clone();
    for row in &mut review.rows {
        row.included = false;
    }
    product.id = "final-product-body".into();
    product.assembled_product = true;
    product.included = true;
    product.axis = PartAxis::PreparedTop;
    product.part_reverse = false;
    product.whole_axis = true;
    product.body_start = "0".into();
    product.body_end = "12".into();
    review.rows.push(product);
    let intent = draft.methods.standard_declaration().unwrap().unwrap();
    let view = &intent.reviews[0].views[0];
    assert_eq!(
        view.role,
        collagene_core::cloning::assembly::standards::declaration::ViewRole::FinalProduct
    );
    assert_eq!(view.roots.len(), 2);
    assert!(view.prepared_source.is_none());
    let prepared = preview(&draft, &target);
    let compiled = prepared.compiled.plan.standard.as_ref().unwrap();
    compiled
        .validate_compiled_intent(&intent, &prepared.compiled.plan)
        .unwrap();
    assert_eq!(
        compiled.reviews[0].views[0].prepared_source,
        Some(collagene_core::planning::plan::Source::Step(
            prepared.compiled.plan.steps.len() - 1
        ))
    );
    assert_eq!(prepared.verification.status, original.verification.status);
    assert_eq!(
        prepared.verification.final_product().unwrap().sequence,
        original.verification.final_product().unwrap().sequence
    );
}

#[test]
fn paired_oligo_and_final_product_views_keep_both_actual_operands_and_equal_dna_event_guards() {
    use collagene_core::cloning::assembly::standards::declaration::PartAxis;
    let (_, mut draft, target) = fixture();
    let profile = draft.methods.standard.as_ref().unwrap().reviews[0]
        .profile
        .clone();
    draft.methods.standard = None;
    let bottom = Molecule::dna("Independent bottom oligo", "TGTGTG", Topology::Linear).unwrap();
    let frame = Workspace::from_document_receipts(
        "Actual paired operands",
        vec![
            draft.slots[0].captured.as_ref().unwrap().molecule.clone(),
            draft.slots[1].captured.as_ref().unwrap().molecule.clone(),
            bottom,
        ],
        0,
    )
    .unwrap();
    let capture = |index: usize| {
        let document = &frame.documents[index];
        let molecule = frame.revisions[&document.head].clone();
        Arc::new(CapturedSource {
            source: SourceInfo {
                binding: collagene_core::material::lineage::EventBinding {
                    document_id: document.id.clone(),
                    event_id: document.head_event.clone().unwrap(),
                    revision: document.head.clone(),
                },
                name: molecule.name.clone(),
                length: molecule.sequence.len(),
                alphabet: Alphabet::Dna,
                topology: molecule.topology,
            },
            molecule,
        })
    };
    draft.slots[0].captured = Some(capture(0));
    draft.slots[1].captured = Some(capture(1));
    draft.slots[1].anneal_bottom = Some(capture(2));
    draft.methods.rows[1].preparation = OverlapPreparation::AnnealedOligos;
    draft.methods.rows[1].anneal_options.min_paired_bases = 6;
    draft.methods.rows[1].anneal_options.top_chemistry = Terminus::CLEAVED;
    draft.methods.rows[1].anneal_options.bottom_chemistry = Terminus::CLEAVED;
    draft.sync_rows();
    draft.methods.rows[1].anneal_candidate = Some(0);
    let baseline = preview(&draft, &target);
    assert_eq!(
        baseline.verification.final_product().unwrap().sequence,
        target.sequence
    );
    let mut standard = StandardDraft::capture(&draft, profile, "declared-parts".into()).unwrap();
    standard.reviews[0].id = "paired-preparation".into();
    for (row, slot) in standard.reviews[0]
        .rows
        .iter_mut()
        .zip(["promoter", "five-prime-utr"])
    {
        row.slot = slot.into();
        row.body_start = "0".into();
        row.body_end = "6".into();
    }
    standard.reviews[0].rows[1].axis = PartAxis::PreparedTop;
    let bottom_id = draft.methods.bottom_input_id(1).unwrap();
    let bottom_event = draft.slots[1]
        .anneal_bottom
        .as_ref()
        .unwrap()
        .source
        .binding
        .clone();
    assert_eq!(
        standard
            .source(&standard.reviews[0].rows[1].source_id)
            .unwrap()
            .extra_sources[0]
            .input_id,
        bottom_id
    );
    assert_eq!(
        standard
            .source(&standard.reviews[0].rows[1].source_id)
            .unwrap()
            .extra_sources[0]
            .event,
        bottom_event
    );
    let mut final_phase = standard.reviews[0].clone();
    final_phase.id = "whole-final-product".into();
    let mut product = final_phase.rows[0].clone();
    for row in &mut final_phase.rows {
        row.included = false;
    }
    product.id = "final-body".into();
    product.included = true;
    product.assembled_product = true;
    product.axis = PartAxis::PreparedTop;
    product.body_end = "12".into();
    final_phase.rows.push(product);
    standard.reviews.push(final_phase);
    standard.validate_sources(&draft).unwrap();
    draft.methods.standard = Some(standard.clone());
    let intent = draft.methods.standard_declaration().unwrap().unwrap();
    assert_eq!(intent.reviews[0].views[1].roots.len(), 2);
    assert!(intent.reviews[0].views[1].roots.iter().any(|root|root.input_id==bottom_id &&root.source_revision==bottom_event.revision));
    assert_eq!(
        intent.reviews[1].views[0].role,
        collagene_core::cloning::assembly::standards::declaration::ViewRole::FinalProduct
    );
    assert_eq!(intent.reviews[1].views[0].roots.len(), 3);
    let fresh = preview(&draft, &target);
    fresh
        .compiled
        .plan
        .standard
        .as_ref()
        .unwrap()
        .validate_compiled_intent(&intent, &fresh.compiled.plan)
        .unwrap();
    let review = fresh.verification.standard_review.as_ref().unwrap();
    assert_eq!(review.reviews.len(), 2);
    assert!(
        review
            .reviews
            .iter()
            .all(|r| matches!(&r.state, DeclaredReviewState::Assessed(_)))
    );
    assert_eq!(fresh.verification.status, baseline.verification.status);
    assert_eq!(
        fresh.verification.final_product().unwrap().sequence,
        baseline.verification.final_product().unwrap().sequence
    );
    assert_eq!(
        decode(&encode(&draft).unwrap()).unwrap().methods.standard,
        Some(standard.clone())
    );
    let mut history = collagene_core::documents::history::DocumentHistory::new(
        bottom_event.document_id.clone(),
        draft.slots[1]
            .anneal_bottom
            .as_ref()
            .unwrap()
            .molecule
            .clone(),
    )
    .unwrap();
    use collagene_core::documents::reference_edit::Operation;
    history
        .commit(
            vec![Operation::Rename {
                name: "temporary bottom label".into(),
            }],
            "rename",
        )
        .unwrap();
    history
        .commit(
            vec![Operation::Rename {
                name: "Independent bottom oligo".into(),
            }],
            "restore label",
        )
        .unwrap();
    assert_eq!(
        &history.molecule,
        &draft.slots[1].anneal_bottom.as_ref().unwrap().molecule
    );
    let changed = Arc::make_mut(draft.slots[1].anneal_bottom.as_mut().unwrap());
    changed.source.binding.event_id = history.head_event().to_string();
    assert_ne!(changed.source.binding.event_id, bottom_event.event_id);
    assert!(standard.validate_sources(&draft).is_err());
}

#[test]
fn repeated_phase_capture_shares_exact_guards_and_keeps_inactive_epoch_rosters() {
    use crate::assembly::draft::assembly_standard_model::StandardDraft;
    let (_, mut draft, _) = fixture();
    let mut standard = draft.methods.standard.take().unwrap();
    let profile = standard.reviews[0].profile.clone();
    for _ in 0..12 {
        let fresh =
            StandardDraft::capture(&draft, profile.clone(), "declared-parts".into()).unwrap();
        standard.install_review(fresh, None).unwrap();
    }
    assert_eq!(
        standard.sources.len(),
        2,
        "unchanged events/selectors/full preparations share one exact captured guard"
    );
    assert_eq!(standard.reviews.len(), 13);
    let old_roster = standard.reviews[0].source_ids.clone();
    let old_binding = standard.source(&old_roster[0]).unwrap().clone();
    draft.slots[0].selector = assembly_intent::Selector::ReferenceRange {
        start: 0,
        end: 5,
        reverse: false,
    };
    draft.sync_rows();
    let fresh = StandardDraft::capture(&draft, profile.clone(), "declared-parts".into()).unwrap();
    standard.install_review(fresh, None).unwrap();
    assert_eq!(
        standard.sources.len(),
        3,
        "equal event and role do not merge different selectors"
    );
    assert_eq!(standard.reviews[0].source_ids, old_roster);
    assert_eq!(standard.source(&old_roster[0]).unwrap(), &old_binding);
    assert!(
        standard.validate_sources(&draft).is_err(),
        "old inactive phase epochs are not silently retargeted"
    );
    // Remove every old review through the same owner. The changed epoch remains,
    // and source GC preserves exactly its complete capture roster.
    while standard.reviews.len() > 1 {
        standard.remove_review(0).unwrap();
    }
    assert_eq!(standard.sources.len(), 2);
    standard.validate_sources(&draft).unwrap();
    let mut missing = standard.clone();
    missing.sources.remove(0);
    assert!(missing.validate_storage().is_err());
    let mut foreign = standard.clone();
    foreign.reviews[0].source_ids[0] = "unbound-source".into();
    assert!(foreign.validate_storage().is_err());
    let before = standard.clone();
    let mut invalid =
        StandardDraft::capture(&draft, profile.clone(), "declared-parts".into()).unwrap();
    invalid.sources.clear();
    assert!(standard.install_review(invalid, None).is_err());
    assert_eq!(
        standard, before,
        "failed source-table installation is atomic"
    );
    draft.methods.rows[0].forward = "ACGT".into(); // Inactive here, still retained raw intent.
    let fresh = StandardDraft::capture(&draft, profile, "declared-parts".into()).unwrap();
    standard.install_review(fresh, None).unwrap();
    assert_eq!(
        standard.sources.len(),
        3,
        "full preparation intent, including inactive primer text, cannot be deduplicated away"
    );
    let bytes = serde_json::to_vec(&standard).unwrap();
    let reopened: StandardDraft = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(reopened, standard);
    reopened.validate_storage().unwrap();
}
