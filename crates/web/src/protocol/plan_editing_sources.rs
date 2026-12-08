//! Exact-event source choices for manual plan editing. Equal content supplies
//! display metadata only; it never combines or chooses distinct event identities.
use crate::sources::identity::SourceInfo;
#[cfg(test)]
use collagene_core::documents::reference_edit::Operation as ReferenceEdit;
use collagene_core::{documents::history::DocumentHistory, material::lineage::EventBinding};
use collagene_model::{Alphabet, Molecule, Topology};
use std::collections::{BTreeMap, BTreeSet};
pub const MAX_DOCUMENTS: usize = 1000;
pub const MAX_EVENTS: usize = 50_000;
pub const MAX_HISTORICAL: usize = 4096;
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Catalog {
    pub choices: Vec<SourceInfo>,
    pub omitted: usize,
}
#[derive(Clone)]
struct Metadata {
    name: String,
    length: usize,
    alphabet: Alphabet,
    topology: Topology,
}
impl Metadata {
    fn from(m: &Molecule) -> Self {
        Self {
            name: m.name.clone(),
            length: m.sequence.len(),
            alphabet: m.sequence.alphabet(),
            topology: m.topology,
        }
    }
    fn choice(&self, binding: EventBinding) -> SourceInfo {
        SourceInfo {
            binding,
            name: self.name.clone(),
            length: self.length,
            alphabet: self.alphabet,
            topology: self.topology,
        }
    }
}
fn bounds(docs: &[DocumentHistory]) -> Result<(), String> {
    if docs.len() > MAX_DOCUMENTS {
        return Err("Source catalog exceeds 1,000 documents.".into());
    }
    let mut total = 0usize;
    let mut ids = BTreeSet::new();
    for doc in docs {
        if doc.id.trim().is_empty() || doc.id.len() > 128 || !ids.insert(doc.id.as_str()) {
            return Err(
                "Source catalog document identities are empty, duplicated or too long.".into(),
            );
        }
        total = total
            .checked_add(doc.event_count())
            .filter(|n| *n <= MAX_EVENTS)
            .ok_or("Source catalog exceeds 50,000 retained events.")?;
    }
    Ok(())
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
/// All current DNA heads are listed first. Historical DNA events are included
/// only for required original input revisions, in retained document/event order.
/// The historical cap never removes current heads or merges same-content events.
pub fn catalog(
    docs: &[DocumentHistory],
    required: &BTreeSet<String>,
    max_historical: usize,
) -> Result<Catalog, String> {
    bounds(docs)?;
    if max_historical > MAX_HISTORICAL
        || required.len() > 1000
        || required.iter().any(|s| !digest(s))
    {
        return Err("Source catalog historical/revision bounds exceeded.".into());
    }
    let mut choices = Vec::with_capacity(docs.len());
    // Repeated equal-content events reuse tiny display metadata, not source DNA.
    // Each choice below still receives its own exact document/event binding.
    let mut metadata = BTreeMap::<String, Metadata>::new();
    for doc in docs {
        let m = doc
            .revision_molecule_ref(doc.head_event())
            .map_err(|e| e.to_string())?;
        let info = Metadata::from(m);
        if info.alphabet == Alphabet::Dna {
            choices.push(info.choice(EventBinding {
                document_id: doc.id.clone(),
                event_id: doc.head_event().into(),
                revision: doc.head_revision().into(),
            }));
        }
        metadata.entry(doc.head_revision().into()).or_insert(info);
    }
    let mut historical = 0usize;
    let mut omitted = 0usize;
    for doc in docs {
        for event in doc.summaries() {
            if event.event_id == doc.head_event() || !required.contains(&event.revision) {
                continue;
            }
            if !metadata.contains_key(&event.revision) {
                let m = doc
                    .revision_molecule_ref(&event.event_id)
                    .map_err(|e| e.to_string())?;
                metadata.insert(event.revision.clone(), Metadata::from(m));
            }
            let info = metadata
                .get(&event.revision)
                .expect("retained metadata populated");
            if info.alphabet != Alphabet::Dna {
                continue;
            }
            if historical >= max_historical {
                omitted = omitted
                    .checked_add(1)
                    .ok_or("Source catalog count overflow.")?;
                continue;
            }
            choices.push(info.choice(EventBinding {
                document_id: doc.id.clone(),
                event_id: event.event_id,
                revision: event.revision,
            }));
            historical += 1;
        }
    }
    Ok(Catalog { choices, omitted })
}
/// Exact membership only. A same-content event in another document, another
/// event of this document or its current head cannot satisfy this binding.
pub fn resolve<'a>(
    docs: &'a [DocumentHistory],
    binding: &EventBinding,
) -> Result<&'a Molecule, String> {
    bounds(docs)?;
    if !digest(&binding.revision) || binding.event_id.is_empty() || binding.event_id.len() > 128 {
        return Err("Source event binding is malformed.".into());
    }
    let doc = docs
        .iter()
        .find(|d| d.id == binding.document_id)
        .ok_or("The exact source document is unavailable.")?;
    let molecule = doc
        .revision_molecule_ref(&binding.event_id)
        .map_err(|_| "The exact source event is not retained by this document.")?;
    if molecule.revision() != binding.revision {
        return Err("The exact source event revision does not match.".into());
    }
    Ok(molecule)
}

/// A target is an exact independently selected retained event, not the viewer head.
pub fn resolve_target<'a>(
    docs: &'a [DocumentHistory],
    binding: &EventBinding,
    expected_revision: &str,
) -> Result<&'a Molecule, String> {
    if binding.revision != expected_revision {
        return Err("The pinned independent target revision differs from this plan.".into());
    }
    let molecule = resolve(docs, binding)?;
    if molecule.sequence.alphabet() != Alphabet::Dna {
        return Err("Choose an independent DNA target event.".into());
    }
    Ok(molecule)
}
/// Bind an admitted current plan to its exact retained external events. An
/// equal-content event cannot stand in for the saved event named by an origin.
/// Returns only the ordered small binding roster; models remain borrowed.
pub fn bind_plan_inputs(
    docs: &[DocumentHistory],
    target_binding: &EventBinding,
    bindings: &BTreeMap<String, EventBinding>,
    plan: &collagene_core::planning::plan::DesignPlan,
) -> Result<Vec<collagene_core::material::lineage::InputEventBinding>, String> {
    use collagene_core::material::{capsule, lineage::InputEventBinding};
    // Native resource admission precedes allocation/copy of the binding roster.
    capsule::plan_resource_preflight(plan).map_err(|error| error.to_string())?;
    resolve_target(docs, target_binding, &plan.target_revision)?;
    let mut ordered = Vec::with_capacity(plan.inputs.len());
    for input in &plan.inputs {
        let binding = bindings
            .get(&input.id)
            .ok_or_else(|| format!("Bind the exact source event for input {} first", input.id))?;
        if binding == target_binding {
            return Err("Choose source events separately from the independent target".into());
        }
        let actual = resolve(docs, binding)?;
        if input.revision != binding.revision || &input.molecule != actual {
            return Err("A plan input differs from its exact retained source event".into());
        }
        ordered.push(InputEventBinding {
            input_id: input.id.clone(),
            event: binding.clone(),
        });
    }
    capsule::validate_input_origins(plan, &ordered).map_err(|error| error.to_string())?;
    Ok(ordered)
}
/// Admit a live reaction against explicit retained input and target events before
/// the host copies target DNA into a worker request.
pub fn bind_live_reaction<'a>(
    docs: &'a [DocumentHistory],
    target_binding: &EventBinding,
    bindings: &BTreeMap<String, EventBinding>,
    request: &collagene_core::cloning::golden_gate::plan_reaction::Request,
) -> Result<&'a Molecule, String> {
    let target = resolve_target(docs, target_binding, &request.plan.target_revision)?;
    // Preserve reaction-specific admission before copying any binding/model.
    request
        .revision(target)
        .map_err(|error| error.to_string())?;
    bind_plan_inputs(docs, target_binding, bindings, &request.plan)?;
    Ok(target)
}
/// Resolve the same exact event from a native immutable archive before recording outputs.
pub fn workspace_target<'a>(
    workspace: &'a collagene_core::documents::workspace::Workspace,
    binding: &EventBinding,
    expected_revision: &str,
) -> Result<&'a Molecule, String> {
    if binding.revision != expected_revision
        || !workspace
            .documents
            .iter()
            .any(|d| d.id == binding.document_id)
        || !workspace.history.iter().any(|e| {
            e.id == binding.event_id
                && e.document_id == binding.document_id
                && e.revision == binding.revision
        })
    {
        return Err(
            "The exact independent target event is unavailable or belongs to another plan.".into(),
        );
    }
    let molecule = workspace
        .revisions
        .get(&binding.revision)
        .ok_or("The independent target revision is unavailable.")?;
    if molecule.revision() != expected_revision || molecule.sequence.alphabet() != Alphabet::Dna {
        return Err("The independent target snapshot differs from this plan.".into());
    }
    Ok(molecule)
}
/// Capture an explicit target once when an unbound plan is opened. Later calls resolve it.
pub fn capture_target(
    workspace: &collagene_core::documents::workspace::Workspace,
    preferred: Option<&EventBinding>,
    expected_revision: &str,
) -> Result<EventBinding, String> {
    let selected = match preferred {
        Some(binding) => binding.clone(),
        None => {
            let d = workspace
                .documents
                .iter()
                .find(|d| d.id == workspace.active_document)
                .ok_or("Choose an independent target document.")?;
            EventBinding {
                document_id: d.id.clone(),
                event_id: d
                    .head_event
                    .clone()
                    .ok_or("The target has no exact retained event.")?,
                revision: d.head.clone(),
            }
        }
    };
    workspace_target(workspace, &selected, expected_revision)?;
    Ok(selected)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn molecule(s: &str) -> Molecule {
        Molecule::dna("Same sequence name", s, Topology::Linear).unwrap()
    }
    fn binding(d: &DocumentHistory) -> EventBinding {
        EventBinding {
            document_id: d.id.clone(),
            event_id: d.head_event().into(),
            revision: d.head_revision().into(),
        }
    }
    #[test]
    fn live_reaction_admission_requires_explicit_inputs_and_independent_target() {
        use collagene_core::{
            cloning::golden_gate::{GoldenGateOptions, plan_reaction::Request},
            planning::plan::{DesignPlan, Operation, PlanInput, Source},
        };
        let source = DocumentHistory::new("stock", molecule("ACGTAC")).unwrap();
        let target = DocumentHistory::new("target", molecule("GGCC")).unwrap();
        let source_binding = binding(&source);
        let target_binding = binding(&target);
        let docs = vec![source, target];
        let stock = resolve(&docs, &source_binding).unwrap();
        let options = GoldenGateOptions::default();
        let request = Request {
            plan: DesignPlan {
                name: "Explicit reaction".into(),
                standard: None,
                target_revision: target_binding.revision.clone(),
                inputs: vec![PlanInput {
                    id: "stock".into(),
                    revision: stock.revision(),
                    molecule: stock.clone(),
                }],
                steps: vec![Operation::GoldenGate {
                    templates: vec![Source::Input("stock".into())],
                    candidate_index: options.max_products,
                    options,
                }],
            },
            step_index: 0,
        };
        let mut bindings = BTreeMap::new();
        assert!(bind_live_reaction(&docs, &target_binding, &bindings, &request).is_err());
        bindings.insert("stock".into(), source_binding.clone());
        let admitted = bind_live_reaction(&docs, &target_binding, &bindings, &request).unwrap();
        assert!(std::ptr::eq(
            admitted,
            resolve(&docs, &target_binding).unwrap()
        ));
        let mut foreign = source_binding.clone();
        foreign.document_id = "target".into();
        bindings.insert("stock".into(), foreign);
        assert!(bind_live_reaction(&docs, &target_binding, &bindings, &request).is_err());
        bindings.insert("stock".into(), source_binding.clone());
        let mut changed = request.clone();
        changed.plan.inputs[0].molecule.name = "Changed snapshot".into();
        assert!(bind_live_reaction(&docs, &target_binding, &bindings, &changed).is_err());
        changed = request;
        changed.plan.target_revision = source_binding.revision.clone();
        assert!(bind_live_reaction(&docs, &source_binding, &bindings, &changed).is_err());
    }
    #[test]
    fn plan_input_origin_requires_its_actual_saved_event_not_an_equal_content_alias() {
        use collagene_core::{
            chemistry::Strand,
            documents::workspace::Workspace,
            material::{capsule, lineage, run},
            planning::plan::{DesignPlan, Operation, PlanInput, Source},
            sequence::analysis::Primer,
        };
        let source = molecule("ACGACCCCGGGGTAAC");
        let target = Molecule::dna(
            "Independent PCR target",
            "ACGACCCCGGGGTAAC",
            Topology::Linear,
        )
        .unwrap();
        let workspace = Workspace::from_documents(
            "Source-bound run fixture",
            vec![source.clone(), target.clone()],
            1,
        )
        .unwrap();
        let initial = DocumentHistory::restore_all(&workspace).unwrap();
        let source_event = binding(&initial[0]);
        let target_event = binding(&initial[1]);
        let original = DesignPlan {
            name: "Recorded actual PCR".into(),
            standard: None,
            target_revision: target.revision(),
            inputs: vec![PlanInput {
                id: "template".into(),
                revision: source.revision(),
                molecule: source,
            }],
            steps: vec![Operation::Pcr {
                binding: None,
                template: Source::Input("template".into()),
                forward: Primer::new("Forward", "ACGACCCC", "").unwrap(),
                reverse: Primer::new("Reverse", "GTTACCCC", "").unwrap(),
                template_strand: Strand::Top,
                parental_template_treatment: None,
            }],
        };
        let committed = lineage::record_run(
            &workspace,
            &original,
            target_event.clone(),
            vec![lineage::InputEventBinding {
                input_id: "template".into(),
                event: source_event,
            }],
            true,
        )
        .unwrap();
        let product = &committed.receipt.products[0];
        let selected = EventBinding {
            document_id: product.document_id.clone(),
            event_id: product.event_id.clone(),
            revision: product.revision.clone(),
        };
        let origin = capsule::capsule(
            &committed.workspace,
            &run::Selection {
                run_id: committed.receipt.run_id.clone(),
                step_index: 0,
                event: selected.clone(),
            },
        )
        .unwrap();
        let mut docs = DocumentHistory::restore_all(&committed.workspace).unwrap();
        let saved = resolve(&docs, &selected).unwrap().clone();
        let unrelated =
            DocumentHistory::new("same-content-unrelated-event", saved.clone()).unwrap();
        let alias = binding(&unrelated);
        assert_eq!(selected.revision, alias.revision);
        assert_ne!(selected, alias);
        docs.push(unrelated);
        let plan = DesignPlan {
            name: "Continue exact recorded source".into(),
            standard: None,
            target_revision: target_event.revision.clone(),
            inputs: vec![PlanInput {
                id: "saved".into(),
                revision: saved.revision(),
                molecule: saved,
            }],
            steps: vec![Operation::ReconstructRunProduct {
                template: Source::Input("saved".into()),
                origin,
            }],
        };
        let mut bound = BTreeMap::from([("saved".into(), selected.clone())]);
        let ordered = bind_plan_inputs(&docs, &target_event, &bound, &plan).unwrap();
        assert_eq!(
            ordered,
            vec![lineage::InputEventBinding {
                input_id: "saved".into(),
                event: selected
            }]
        );
        bound.insert("saved".into(), alias);
        assert!(
            bind_plan_inputs(&docs, &target_event, &bound, &plan)
                .unwrap_err()
                .contains("saved material source event differs")
        );
        // The alias is a valid explicit reference event. It is only the saved
        // origin association that it cannot satisfy; no sequence comparison
        // or blanket refusal of equal-content document choices supplies proof.
        let mut reference_only = plan;
        reference_only.steps.clear();
        bind_plan_inputs(&docs, &target_event, &bound, &reference_only).unwrap();
        bound.insert("saved".into(), target_event.clone());
        assert!(
            bind_plan_inputs(&docs, &target_event, &bound, &reference_only)
                .unwrap_err()
                .contains("separately from the independent target")
        );
    }
    #[test]
    fn current_a_and_retained_b_with_same_dna_remain_two_explicit_event_choices() {
        let a = DocumentHistory::new("doc-A", molecule("ACGTAC")).unwrap();
        let mut b = DocumentHistory::new("doc-B", molecule("ACGTAC")).unwrap();
        let old_b = binding(&b);
        b.commit(
            vec![ReferenceEdit::ReplaceSequence {
                start: 6,
                end: 6,
                replacement: "A".into(),
            }],
            "Edited B",
        )
        .unwrap();
        let required = BTreeSet::from([a.head_revision().to_string()]);
        let docs = vec![a, b];
        let c = catalog(&docs, &required, 4096).unwrap();
        assert_eq!(c.choices.len(), 3);
        assert_eq!(c.omitted, 0);
        let matching = c
            .choices
            .iter()
            .filter(|s| required.contains(&s.binding.revision))
            .collect::<Vec<_>>();
        assert_eq!(matching.len(), 2);
        assert_ne!(matching[0].binding.event_id, matching[1].binding.event_id);
        assert_eq!(matching[1].binding, old_b);
        assert_eq!(resolve(&docs, &old_b).unwrap().sequence.as_str(), "ACGTAC");
        assert!(
            std::ptr::eq(
                resolve(&docs, &old_b).unwrap(),
                docs[1].revision_molecule_ref(&old_b.event_id).unwrap()
            ),
            "resolution borrows the immutable snapshot, not a DNA clone"
        );
    }
    #[test]
    fn repeated_content_in_one_document_keeps_distinct_historical_events() {
        let mut d = DocumentHistory::new("doc-A", molecule("ACGTAC")).unwrap();
        let first = binding(&d);
        d.commit(
            vec![ReferenceEdit::ReplaceSequence {
                start: 6,
                end: 6,
                replacement: "A".into(),
            }],
            "Temporary edit",
        )
        .unwrap();
        d.commit(
            vec![ReferenceEdit::ReplaceSequence {
                start: 6,
                end: 7,
                replacement: String::new(),
            }],
            "Return to earlier content",
        )
        .unwrap();
        let final_event = binding(&d);
        assert_eq!(first.revision, final_event.revision);
        assert_ne!(first.event_id, final_event.event_id);
        let docs = vec![d];
        let required = BTreeSet::from([first.revision.clone()]);
        let c = catalog(&docs, &required, 4096).unwrap();
        assert_eq!(c.choices.len(), 2);
        assert_eq!(c.choices[0].binding, final_event);
        assert_eq!(c.choices[1].binding, first);
        resolve(&docs, &c.choices[0].binding).unwrap();
        resolve(&docs, &c.choices[1].binding).unwrap();
    }
    #[test]
    fn forged_document_foreign_event_and_revision_mismatch_never_fall_back_to_content() {
        let a = DocumentHistory::new("doc-A", molecule("ACGTAC")).unwrap();
        let b = DocumentHistory::new("doc-B", molecule("ACGTAC")).unwrap();
        let exact = binding(&a);
        let docs = vec![a, b];
        let mut forged = exact.clone();
        forged.document_id = "missing".into();
        assert!(resolve(&docs, &forged).is_err());
        forged = exact.clone();
        forged.document_id = "doc-B".into();
        assert!(
            resolve(&docs, &forged).is_err(),
            "same content in B does not own A's event"
        );
        forged = exact.clone();
        forged.event_id = "event-unknown".into();
        assert!(resolve(&docs, &forged).is_err());
        forged = exact;
        forged.revision = "0".repeat(64);
        assert!(resolve(&docs, &forged).is_err());
    }
    #[test]
    fn historical_cap_reports_all_omissions_without_hiding_current_heads_or_nonrequired_events() {
        let mut a = DocumentHistory::new("doc-A", molecule("ACGTAC")).unwrap();
        let required = BTreeSet::from([a.head_revision().to_string()]);
        a.commit(
            vec![ReferenceEdit::ReplaceSequence {
                start: 6,
                end: 6,
                replacement: "A".into(),
            }],
            "Other revision",
        )
        .unwrap();
        a.commit(
            vec![ReferenceEdit::ReplaceSequence {
                start: 6,
                end: 7,
                replacement: String::new(),
            }],
            "Same original revision",
        )
        .unwrap();
        a.commit(
            vec![ReferenceEdit::ReplaceSequence {
                start: 6,
                end: 6,
                replacement: "AA".into(),
            }],
            "Current revision",
        )
        .unwrap();
        let b = DocumentHistory::new("doc-B", molecule("GGCC")).unwrap();
        let docs = vec![a, b];
        let none = catalog(&docs, &required, 0).unwrap();
        assert_eq!(none.choices.len(), 2);
        assert_eq!(none.omitted, 2);
        let one = catalog(&docs, &required, 1).unwrap();
        assert_eq!(one.choices.len(), 3);
        assert_eq!(one.omitted, 1);
        let all = catalog(&docs, &required, 2).unwrap();
        assert_eq!(all.choices.len(), 4);
        assert_eq!(all.omitted, 0);
        assert_eq!(
            catalog(&docs, &BTreeSet::new(), 0).unwrap().choices.len(),
            2
        );
        assert!(catalog(&docs, &required, 4097).is_err());
        let too_many = vec![docs[0].clone(); 1001];
        assert!(catalog(&too_many, &required, 0).is_err());
        let duplicate = vec![docs[0].clone(), docs[0].clone()];
        assert!(resolve(&duplicate, &binding(&docs[0])).is_err());
    }
    #[test]
    fn retained_target_and_source_do_not_follow_later_heads_or_equal_content_aliases() {
        use collagene_core::documents::workspace::Workspace;
        let mut source = DocumentHistory::new("source", molecule("AGTCCGAT")).unwrap();
        let source_event = binding(&source);
        let mut target = DocumentHistory::new("target", molecule("AGTCCGAT")).unwrap();
        let target_event = binding(&target);
        source
            .commit(
                vec![ReferenceEdit::ReplaceSequence {
                    start: 0,
                    end: 8,
                    replacement: "TTTTAAAA".into(),
                }],
                "Later source edit",
            )
            .unwrap();
        target
            .commit(
                vec![ReferenceEdit::ReplaceSequence {
                    start: 0,
                    end: 8,
                    replacement: "CCCCGGGG".into(),
                }],
                "Later target edit",
            )
            .unwrap();
        let docs = vec![source, target];
        let before = docs.iter().map(binding).collect::<Vec<_>>();
        assert_eq!(
            resolve(&docs, &source_event).unwrap().sequence.as_str(),
            "AGTCCGAT"
        );
        assert_eq!(
            resolve_target(&docs, &target_event, &target_event.revision)
                .unwrap()
                .sequence
                .as_str(),
            "AGTCCGAT"
        );
        let mut workspace =
            Workspace::from_documents("Unrelated viewer", vec![molecule("AAAATTTT")], 0).unwrap();
        for doc in &docs {
            doc.contribute(&mut workspace).unwrap();
        }
        workspace.validate().unwrap();
        assert_eq!(
            capture_target(&workspace, Some(&target_event), &target_event.revision).unwrap(),
            target_event
        );
        assert!(capture_target(&workspace, None, &target_event.revision).is_err());
        assert_eq!(
            workspace_target(&workspace, &target_event, &target_event.revision)
                .unwrap()
                .sequence
                .as_str(),
            "AGTCCGAT"
        );
        let mut wrong = target_event.clone();
        wrong.document_id = source_event.document_id.clone();
        assert!(resolve_target(&docs, &wrong, &target_event.revision).is_err());
        assert!(workspace_target(&workspace, &wrong, &target_event.revision).is_err());
        assert!(workspace_target(&workspace, &target_event, &"0".repeat(64)).is_err());
        assert_eq!(docs.iter().map(binding).collect::<Vec<_>>(), before);
    }
}
