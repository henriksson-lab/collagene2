//! TOPO authoring projection from native template-alignment results.
#[cfg(target_arch = "wasm32")]
pub(in crate::workflow) mod view;

use crate::cloning::methods::topo_preparation::{self, Draft};
use collagene_core::{
    cloning::topo::preparation::PreparationSource,
    planning::{
        plan::Source,
        workflow::{
            preparation::{OrderedPrimer, PrimerPair},
            primer_analysis,
        },
    },
};

fn primer_selection(draft: &Draft, names: &[String; 2]) -> Result<(Source, PrimerPair), String> {
    if draft.insert_template.is_empty() {
        return Err("Choose the insert template.".into());
    }
    if draft.forward_sequence.trim().is_empty() || draft.reverse_sequence.trim().is_empty() {
        return Err("Enter both insert primers.".into());
    }
    Ok((
        Source::Input(draft.insert_template.clone()),
        PrimerPair {
            forward: OrderedPrimer::new(names[0].clone(), &draft.forward_sequence)?,
            reverse: OrderedPrimer::new(names[1].clone(), &draft.reverse_sequence)?,
        },
    ))
}

fn inferred_preparation(
    draft: &Draft,
    names: &[String; 2],
    source_revision: &str,
    report: &primer_analysis::Report,
) -> Result<
    (
        Vec<(String, String)>,
        collagene_core::cloning::topo::preparation::PreparationRequest,
    ),
    String,
> {
    let (_, pair) = primer_selection(draft, names)?;
    let Some(forward) = report.primers.first() else {
        return Err("Forward primer analysis is unavailable.".into());
    };
    let Some(reverse) = report.primers.get(1) else {
        return Err("Reverse primer analysis is unavailable.".into());
    };
    if report.source_revision != source_revision
        || forward.analysis.ordered_sequence != pair.forward.sequence.as_str()
        || reverse.analysis.ordered_sequence != pair.reverse.sequence.as_str()
        || forward.analysis.name != pair.forward.name
        || reverse.analysis.name != pair.reverse.name
    {
        return Err("Updating preparation…".into());
    }
    let mut inferred = draft.clone();
    inferred.forward_annealing = forward.analysis.annealing.len();
    inferred.reverse_annealing = reverse.analysis.annealing.len();
    let (roles, mut preparation) = topo_preparation::preparation_request(&inferred, None)?;
    if let PreparationSource::Original { insert, .. } = &mut preparation.source {
        insert.forward.name = pair.forward.name;
        insert.reverse.name = pair.reverse.name;
    }
    Ok((roles, preparation))
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use collagene_core::planning::workflow::Workflow;
    use collagene_model::{Molecule, Sequence, Topology};

    #[test]
    fn topo_preparation_uses_native_pairing_and_preserves_full_oligos_and_names() {
        let source = Molecule::dna(
            "Insert template",
            "AGTCCGATGCTACGTAGGACTTCAGACCTGTAGATCGTCA",
            Topology::Linear,
        )
        .unwrap();
        let mut workflow = Workflow::new("TOPO".into());
        workflow
            .capture(&source, "doc".into(), "event".into(), None, false)
            .unwrap();
        let id = workflow.components[0].id.clone();
        let sequence = source.sequence.as_str();
        let reverse = Sequence::dna(&sequence[sequence.len() - 12..])
            .unwrap()
            .reverse_complement()
            .unwrap();
        let names = ["My_insert_fwd".into(), "My_insert_rev".into()];
        let draft = Draft {
            vector_top: "vector-top".into(),
            vector_bottom: "vector-bottom".into(),
            vector_top_length: 14,
            vector_bottom_length: 14,
            insert_template: id,
            forward_sequence: format!("CCCC{}", &sequence[..12]),
            reverse_sequence: format!("GGG{}", reverse.as_str()),
            forward_annealing: 1,
            reverse_annealing: 1,
            preparation_assumption: "Actual activated TA vector".into(),
            activation_confirmed: true,
            add_a_tail: true,
            ..Default::default()
        };
        let (source_binding, pair) = primer_selection(&draft, &names).unwrap();
        let request = primer_analysis::Request {
            binding: None,
            workflow,
            source: source_binding,
            forward: pair.forward.clone(),
            reverse: pair.reverse.clone(),
            conditions: Default::default(),
            binding_options: Default::default(),
        };
        let report = request.execute().unwrap();
        let (_, prepared) =
            inferred_preparation(&draft, &names, &source.revision(), &report).unwrap();
        let PreparationSource::Original { insert, .. } = prepared.source else {
            panic!("Original preparation")
        };
        assert_eq!(insert.forward.name, names[0]);
        assert_eq!(insert.reverse.name, names[1]);
        assert_eq!(
            insert.forward.ordered_sequence(),
            pair.forward.sequence.as_str()
        );
        assert_eq!(
            insert.reverse.ordered_sequence(),
            pair.reverse.sequence.as_str()
        );
        assert_eq!(insert.forward.annealing.len(), 12);
        assert_eq!(insert.reverse.annealing.len(), 12);
        assert!(inferred_preparation(&draft, &names, &"a".repeat(64), &report).is_err());
        let mut edited = draft.clone();
        edited.forward_sequence.push('A');
        assert!(inferred_preparation(&edited, &names, &source.revision(), &report).is_err());
        let mut undeclared = draft;
        undeclared.activation_confirmed = false;
        assert!(inferred_preparation(&undeclared, &names, &source.revision(), &report).is_err());
    }
}
