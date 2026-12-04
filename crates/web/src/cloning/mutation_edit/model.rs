//! A literal edited reference reduced to one bounded replacement for inverse PCR.
use collagene_core::{
    cloning::pcr::{
        mutagenesis::{InversePcrDesign, InversePcrOptions},
        mutation_intent,
    },
    planning::workflow::{BuilderMethod, Placement, Workflow, mutagenesis},
    verification::{
        checks::{CheckScope, CheckVerdict, RuleId},
        evidence::Status,
    },
};
use collagene_model::{Alphabet, Molecule, Topology};

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct TargetEdit {
    name: String,
    start: usize,
    end: usize,
    inserted: String,
}
impl TargetEdit {
    pub fn between(source: &Molecule, target: &Molecule, name: String) -> Result<Self, String> {
        if source.sequence.alphabet() != Alphabet::Dna
            || target.sequence.alphabet() != Alphabet::Dna
            || source.topology != Topology::Circular
            || target.topology != Topology::Circular
        {
            return Err("Choose a circular DNA template.".into());
        }
        if name.trim().is_empty() || name.len() > 256 || name.chars().any(char::is_control) {
            return Err("Enter a name for the edited plasmid.".into());
        }
        let a = source.sequence.as_str().as_bytes();
        let b = target.sequence.as_str().as_bytes();
        let start = a.iter().zip(b).take_while(|(a, b)| a == b).count();
        if start == a.len() && start == b.len() {
            return Err("Edit the sequence to design the mutation.".into());
        }
        let suffix = a[start..]
            .iter()
            .rev()
            .zip(b[start..].iter().rev())
            .take_while(|(a, b)| a == b)
            .count();
        let end = a.len() - suffix;
        let inserted = target.sequence.as_str()[start..b.len() - suffix].to_owned();
        let defaults = InversePcrOptions::default();
        let tail_capacity = 2 * collagene_core::cloning::pcr::reuse::MAX_ORDERED_BASES
            - defaults.forward_length
            - defaults.reverse_length;
        if inserted.len() > tail_capacity {
            return Err(format!(
                "Limit: {tail_capacity} inserted bases for this primer pair."
            ));
        }
        if !inserted.bytes().all(|base| b"ACGT".contains(&base)) {
            return Err("Use A, C, G and T in the edited region.".into());
        }
        Ok(Self {
            name,
            start,
            end,
            inserted,
        })
    }
    pub fn request(&self) -> mutation_intent::Request {
        mutation_intent::Request {
            name: self.name.clone(),
            edit_start: self.start,
            edit_end: self.end,
            inserted: self.inserted.clone(),
        }
    }
    pub fn options(&self) -> InversePcrOptions {
        InversePcrOptions {
            edit_start: self.start,
            edit_end: self.end,
            inserted: self.inserted.clone(),
            reverse_tail_bases: self.inserted.len() / 2,
            ..Default::default()
        }
    }
    pub fn configure(&self, mut captured: Workflow) -> Result<Workflow, String> {
        let component = captured
            .components
            .first()
            .ok_or("The mutagenesis template is unavailable.")?
            .id
            .clone();
        captured.name = self.name.clone();
        captured.plan.name = captured.name.clone();
        let builder = captured.builder.as_mut().ok_or("No design is attached.")?;
        builder.enabled = true;
        builder.circular = true;
        builder.arrangement = vec![Placement::Component {
            component: component.clone(),
            reverse: false,
        }];
        builder.method = Some(BuilderMethod::Mutagenesis(mutagenesis::Settings {
            component,
            options: self.options(),
        }));
        captured.plan.steps.clear();
        captured.validate_structure()?;
        Ok(captured)
    }
}

/// Admit the native target comparison; circular products need not retain the
/// reference origin. The exact independently edited target stays request-bound.
pub(super) fn accept_design(
    report: &InversePcrDesign,
    request_revision: &str,
    source_revision: &str,
    target_revision: &str,
) -> Result<(), String> {
    report
        .validate_binding(request_revision)
        .map_err(|error| error.to_string())?;
    if report.source_revision != source_revision || report.target_revision != target_revision {
        return Err("The PCR design differs from the selected template or edited sequence.".into());
    }
    let final_step = report.plan.steps.len().checked_sub(1);
    let target_matches = report.verification.findings.iter().any(|finding| {
        finding.rule == RuleId::TargetAgreement
            && finding.verdict == CheckVerdict::Pass
            && matches!(&finding.scope, CheckScope::Target { step_index } if Some(*step_index) == final_step)
    });
    if report.verification.status == Status::Invalid
        || report.verification.final_product().is_none()
        || !target_matches
    {
        return Err(
            "The primers do not produce the edited sequence. Adjust the edited region.".into(),
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn circle(bases: &str) -> Molecule {
        Molecule::dna("source", bases, Topology::Circular).unwrap()
    }
    #[test]
    fn substitution_insertion_and_deletion_preserve_independent_target() {
        let source = circle("ACGTAACCGGTT");
        for (target, span, inserted) in [
            ("ACGTATCCGGTT", (5, 6), "T"),
            ("ACGTATTAACCGGTT", (5, 5), "TTA"),
            ("ACGTCCGGTT", (4, 6), ""),
        ] {
            let target = circle(target);
            let edit = TargetEdit::between(&source, &target, "mutant".into()).unwrap();
            let request = edit.request();
            let predicted = mutation_intent::build(&source, &request).unwrap();
            assert_eq!(predicted.target.sequence, target.sequence);
            assert_eq!((request.edit_start, request.edit_end), span);
            assert_eq!(request.inserted, inserted);
            assert_eq!(source.sequence.as_str(), "ACGTAACCGGTT");
        }
    }
    #[test]
    fn unchanged_nonconcrete_and_unbounded_edits_are_not_designable() {
        let source = circle("ACGTACGT");
        assert!(TargetEdit::between(&source, &source, "mutant".into()).is_err());
        assert!(TargetEdit::between(&source, &circle("ACGNACGT"), "mutant".into()).is_err());
        assert!(TargetEdit::between(&source, &circle(&"A".repeat(362)), "mutant".into()).is_err());
    }
    #[test]
    fn insertion_capacity_accounts_for_both_twenty_base_binding_domains() {
        let source = circle(&"ACGT".repeat(20));
        for (length, accepted) in [(360, true), (361, false)] {
            let target = circle(&format!(
                "{}{}{}",
                &source.sequence.as_str()[..40],
                "A".repeat(length),
                &source.sequence.as_str()[40..]
            ));
            let edit = TargetEdit::between(&source, &target, "mutant".into());
            assert_eq!(edit.is_ok(), accepted);
            if let Ok(edit) = edit {
                let options = edit.options();
                assert_eq!(
                    options.forward_length + options.inserted.len() - options.reverse_tail_bases,
                    200
                );
                assert_eq!(options.reverse_length + options.reverse_tail_bases, 200);
            }
        }
    }
    #[test]
    fn native_rotated_product_is_accepted_but_a_different_target_is_not() {
        let mut state = 391u64;
        let sequence = (0..120)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize] as char
            })
            .collect::<String>();
        let source = circle(&sequence);
        let replacement = source.sequence.as_str()[28..32]
            .bytes()
            .map(|base| if base == b'A' { 'C' } else { 'A' })
            .collect::<String>();
        let target = mutation_intent::build(
            &source,
            &mutation_intent::Request {
                name: "mutant".into(),
                edit_start: 28,
                edit_end: 32,
                inserted: replacement,
            },
        )
        .unwrap()
        .target;
        let edit = TargetEdit::between(&source, &target, "mutant".into()).unwrap();
        let report = collagene_core::cloning::pcr::mutagenesis::design_inverse_pcr(
            &source,
            &target,
            None,
            &edit.options(),
        )
        .unwrap();
        assert_eq!(
            report.verification.status,
            Status::ConsistentUnderAssumptions,
            "{:?}",
            report.verification.findings
        );
        assert_ne!(
            report.verification.final_product().unwrap().sequence,
            target.sequence
        );
        accept_design(
            &report,
            &report.context_revision,
            &source.revision(),
            &target.revision(),
        )
        .unwrap();
        assert!(
            accept_design(
                &report,
                &report.context_revision,
                &source.revision(),
                &source.revision()
            )
            .is_err()
        );
        let mut missing_comparison = report.clone();
        missing_comparison
            .verification
            .findings
            .retain(|finding| finding.rule != RuleId::TargetAgreement);
        assert!(
            accept_design(
                &missing_comparison,
                &report.context_revision,
                &source.revision(),
                &target.revision()
            )
            .is_err()
        );
    }
    #[test]
    fn workflow_keeps_the_original_template_and_independently_edited_target() {
        let source = circle("ACGTAACCGGTT");
        let target = circle("ACGTATCCGGTT");
        let mut captured = Workflow::new("design".into());
        captured
            .capture(
                &source,
                "template".into(),
                "source-event".into(),
                None,
                false,
            )
            .unwrap();
        let edit = TargetEdit::between(&source, &target, "mutant".into()).unwrap();
        let workflow = edit.configure(captured).unwrap();
        assert_eq!(workflow.plan.inputs[0].molecule, source);
        assert_eq!(workflow.components[0].event, "source-event");
        assert_eq!(workflow.target().unwrap().sequence, target.sequence);
        assert!(workflow.plan.steps.is_empty());
    }
}
