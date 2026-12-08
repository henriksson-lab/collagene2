//! Sequential declarations from original-coordinate patches. Intended intermediate
//! frames supply primer literals only; physical PCR always consumes the preceding
//! actual plan step. No intermediate reference is installed as a template stock.
use crate::{
    chemistry::EndTreatment,
    cloning::{
        golden_gate::domestication::{
            Patch,
            preparation::{InverseRound, RoundEvidence},
        },
        pcr::mutagenesis::{self, InversePcrOptions},
    },
    planning::plan::{Operation, OrientedSource, PlanInput, Source},
};
use collagene_model::{Error, Sequence, Topology};
const MAX_ROUNDS: usize = 32;
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("sequential domestication: {s}"))
}
fn round_name(input: &PlanInput, round: &InverseRound, index: usize, reverse: bool) -> String {
    let n = input.molecule.sequence.len();
    let source = format!("{}_{}", input.molecule.name, index + 1);
    let start = round.edit_end % n;
    let end = if round.edit_start == 0 {
        n
    } else {
        round.edit_start
    };
    crate::cloning::pcr::primer_names::generated_name(&source, start, end, reverse)
}
fn contains(round: &InverseRound, position: usize, n: usize) -> bool {
    let position = if position < round.edit_start {
        position + n
    } else {
        position
    };
    position >= round.edit_start && position < round.edit_end
}
pub(crate) fn preflight(
    input: &PlanInput,
    patches: &[Patch],
    rounds: &[InverseRound],
) -> Result<(), Error> {
    let n = input.molecule.sequence.len();
    if input.molecule.topology != Topology::Circular
        || n == 0
        || !(2..=MAX_ROUNDS).contains(&rounds.len())
        || patches.is_empty()
    {
        return Err(bad(
            "declare2..32 rounds over one circular original and actual selected substitutions",
        ));
    }
    let mut work = 0usize;
    let mut material = 0usize;
    for round in rounds {
        let span = round
            .edit_end
            .checked_sub(round.edit_start)
            .filter(|s| *s > 0 && *s < n)
            .ok_or_else(|| bad("each round replaces a nonempty proper original interval"))?;
        if round.edit_start >= n
            || round.edit_end > round.edit_start + n
            || !(8..=80).contains(&round.forward_length)
            || !(8..=80).contains(&round.reverse_length)
            || round.forward_length + round.reverse_length > n - span
            || round.reverse_tail_bases > span
            || span - round.reverse_tail_bases + round.forward_length > 200
            || round.reverse_tail_bases + round.reverse_length > 200
        {
            return Err(bad(
                "original-coordinate round or complete oligo lengths exceed supported bounds",
            ));
        }
        if !patches.iter().any(|p| contains(round, p.position, n)) {
            return Err(bad(
                "every round must carry at least one selected substitution",
            ));
        }
        work = work
            .checked_add(
                n.checked_mul(8 * (round.forward_length + round.reverse_length))
                    .ok_or(Error::TooLarge)?,
            )
            .filter(|w| *w <= 100_000_000)
            .ok_or(Error::TooLarge)?;
        material = material
            .checked_add(n.checked_mul(8).ok_or(Error::TooLarge)?)
            .filter(|m| *m <= 64 * 1024 * 1024)
            .ok_or(Error::TooLarge)?;
    }
    let mut seen = std::collections::BTreeSet::new();
    for patch in patches {
        if patch.position >= n
            || patch.expected.len() != 1
            || patch.replacement.len() != 1
            || !patch.expected.bytes().all(|b| b"ACGT".contains(&b))
            || !patch.replacement.bytes().all(|b| b"ACGT".contains(&b))
            || patch.expected == patch.replacement
            || input.molecule.sequence.as_str().as_bytes()[patch.position]
                != patch.expected.as_bytes()[0]
            || !seen.insert(patch.position)
            || rounds
                .iter()
                .filter(|r| contains(r, patch.position, n))
                .count()
                != 1
        {
            return Err(bad(
                "assign each distinct exact original substitution to exactly one round",
            ));
        }
    }
    Ok(())
}
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn compile(
    input: &PlanInput,
    patches: &[Patch],
    rounds: &[InverseRound],
    material: Option<&crate::material::run::MaterialOrigin>,
) -> Result<(Vec<Operation>, Vec<RoundEvidence>), Error> {
    preflight(input, patches, rounds)?;
    let n = input.molecule.sequence.len();
    let mut intended = input.molecule.sequence.as_str().as_bytes().to_vec();
    let mut origin = 0usize;
    let mut steps = Vec::with_capacity(3 * rounds.len() + usize::from(material.is_some()));
    let mut template = crate::cloning::golden_gate::domestication::preparation::append_origin(
        &input.id, material, &mut steps,
    );
    let mut evidence = Vec::with_capacity(rounds.len());
    for (index, round) in rounds.iter().enumerate() {
        // This sequence is explicitly an intended coordinate frame for oligo
        // declarations. It is never a Molecule or a physical plan input.
        let text = (0..n)
            .map(|i| intended[(i + origin) % n] as char)
            .collect::<String>();
        let frame = Sequence::dna(&text)?;
        let edit_start = (round.edit_start + n - origin) % n;
        let span = round.edit_end - round.edit_start;
        let mut inserted = (0..span)
            .map(|i| intended[(round.edit_start + i) % n])
            .collect::<Vec<_>>();
        for patch in patches.iter().filter(|p| contains(round, p.position, n)) {
            let offset = (patch.position + n - round.edit_start) % n;
            inserted[offset] = patch.replacement.as_bytes()[0];
        }
        let options = InversePcrOptions {
            parental_template_treatment: None,
            edit_start,
            edit_end: edit_start + span,
            inserted: String::from_utf8(inserted)
                .map_err(|_| bad("non-ASCII literal substitution"))?,
            forward_length: round.forward_length,
            reverse_length: round.reverse_length,
            reverse_tail_bases: round.reverse_tail_bases,
        };
        let parts = mutagenesis::inverse_parts(&frame, &input.molecule.name, &options)?;
        let mut forward = parts.forward;
        let mut reverse = parts.reverse;
        forward.name = round_name(input, round, index, false);
        reverse.name = round_name(input, round, index, true);
        let pcr = steps.len();
        steps.push(Operation::Pcr {
            binding: None,
            parental_template_treatment: None,
            template: template.clone(),
            forward: forward.clone(),
            reverse: reverse.clone(),
            template_strand: crate::chemistry::Strand::Top,
        });
        steps.push(Operation::TreatEnds {
            template: Source::Step(pcr),
            treatment: EndTreatment::Phosphorylate,
        });
        steps.push(Operation::Ligate {
            fragments: vec![OrientedSource {
                source: Source::Step(pcr + 1),
                reverse: false,
            }],
            circular: true,
            allow_nicked: false,
            options: Default::default(),
        });
        evidence.push(RoundEvidence {
            round: round.clone(),
            template: template.clone(),
            source_origin: origin,
            options,
            forward,
            reverse,
            forward_location: parts.forward_location,
            reverse_location: parts.reverse_location,
            retained_template_length: parts.retained,
        });
        template = Source::Step(pcr + 2);
        for patch in patches.iter().filter(|p| contains(round, p.position, n)) {
            intended[patch.position] = patch.replacement.as_bytes()[0];
        }
        // PCR starts with the forward5′ tail (insertion suffix), then retained
        // template and reverse-tail complement. Keep that actual product origin.
        origin = (round.edit_start + round.reverse_tail_bases) % n;
    }
    Ok((steps, evidence))
}

/// Bound native round receipts to declarations and their literal operation graph.
/// Primer design and intended intermediate sequence reconstruction stay native.
pub(crate) fn validate_receipt(
    input: &PlanInput,
    patches: &[Patch],
    rounds: &[InverseRound],
    evidence: &[RoundEvidence],
    plan: &crate::planning::plan::DesignPlan,
    material: Option<&crate::material::run::MaterialOrigin>,
) -> Result<(), Error> {
    preflight(input, patches, rounds)?;
    if evidence.len() != rounds.len()
        || plan.steps.len() != 3 * rounds.len() + usize::from(material.is_some())
        || plan.name
            != format!(
                "Sequential inverse-PCR domestication of {}",
                input.molecule.name
            )
    {
        return Err(bad("round receipt inventory changed"));
    }
    let n = input.molecule.sequence.len();
    let mut origin = 0usize;
    let mut steps = Vec::new();
    let mut template = super::preparation::append_origin(&input.id, material, &mut steps);
    for (index, (round, actual)) in rounds.iter().zip(evidence).enumerate() {
        let span = round.edit_end - round.edit_start;
        let edit_start = (round.edit_start + n - origin) % n;
        if crate::encoding::bounded_json::hash(&actual.round)?
            != crate::encoding::bounded_json::hash(round)?
            || actual.source_origin != origin
            || actual.template != template
            || actual.options.edit_start != edit_start
            || actual.options.edit_end != edit_start + span
            || actual.options.inserted.len() != span
            || actual.options.parental_template_treatment.is_some()
            || actual.options.forward_length != round.forward_length
            || actual.options.reverse_length != round.reverse_length
            || actual.options.reverse_tail_bases != round.reverse_tail_bases
            || actual.retained_template_length != n - span
            || actual.forward.annealing.len() != round.forward_length
            || actual.reverse.annealing.len() != round.reverse_length
            || actual.forward.tail.len() != span - round.reverse_tail_bases
            || actual.reverse.tail.len() != round.reverse_tail_bases
            || actual.forward.name != round_name(input, round, index, false)
            || actual.reverse.name != round_name(input, round, index, true)
            || !actual
                .options
                .inserted
                .bytes()
                .all(|base| b"ACGT".contains(&base))
        {
            return Err(bad("round coordinate or oligo receipt changed"));
        }
        for primer in [&actual.forward, &actual.reverse] {
            crate::cloning::pcr::outputs::primer(primer)?;
        }
        actual.forward_location.validate(n)?;
        actual.reverse_location.validate(n)?;
        let pcr = steps.len();
        steps.push(Operation::Pcr {
            binding: None,
            parental_template_treatment: None,
            template: template.clone(),
            forward: actual.forward.clone(),
            reverse: actual.reverse.clone(),
            template_strand: crate::chemistry::Strand::Top,
        });
        steps.push(Operation::TreatEnds {
            template: Source::Step(pcr),
            treatment: EndTreatment::Phosphorylate,
        });
        steps.push(Operation::Ligate {
            fragments: vec![OrientedSource {
                source: Source::Step(pcr + 1),
                reverse: false,
            }],
            circular: true,
            allow_nicked: false,
            options: Default::default(),
        });
        template = Source::Step(pcr + 2);
        origin = (round.edit_start + round.reverse_tail_bases) % n;
    }
    if crate::encoding::bounded_json::hash(&steps)?
        != crate::encoding::bounded_json::hash(&plan.steps)?
    {
        return Err(bad("round operation graph changed"));
    }
    Ok(())
}
