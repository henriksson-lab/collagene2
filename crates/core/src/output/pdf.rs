//! Embedded, deterministic, printable protocol PDF. No filesystem or subprocess use.
//! PDF syntax/font objects use pdf-writer; scientific content is reverified here.
use crate::{
    chemistry::DuplexSummary,
    output::svg::{self, MapScene},
    planning::plan::{DesignPlan, Operation, Source},
    verification::{self, evidence::Status},
};
use collagene_model::{Error, Molecule, Topology};
use pdf_writer::types::{CidFontType, FontFlags, SystemInfo, UnicodeCmap};
use pdf_writer::{Content, Finish, Name, Pdf, Rect, Ref, Str, TextStr};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::{FRAC_PI_2, TAU},
    io,
};
use ttf_parser::Face;

const FONT: &[u8] = include_bytes!("../../assets/fonts/LiberationSans-Regular.ttf");
const MARGIN: f32 = 42.0;
const WIDTH: f32 = 595.0;
const HEIGHT: f32 = 842.0;
const TEXT_WIDTH: f32 = WIDTH - MARGIN * 2.0;
const BOTTOM: f32 = 56.0;
const TOP: f32 = 762.0;
pub const MAX_PDF_BYTES: usize = 16 * 1024 * 1024;
pub const MAX_PDF_PAGES: usize = 256;
pub const MAX_PDF_TEXT_BYTES: usize = 512 * 1024;
const MAX_INPUT_BYTES: usize = 32 * 1024 * 1024;
const MAX_GLYPHS: usize = 4096;
const GREEN: [f32; 3] = [0.08, 0.31, 0.27];
const INK: [f32; 3] = [0.10, 0.19, 0.17];
const RED: [f32; 3] = [0.65, 0.13, 0.12];

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct PdfReport {
    pub bytes: Vec<u8>,
    pub pages: usize,
    pub warnings: Vec<String>,
    pub status: Status,
    pub plan_revision: String,
    pub target_revision: String,
    pub engine_version: String,
}

struct CountBytes(usize);
impl io::Write for CountBytes {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0 = self
            .0
            .checked_add(bytes.len())
            .filter(|n| *n <= MAX_INPUT_BYTES)
            .ok_or_else(|| io::Error::other("PDF source limit"))?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
pub(crate) fn preflight(plan: &DesignPlan, target: &Molecule) -> Result<(), Error> {
    if plan.inputs.len() > 1000 || plan.steps.len() > 1000 {
        return Err(Error::TooLarge);
    }
    target.validate()?;
    for input in &plan.inputs {
        input.molecule.validate()?;
    }
    let mut count = CountBytes(0);
    serde_json::to_writer(&mut count, plan).map_err(|_| Error::TooLarge)?;
    serde_json::to_writer(&mut count, target).map_err(|_| Error::TooLarge)?;
    Ok(())
}
fn source_name(source: &Source, plan: &DesignPlan) -> String {
    match source {
        Source::Input(id) => {
            let mut matches = plan
                .inputs
                .iter()
                .enumerate()
                .filter(|(_, input)| input.id == *id);
            match (matches.next(), matches.next()) {
                (Some((index, input)), None) => {
                    format!("{} (source {})", input.molecule.name, index + 1)
                }
                _ => "saved source".into(),
            }
        }
        Source::Step(index) => index
            .checked_add(1)
            .map(|number| format!("product of step {number}"))
            .unwrap_or_else(|| "saved material".into()),
    }
}

/// Draft protocols can contain rejected caller coordinates; displaying them
/// must not overflow before the corresponding validation finding is shown.
fn display_number(index: usize) -> String {
    index
        .checked_add(1)
        .map(|value| value.to_string())
        .unwrap_or_else(|| "out of range".into())
}
// TOPO request/evidence text shares the PDF text ceiling before collecting a
// String. Large valid graphs fail explicitly rather than truncate a recipe or
// allocate an unbounded JSON value merely to discover the PDF is too large.
struct TopoText(Vec<u8>);
impl io::Write for TopoText {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if self
            .0
            .len()
            .checked_add(bytes.len())
            .is_none_or(|n| n > MAX_PDF_TEXT_BYTES)
        {
            return Err(io::Error::other("TOPO PDF text limit"));
        }
        self.0
            .try_reserve(bytes.len())
            .map_err(|_| io::Error::other("TOPO PDF text allocation"))?;
        self.0.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
impl TopoText {
    fn finish(self) -> Result<String, Error> {
        String::from_utf8(self.0).map_err(|error| Error::Format(error.to_string()))
    }
}
fn topo_call(call: &crate::cloning::topo::physical::Call) -> String {
    format!(
        "source strand {} base {}",
        display_number(call.strand),
        display_number(call.index)
    )
}
fn topo_optional_call(call: Option<&crate::cloning::topo::physical::Call>) -> String {
    call.map(topo_call)
        .unwrap_or_else(|| "not established".into())
}
fn topo_five_prime(value: crate::cloning::topo::physical::FivePrime) -> &'static str {
    use crate::cloning::topo::physical::FivePrime;
    match value {
        FivePrime::Hydroxyl => "hydroxyl",
        FivePrime::Phosphate => "phosphate",
        FivePrime::Blocked => "blocked",
        FivePrime::Unknown => "unknown",
    }
}
fn topo_three_prime(value: &crate::cloning::topo::physical::ThreePrime) -> &'static str {
    use crate::cloning::topo::physical::{Enzyme, ThreePrime};
    match value {
        ThreePrime::Hydroxyl => "hydroxyl",
        ThreePrime::Phosphate => "phosphate",
        ThreePrime::Blocked => "blocked",
        ThreePrime::Unknown => "unknown",
        ThreePrime::Phosphotyrosyl {
            enzyme: Enzyme::VacciniaTypeIBTyr274,
            ..
        } => "covalent phosphotyrosyl, vaccinia type IB Tyr274",
        ThreePrime::Phosphotyrosyl {
            enzyme: Enzyme::Uncharacterized,
            ..
        } => "covalent phosphotyrosyl, uncharacterized enzyme",
    }
}
fn topo_role(
    role: &str,
    sources: &[crate::planning::plan::TopoSource],
    plan: &DesignPlan,
) -> String {
    sources
        .iter()
        .enumerate()
        .find(|(_, source)| source.role == role)
        .map(|(index, source)| {
            format!(
                "parent {}: {}",
                index + 1,
                source_name(&source.source, plan)
            )
        })
        .unwrap_or_else(|| "saved source".into())
}
pub(crate) fn annotation_source_name(role: &str, plan: &DesignPlan, step_index: usize) -> String {
    match plan.steps.get(step_index) {
        Some(
            Operation::Topo { sources, .. }
            | Operation::CheckedTopo { sources, .. }
            | Operation::TopoActions { sources, .. }
            | Operation::PhysicalRecombine { sources, .. }
            | Operation::MultiSiteRecombineReference { sources, .. },
        ) => topo_role(role, sources, plan),
        _ => "saved source".into(),
    }
}
// Both human exporters use this bounded typed preparation transcript. Capsule
// validation remains with its existing owner; no history decoder is duplicated.
fn topo_recipe_text(
    request: &crate::cloning::topo::Request,
    sources: &[crate::planning::plan::TopoSource],
    plan: &DesignPlan,
) -> Result<String, Error> {
    crate::material::capsule::native_origins_preflight(
        request
            .recipe
            .materials
            .iter()
            .filter_map(|material| match material {
                crate::cloning::topo::MaterialRecipe::SavedGraph { origin, .. } => {
                    Some(crate::material::capsule::NativeOriginRef::TopoGraph(origin))
                }
                _ => None,
            }),
    )?;
    let mut out = TopoText(Vec::new());
    topo_recipe_lines(&mut out, request, sources, plan, &[], 0)?;
    out.finish()
}
fn topo_recipe_lines(
    out: &mut TopoText,
    request: &crate::cloning::topo::Request,
    sources: &[crate::planning::plan::TopoSource],
    plan: &DesignPlan,
    saved_roles: &[&str],
    depth: usize,
) -> Result<(), Error> {
    use io::Write as _;
    if depth > crate::material::capsule::MAX_NESTING {
        return Err(Error::TooLarge);
    }
    let role_name = |role: &str| {
        if saved_roles.is_empty() {
            topo_role(role, sources, plan)
        } else {
            saved_roles
                .iter()
                .position(|candidate| *candidate == role)
                .map(|index| format!("saved source {}", index + 1))
                .unwrap_or_else(|| "saved source".into())
        }
    };
    writeln!(out, "{} preparation; source intervals and strand bases are shown one-based. Circular source intervals may cross their origin; lengths are explicit.",
        if depth == 0 { "Current" } else { "Retained saved-graph" }).map_err(|_| Error::TooLarge)?;
    for (index, material) in request.recipe.materials.iter().enumerate() {
        match material {
            crate::cloning::topo::MaterialRecipe::Prepared {
                assumption,
                strands,
                pairing,
                ..
            } => {
                writeln!(out, "Prepared material {}: {assumption}. Activation and terminal chemistry are explicit hypotheses.", index + 1).map_err(|_| Error::TooLarge)?;
                for (strand_index, strand) in strands.iter().enumerate() {
                    writeln!(
                        out,
                        "Material strand {}: 5prime {}; 3prime {}.",
                        strand_index + 1,
                        topo_five_prime(strand.five_prime),
                        topo_three_prime(&strand.three_prime)
                    )
                    .map_err(|_| Error::TooLarge)?;
                    for interval in &strand.segments {
                        writeln!(
                            out,
                            "Read {} from base {} for {} bases; reverse complement {}.",
                            role_name(&interval.source_role),
                            interval.start + 1,
                            interval.length,
                            interval.reverse
                        )
                        .map_err(|_| Error::TooLarge)?;
                    }
                }
                for span in pairing {
                    writeln!(out, "Pair {} antiparallel bases: material strand {} from base {}, material strand {} from base {}.", span.length, span.strand_a + 1, span.start_a + 1, span.strand_b + 1, span.start_b + 1).map_err(|_| Error::TooLarge)?;
                }
            }
            crate::cloning::topo::MaterialRecipe::ExactPcr {
                template_role,
                forward,
                reverse,
                tail,
                ..
            } => {
                writeln!(out, "Exact PCR material {} from {}: forward ordered oligo {} = {} (annealing {}; explicit 5prime tail {}); reverse ordered oligo {} = {} (annealing {}; explicit 5prime tail {}). Explicit subsequent 3prime tailing {tail:?}. Copied/synthesized strands do not inherit template modifications or establish empirical amplification.", index + 1, role_name(template_role), forward.name, forward.ordered_sequence(), forward.annealing.as_str(), forward.tail, reverse.name, reverse.ordered_sequence(), reverse.annealing.as_str(), reverse.tail).map_err(|_| Error::TooLarge)?;
            }
            crate::cloning::topo::MaterialRecipe::SavedGraph { origin, .. } => {
                let record =
                    crate::cloning::topo::graph_history::load_record(&origin.record_bytes)?;
                writeln!(out, "Use saved whole graph material {}. Retain every component and consumed activation. The following retained transcript is source history, not a new PCR, transfer or isolation.", index + 1).map_err(|_| Error::TooLarge)?;
                // Historical bindings have exact events but do not retain names.
                // Their ordinal is local to this saved source roster.
                for (source_index, _) in record.request.bindings.iter().enumerate() {
                    writeln!(out, "Retained saved source {}.", source_index + 1)
                        .map_err(|_| Error::TooLarge)?;
                }
                let roles = record
                    .request
                    .bindings
                    .iter()
                    .map(|binding| binding.role.as_str())
                    .collect::<Vec<_>>();
                topo_recipe_lines(out, &record.request.request, &[], plan, &roles, depth + 1)?;
            }
        }
    }
    for (index, step) in request.steps.iter().enumerate() {
        topo_declared_step_text(out, step, index, depth > 0)?;
    }
    let limits = &request.engine_limits;
    writeln!(out, "Physical limits: {} source bases, {} strands, {} pairing spans, {} steps, {} work cells, {} work bytes, {} output bases, {} report bytes.", limits.max_source_bases, limits.max_strands, limits.max_pair_spans, limits.max_steps, limits.max_work_cells, limits.max_work_bytes, limits.max_output_bases, limits.max_report_bytes).map_err(|_| Error::TooLarge)?;
    let options = &request.projection_options;
    let limits = &options.limits;
    writeln!(out, "Paired contour: require all requested steps {}; require known terminal chemistry {}. Limits: {} pairs, {} work cells, {} work bytes, {} mapping segments, {} report bytes.", options.require_all_requested_steps_applied, options.require_known_terminal_chemistry, limits.max_pairs, limits.max_work_cells, limits.max_work_bytes, limits.max_mapping_segments, limits.max_report_bytes).map_err(|_| Error::TooLarge)?;
    Ok(())
}

fn topo_declared_step_text(
    out: &mut TopoText,
    step: &crate::cloning::topo::physical::Step,
    index: usize,
    historical: bool,
) -> Result<(), Error> {
    use crate::cloning::topo::physical::{Step, processing::Action};
    use io::Write as _;
    if historical {
        writeln!(
            out,
            "Retained requested step {} in saved graph; provenance only, not a repeated reaction:",
            index + 1
        )
        .map_err(|_| Error::TooLarge)?;
    } else {
        writeln!(out, "New requested step {}:", index + 1).map_err(|_| Error::TooLarge)?;
    }
    match step {
        Step::Transfer(t) => writeln!(out, "Transfer activated donor {} to acceptor {}, {:?} geometry. Source calls are immutable; eligibility is checked at this chronological position.", topo_call(&t.donor), topo_call(&t.acceptor), t.geometry),
        Step::Process(Action::CleaveThreePrimeFlap { bond, displacement_step, profile, assumption }) => writeln!(out, "Explicit flap hydrolysis {:?}: {} to {}, supported by displacement at transcript step {}. Assumption: {}. Detached calls retain their new terminal chemistry and remain present.", profile, topo_call(&bond.upstream), topo_call(&bond.downstream), displacement_step + 1, assumption),
        Step::Process(Action::SealNick { selection, ligase_assumption }) => writeln!(out, "Seal {} (3prime side) to {} (5prime side). Ligase assumption: {}. Actual template continuity, 3prime hydroxyl and 5prime phosphate are required; no kinase, replacement activation or host repair is inferred.", topo_call(&selection.three), topo_call(&selection.five), ligase_assumption),
    }.map_err(|_| Error::TooLarge)?;
    Ok(())
}
fn topo_outcomes_text(
    out: &mut TopoText,
    physical: &crate::cloning::topo::physical::Report,
) -> Result<(), Error> {
    use crate::cloning::topo::physical::{StepEvidence, processing::ActionEvidence};
    use io::Write as _;
    for step in &physical.steps {
        match step {
            StepEvidence::Transfer(e) => {
                writeln!(out, "Execution step {} transfer: {:?}; {}. Actual donor {}, acceptor {}; geometry {:?}. Activation released {}.", e.step + 1, e.outcome, e.reason, topo_call(&e.donor_call), topo_call(&e.acceptor_call), e.transfer.geometry, e.released_activation.is_some()).map_err(|_| Error::TooLarge)?;
                for (label, pairs) in [("Removed", &e.removed_pairs), ("Added", &e.added_pairs)] {
                    for pair in pairs {
                        writeln!(
                            out,
                            "{label} pairing: {} with {}.",
                            topo_call(&pair.a),
                            topo_call(&pair.b)
                        )
                        .map_err(|_| Error::TooLarge)?;
                    }
                }
                if let Some(displacement) = &e.displacement {
                    writeln!(out, "Displacement {:?}; 5prime continuation {}; continuation pairing {}. Calls in actual 5prime-to-3prime order:", displacement.kind, topo_optional_call(displacement.five_prime_continuation.as_ref()), topo_optional_call(displacement.continuation_pair.as_ref())).map_err(|_| Error::TooLarge)?;
                    for call in &displacement.calls_five_to_three {
                        writeln!(out, "{}", topo_call(call)).map_err(|_| Error::TooLarge)?;
                    }
                }
            }
            StepEvidence::Process(ActionEvidence::FlapCleavage(e)) => {
                writeln!(out, "Execution step {} flap cleavage: {:?}; {}. Profile {:?}; displaced at step {}. New 3prime {}; new 5prime {}. Bond {} to {}; anchor template {}. Retained flap calls:", e.step + 1, e.outcome, e.reason, e.profile, e.displacement_step + 1, e.created_three_prime.as_ref().map(topo_three_prime).unwrap_or("not created"), e.created_five_prime.map(topo_five_prime).unwrap_or("not created"), topo_call(&e.bond.upstream), topo_call(&e.bond.downstream), topo_optional_call(e.anchor_template.as_ref())).map_err(|_| Error::TooLarge)?;
                for call in &e.flap_calls {
                    writeln!(out, "{}", topo_call(call)).map_err(|_| Error::TooLarge)?;
                }
            }
            StepEvidence::Process(ActionEvidence::NickSealing(e)) => {
                writeln!(out, "Execution step {} nick sealing: {:?}; {}. {} (3prime {}) to {} (5prime {}); opposite template calls {} and {}.", e.step + 1, e.outcome, e.reason, topo_call(&e.selection.three), topo_three_prime(&e.three_prime), topo_call(&e.selection.five), topo_five_prime(e.five_prime), topo_optional_call(e.template_three.as_ref()), topo_optional_call(e.template_five.as_ref())).map_err(|_| Error::TooLarge)?;
            }
        }
    }
    Ok(())
}

fn topo_step_text(
    sources: &[crate::planning::plan::TopoSource],
    request: &crate::cloning::topo::Request,
    selection: &crate::cloning::topo::Selection,
    policy: Option<&crate::cloning::topo::AcceptancePolicy>,
    plan: &DesignPlan,
    report: &verification::evidence::VerificationReport,
) -> Result<String, Error> {
    use io::Write as _;
    let mut out = TopoText(Vec::new());
    writeln!(out,"TOPO elementary strand-transfer reconstruction under explicitly declared preparation hypotheses. No supplier label or imported reference metadata proves activation, terminal chemistry, kit formulation or experimental success.").map_err(|_|Error::TooLarge)?;
    for (index, source) in sources.iter().enumerate() {
        let available = match &source.source {
            Source::Input(id) => plan.inputs.iter().any(|input| input.id == *id),
            Source::Step(step) => report.product(*step).is_some(),
        };
        writeln!(
            out,
            "Parent {}: {}; upstream reconstruction available {}.",
            index + 1,
            source_name(&source.source, plan),
            available
        )
        .map_err(|_| Error::TooLarge)?;
    }
    writeln!(out, "{}", topo_recipe_text(request, sources, plan)?).map_err(|_| Error::TooLarge)?;
    writeln!(out, "Explicit component/source-seed selection:").map_err(|_| Error::TooLarge)?;
    writeln!(
        out,
        "Component {}; reference seed {}.",
        selection.component + 1,
        topo_call(&selection.reference_seed)
    )
    .map_err(|_| Error::TooLarge)?;
    writeln!(out,"\nAll reciprocal components, open nicks, retained flaps/free strands and unreleased activations remain in the physical graph. A paired contour is not covalent closure or host repair. Kit conditions, quantities, enzyme recycling, mixture kinetics and laboratory efficacy are unspecified.").map_err(|_|Error::TooLarge)?;
    if let Some(policy) = policy {
        writeln!(out,"Final-only checked TOPO target policy: accept nicks {}; accept unknown terminal chemistry {}; accept unapplied steps {}; accept other components {}; allow circular-origin rotation {}; allow reverse-complement comparison {}.",policy.allow_nicks,policy.allow_unknown_terminal_chemistry,policy.allow_unapplied_steps,policy.allow_other_components,policy.allow_circular_rotation,policy.allow_reverse_complement).map_err(|_|Error::TooLarge)?;
        writeln!(out,"\nThe final step reconstructs the graph and checks the independent target afresh. Acceptance establishes consistency under these declared assumptions only; it does not repair termini/nicks/flaps, establish experimental confidence or authorize downstream generic chemical transformations. Fully specified graph DNA is required. Annotation correspondence and review evidence do not validate biological function.").map_err(|_|Error::TooLarge)?;
    } else {
        writeln!(out,"Preview-only TOPO operation: no physical-target acceptance policy is supplied; plan verification remains incomplete.").map_err(|_|Error::TooLarge)?;
    }
    out.finish()
}
fn topo_layout_text(
    out: &mut TopoText,
    preparation: &crate::cloning::topo::PreparationEvidence,
) -> Result<(), Error> {
    use io::Write as _;
    for layout in &preparation.layout {
        write!(
            out,
            "Material {} in {}: original strand slots map to current prepared strands",
            layout.material + 1,
            if layout.owner.is_some() {
                "saved graph"
            } else {
                "current input recipe"
            }
        )
        .map_err(|_| Error::TooLarge)?;
        for strand in &layout.source_strands {
            write!(out, " {}", strand + 1).map_err(|_| Error::TooLarge)?;
        }
        writeln!(
            out,
            ". {} retained source-role associations are preserved in the exact evidence.",
            layout.source_roles.len()
        )
        .map_err(|_| Error::TooLarge)?;
    }
    for (index, origin) in preparation.graph_origins.iter().enumerate() {
        writeln!(out, "Freshly replayed saved graph {}: prepared source strands {}–{}; retained prefix through step {}; inherited incompleteness {}. All source components remain present. {} activation labels retain their original correspondence.", index + 1, origin.strand_start + 1, origin.strand_end, origin.after_steps, origin.incomplete, origin.activation_unmap.len()).map_err(|_| Error::TooLarge)?;
        for (original, current) in origin.step_map.iter().enumerate() {
            writeln!(
                out,
                "Retained original step {} maps to current execution step {}.",
                original + 1,
                current + 1
            )
            .map_err(|_| Error::TooLarge)?;
        }
    }
    writeln!(out, "The first {} execution steps are retained source history, not new instructions; their individual actual outcomes remain below.", preparation.retained_steps.len()).map_err(|_| Error::TooLarge)?;
    Ok(())
}
fn topo_graph_text(
    out: &mut TopoText,
    product: &crate::cloning::topo::physical::ProductGraph,
) -> Result<(), Error> {
    use crate::cloning::topo::physical::ChainEnds;
    use io::Write as _;
    for (index, component) in product.components.iter().enumerate() {
        write!(
            out,
            "Component {}: {} paired nucleotides, {} unpaired; covalently closed {}. Chains:",
            index + 1,
            component.paired_nucleotides,
            component.unpaired_nucleotides,
            component.covalently_closed
        )
        .map_err(|_| Error::TooLarge)?;
        for chain in &component.chains {
            write!(out, " {}", chain + 1).map_err(|_| Error::TooLarge)?;
        }
        writeln!(out, ".").map_err(|_| Error::TooLarge)?;
    }
    for (index, chain) in product.chains.iter().enumerate() {
        writeln!(
            out,
            "Chemical chain {}: {} stored 5prime-to-3prime bases: {}.",
            index + 1,
            chain.sequence.len(),
            chain.sequence.as_str()
        )
        .map_err(|_| Error::TooLarge)?;
        match &chain.ends {
            ChainEnds::CovalentlyCircular => {
                writeln!(out, "Covalently circular; no external termini.")
            }
            ChainEnds::Linear {
                five_prime,
                three_prime,
            } => writeln!(
                out,
                "5prime {}; 3prime {}.",
                topo_five_prime(*five_prime),
                topo_three_prime(three_prime)
            ),
        }
        .map_err(|_| Error::TooLarge)?;
        for source in &chain.sources {
            writeln!(
                out,
                "Source strand {} bases {}–{} map to chain base {} onward in stored order.",
                source.source_strand + 1,
                source.start + 1,
                source.end,
                source.output_start + 1
            )
            .map_err(|_| Error::TooLarge)?;
        }
    }
    for nick in &product.nicks {
        writeln!(
            out,
            "Open nick: {} (3prime {}) to {} (5prime {}).",
            topo_call(&nick.three),
            topo_three_prime(&nick.three_prime),
            topo_call(&nick.five),
            topo_five_prime(nick.five_prime)
        )
        .map_err(|_| Error::TooLarge)?;
    }
    for run in &product.unpaired {
        write!(out, "Unpaired chain {} bases {}–{}; reaches 5prime end {}; reaches 3prime end {}. Displacing execution steps:", run.chain + 1, run.start + 1, run.end, run.terminal_five, run.terminal_three).map_err(|_| Error::TooLarge)?;
        for step in &run.displaced_by {
            write!(out, " {}", step + 1).map_err(|_| Error::TooLarge)?;
        }
        writeln!(out, ".").map_err(|_| Error::TooLarge)?;
    }
    writeln!(out, "{} activations explicitly consumed; their exact identities remain in the retained evidence and cannot be reused.", product.released_activations.len()).map_err(|_| Error::TooLarge)?;
    Ok(())
}
fn topo_contour_text(
    out: &mut TopoText,
    outcome: &crate::cloning::topo::physical::projection::Outcome,
) -> Result<(), Error> {
    use crate::cloning::topo::physical::projection::{Outcome, Withheld};
    use io::Write as _;
    match outcome {
        Outcome::Proven(view) => {
            writeln!(out, "Selected {:?} paired contour: top {} bases, actual bottom {} bases; known terminal chemistry {}; all requested steps applied {}. Origin {}; reference position {}.", view.topology, view.top.len(), view.bottom.len(), view.fully_known_terminal_chemistry, view.all_requested_steps_applied, topo_call(&view.origin), view.seed_reference_position + 1).map_err(|_| Error::TooLarge)?;
            if let Some(ends) = &view.ends {
                writeln!(
                    out,
                    "Left end: 5prime {}, 3prime {}; right end: 5prime {}, 3prime {}.",
                    topo_five_prime(ends.left.five_prime),
                    topo_three_prime(&ends.left.three_prime),
                    topo_five_prime(ends.right.five_prime),
                    topo_three_prime(&ends.right.three_prime)
                )
                .map_err(|_| Error::TooLarge)?;
            }
            for nick in &view.nicks {
                writeln!(out, "Contour {:?} nick at boundary {} (after {} reference bases): {} (3prime {}) to {} (5prime {}).", nick.strand, nick.boundary, nick.boundary, topo_call(&nick.three), topo_three_prime(&nick.three_prime), topo_call(&nick.five), topo_five_prime(nick.five_prime)).map_err(|_| Error::TooLarge)?;
            }
            for map in &view.source_maps {
                writeln!(out, "Reference from base {} for {} bases: top source strand {} from base {}, bottom source strand {} bases {}–{} read antiparallel.", map.reference_start + 1, map.length, map.top_strand + 1, map.top_start + 1, map.bottom_strand + 1, map.bottom_start + 1, map.bottom_start + map.length).map_err(|_| Error::TooLarge)?;
            }
        }
        Outcome::Withheld(reason) => {
            write!(out, "Paired contour withheld: ").map_err(|_| Error::TooLarge)?;
            match reason {
                Withheld::UnpairedNucleotides { count } => {
                    writeln!(out, "{count} unpaired nucleotides remain.")
                }
                Withheld::AmbiguousNucleotide { call } => {
                    writeln!(out, "ambiguous nucleotide at {}.", topo_call(call))
                }
                Withheld::RequestedStepsNotApplied => {
                    writeln!(out, "not every requested step applied.")
                }
                Withheld::SeedOutsideComponent => writeln!(
                    out,
                    "the declared reference seed is outside the selected component."
                ),
                Withheld::ConflictingContinuation {
                    call,
                    forward,
                    first,
                    second,
                } => writeln!(
                    out,
                    "conflicting {} continuation from {} to {} or {}.",
                    if *forward { "forward" } else { "reverse" },
                    topo_call(call),
                    topo_call(first),
                    topo_call(second)
                ),
                Withheld::BackboneCrossesPairedTracks { call, other } => writeln!(
                    out,
                    "backbone crosses paired tracks between {} and {}.",
                    topo_call(call),
                    topo_call(other)
                ),
                Withheld::NonInverseContinuation { call } => {
                    writeln!(out, "noninverse continuation at {}.", topo_call(call))
                }
                Withheld::NonAntiparallelCycle { call } => {
                    writeln!(out, "nonantiparallel cycle at {}.", topo_call(call))
                }
                Withheld::IncompleteContour {
                    covered_pairs,
                    component_pairs,
                } => writeln!(
                    out,
                    "{covered_pairs} of {component_pairs} component pairs are covered."
                ),
                Withheld::UnknownTerminalChemistry => {
                    writeln!(out, "terminal chemistry is unknown.")
                }
                Withheld::Budget {
                    kind,
                    required,
                    limit,
                } => writeln!(
                    out,
                    "{:?} limit exceeded ({required} required, {limit} allowed).",
                    kind
                ),
                Withheld::InconsistentGraph => writeln!(out, "the graph is inconsistent."),
            }
            .map_err(|_| Error::TooLarge)?;
            writeln!(out, "No replacement reference DNA or repair is fabricated.")
                .map_err(|_| Error::TooLarge)?;
        }
    }
    Ok(())
}

pub(crate) fn topo_evidence_text(product: &crate::cloning::topo::Product) -> Result<String, Error> {
    use io::Write as _;
    let mut out = TopoText(Vec::new());
    topo_layout_text(&mut out, &product.preparation)?;
    let physical = &product.projection.physical;
    writeln!(out, "Fresh TOPO evidence: work complete {}; all requested steps applied {}; unsupported/unknown {}; fully specified DNA {}.", physical.work_complete, physical.all_requested_steps_applied, physical.unsupported_or_unknown, physical.fully_specified_dna).map_err(|_| Error::TooLarge)?;
    for assumption in product
        .preparation
        .assumptions
        .iter()
        .chain(physical.assumptions.iter())
    {
        writeln!(out, "Preparation/model assumption: {assumption}").map_err(|_| Error::TooLarge)?;
    }
    writeln!(
        out,
        "Actual chronological outcomes, source-call pair changes, displacement and processing:"
    )
    .map_err(|_| Error::TooLarge)?;
    topo_outcomes_text(&mut out, physical)?;
    topo_graph_text(&mut out, &physical.product)?;
    topo_contour_text(&mut out, &product.projection.outcome)?;
    writeln!(out,"\nReference preview present: {}. This summary cannot restore physical authority from saved/imported producer metadata or establish experimental target acceptance.",product.reference.is_some()).map_err(|_|Error::TooLarge)?;
    out.finish()
}
fn topo_actions_step_text(
    sources: &[crate::planning::plan::TopoSource],
    request: &crate::cloning::topo::actions::Request,
    plan: &DesignPlan,
    report: &verification::evidence::VerificationReport,
) -> Result<String, Error> {
    use io::Write as _;
    let mut out = TopoText(Vec::new());
    writeln!(out,"TOPO chronological physical reconstruction: prepare declared source strands and replay retained history, then execute only the explicitly ordered transfer, flap-cleavage and nick-sealing steps. Flap cleavage uses the ideal duplex-anchored 3prime hydrolysis profile. This is not a named nuclease, kit protocol, host-repair model or efficacy guarantee.").map_err(|_|Error::TooLarge)?;
    for (index, source) in sources.iter().enumerate() {
        let available = match &source.source {
            Source::Input(id) => plan.inputs.iter().any(|input| input.id == *id),
            Source::Step(step) => report.product(*step).is_some(),
        };
        writeln!(
            out,
            "Parent {}: {}; upstream reconstruction available {}.",
            index + 1,
            source_name(&source.source, plan),
            available
        )
        .map_err(|_| Error::TooLarge)?;
    }
    writeln!(
        out,
        "{}",
        topo_recipe_text(&request.preparation, sources, plan)?
    )
    .map_err(|_| Error::TooLarge)?;
    writeln!(out,"Select actual component {}, reference seed source strand {} call {}. Require every requested step {}; require known terminal chemistry {}.",request.selection.component+1,request.selection.reference_seed.strand+1,request.selection.reference_seed.index+1,request.options.require_all_requested_steps_applied,request.options.require_known_terminal_chemistry).map_err(|_|Error::TooLarge)?;
    writeln!(out,"Every source call, detached chain, unpaired run, remaining nick and other component is retained. Contour selection is not physical isolation; cleavage is not target-driven trimming. The independent target is compared only after fresh plan reconstruction. Concentrations, reaction conditions, enzyme identity/activity and experimental success require laboratory review.").map_err(|_|Error::TooLarge)?;
    out.finish()
}
pub(crate) fn topo_actions_evidence_text(
    evidence: &crate::cloning::topo::actions::Report,
    plan: &DesignPlan,
    step_index: usize,
) -> Result<String, Error> {
    use io::Write as _;
    let mut out = TopoText(Vec::new());
    topo_layout_text(&mut out, &evidence.preparation)?;
    let physical = &evidence.projection.physical;
    let product = &physical.product;
    let retained = product.chains.iter().try_fold(0usize, |n, c| {
        n.checked_add(c.sequence.len()).ok_or(Error::TooLarge)
    })?;
    writeln!(out,"Fresh chronological graph evidence: {} original source calls; {} calls retained across all {} components, {} nicks, {} unpaired runs. Work complete {}; all requested steps applied {}; unsupported or unknown {}. No earlier phase report supplies material.",physical.source_bases,retained,product.components.len(),product.nicks.len(),product.unpaired.len(),physical.work_complete,physical.all_requested_steps_applied,physical.unsupported_or_unknown).map_err(|_|Error::TooLarge)?;
    topo_outcomes_text(&mut out, physical)?;
    topo_graph_text(&mut out, product)?;
    topo_contour_text(&mut out, &evidence.projection.outcome)?;
    writeln!(out,"Faithful duplex available {}; tracked bridge {}; source-derived reference {}. A faithful bridge does not prove biological function, isolation or laboratory success.",evidence.duplex.is_some(),evidence.tracked.is_some(),evidence.product.is_some()).map_err(|_|Error::TooLarge)?;
    if let Some(annotations) = &evidence.annotations {
        for source in &annotations.sources {
            writeln!(out,"Annotation source {}: {} projected, {} outside selected contour, {} unmapped originals; projection supported {}. Disrupted and PCR-derived features require review.",annotation_source_name(&source.role, plan, step_index),source.projected,source.dropped,source.unmapped.len(),source.projection_supported).map_err(|_|Error::TooLarge)?;
        }
    }
    for assumption in evidence
        .preparation
        .assumptions
        .iter()
        .chain(&physical.assumptions)
    {
        writeln!(out, "Preparation/model assumption: {assumption}").map_err(|_| Error::TooLarge)?;
    }
    for note in &evidence.bridge_notes {
        writeln!(out, "Bridge limitation: {note}").map_err(|_| Error::TooLarge)?;
    }
    writeln!(
        out,
        "Detailed transfer, cut, sealing and source maps remain in the cloning-run report."
    )
    .map_err(|_| Error::TooLarge)?;
    out.finish()
}
// A single typed human step transcript is shared by HTML and PDF. Exact
// internal provenance remains on the plan and retained machine evidence.
pub(crate) fn step_text(
    step: &Operation,
    plan: &DesignPlan,
    report: &verification::evidence::VerificationReport,
    index: usize,
) -> Result<String, Error> {
    Ok(match step {
        Operation::ResectThreePrime { source, cuts } => format!(
            "Explicit3′→5′ shortening of {}: bottom3′ left {} nt, top3′ right {} nt. Original5′ groups and surviving source modifications remain; no unblocking, synthesis, ligation or host repair. The actual bottom5′ extension remains physical even beyond the displayed top reference.",
            source_name(source, plan),
            cuts.left,
            cuts.right
        ),
        Operation::HomologyAnnealing {
            fragments,
            options,
            policy,
        } => format!(
            "Generic3′ processing/exposed5′tail annealing of {} with {:?} advisory guidance. Explicit overlaps {:?}, cuts {:?}, topology {:?}, minimum paired {} bases, comparison/candidate bounds {}/{}. Planned next step: {} (documentary only; no transformation or host repair is simulated). Advisory repeated-overlap scan {}; comparison bound {}; occurrence bound {}. Every joining strand remains separate at a nick or gap: no cellular rescue, filling, sealing or reusable assembled material is inferred.",
            fragments
                .iter()
                .map(|fragment| format!(
                    "{} ({})",
                    source_name(&fragment.source, plan),
                    if fragment.reverse {
                        "reverse complement"
                    } else {
                        "forward"
                    }
                ))
                .collect::<Vec<_>>()
                .join(" -> "),
            options.method,
            policy.overlaps,
            policy.cuts,
            policy.topology,
            policy.min_paired_bases,
            policy.max_comparisons,
            policy.max_candidates,
            policy
                .planned_rescue
                .as_ref()
                .map(|r| r.label())
                .unwrap_or("none declared"),
            options.scan_repeated_overlaps,
            options.max_comparisons,
            options.max_occurrences
        ),
        Operation::HomologyAssembly {
            fragments,
            options,
            policy,
        } => format!(
            "Physical homology assembly of {}. Explicit source-strand resection, complementary synthesis and sealing under policy {}. {:?} sequence guidance (repeated-overlap scan {}; comparison bound {}; occurrence bound {}) remains advisory; this model does not establish reagent activity, experimental completion or mixture uniqueness.",
            fragments
                .iter()
                .map(|fragment| format!(
                    "{} ({})",
                    source_name(&fragment.source, plan),
                    if fragment.reverse {
                        "reverse complement"
                    } else {
                        "forward"
                    }
                ))
                .collect::<Vec<_>>()
                .join(" -> "),
            format!(
                "overlaps {:?} bp; {:?} topology; resection {:?}; outer ends {:?}; minimum paired {} bases; at most {} comparisons and {} candidates",
                policy.overlaps,
                policy.topology,
                policy.resection,
                policy.outer_end_policy,
                policy.min_paired_bases,
                policy.max_comparisons,
                policy.max_candidates
            ),
            options.method,
            options.scan_repeated_overlaps,
            options.max_comparisons,
            options.max_occurrences
        ),
        Operation::OverlapExtension {
            left,
            right,
            options,
        } => format!(
            "Denature overlapping duplexes {} ({}) and {} ({}), reanneal left top/right bottom over {} bp, and extend both paired 3prime ends. Minimum terminal pairing {} bp. Retained strands preserve positional modifications; complementary synthesis is assumed unmodified. The selected geometry does not establish isolation, amplification efficiency or experimental success.",
            source_name(&left.source, plan),
            if left.reverse {
                "reverse complement"
            } else {
                "forward"
            },
            source_name(&right.source, plan),
            if right.reverse {
                "reverse complement"
            } else {
                "forward"
            },
            options.overlap,
            options.min_paired_bases
        ),
        Operation::ReconstructRunProduct { template, origin } => format!(
            "Reconstruct already-prepared saved material {} from originating step {}. Original independent target {}. Replay uses the retained origin plan unchanged, including its separate target and source declarations. Historical status and imported strand summaries do not grant chemical authority. This is material reuse, not a new execution of historical laboratory reactions, isolation or a supplier guarantee; all origin assumptions and incomplete findings remain applicable.",
            source_name(template, plan),
            display_number(origin.selection.step_index),
            origin.target.name
        ),
        Operation::ReconstructMaterial { template, .. } => format!(
            "Retrieve saved material {} by replaying its original source and typed native recipe. Retain actual strands, termini, modifications and inherited limitations. This is material retrieval, not a new laboratory reaction, invented target check or evidence of isolation.",
            source_name(template, plan)
        ),
        Operation::DeclareSourceTermini {
            template,
            left,
            right,
        } => format!(
            "Declare original intact linear duplex termini for {}: left 5prime {:?} / 3prime {:?}; right 5prime {:?} / 3prime {:?}. These are explicit source-material assumptions, not measured chemistry, imported proof, synthesis or repair of a physical intermediate.",
            source_name(template, plan),
            left.five_prime,
            left.three_prime,
            right.five_prime,
            right.three_prime
        ),
        Operation::Topo {
            sources,
            request,
            selection,
        } => topo_step_text(sources, request, selection, None, plan, &report)?,
        Operation::CheckedTopo {
            sources,
            request,
            selection,
            policy,
        } => topo_step_text(sources, request, selection, Some(policy), plan, &report)?,
        Operation::TopoActions { sources, request } => {
            topo_actions_step_text(sources, request, plan, &report)?
        }
        Operation::PhysicalRecombine { sources, request } => format!(
            "Completed lambda-derived BP/LR exchange of {} under the explicit active-substrate hypothesis, model {}. Select declared candidate {}, reciprocal component {}. All reciprocal components and actual inherited strands are reconstructed. This does not establish activity, isolation, host repair or experimental success.",
            sources
                .iter()
                .enumerate()
                .map(|(index, source)| format!(
                    "parent {}: {}",
                    index + 1,
                    source_name(&source.source, plan)
                ))
                .collect::<Vec<_>>()
                .join(", "),
            request.hypothesis.model_version,
            display_number(request.selection.candidate_id),
            display_number(request.selection.component_id),
        ),
        Operation::MultiSiteRecombineReference {
            sources,
            request,
            selection,
        } => format!(
            "Multi-parent {:?} reference exchange of {}. Declared full-context profile {} / {}; specificities {:?}. Candidate {}, component {}. All reciprocal components retained. Reference sequence agreement establishes neither physical chemistry nor kit success.",
            request.reaction.reaction,
            sources
                .iter()
                .enumerate()
                .map(|(index, source)| format!(
                    "parent {}: {}",
                    index + 1,
                    source_name(&source.source, plan)
                ))
                .collect::<Vec<_>>()
                .join(", "),
            request.reaction.profile.id,
            request.reaction.profile.edition,
            request.reaction.specificities,
            selection.candidate_id + 1,
            selection.component_id + 1
        ),
        Operation::RecombineReference {
            sources,
            request,
            selection,
        } => format!(
            "Reference-only {:?} exchange of {} and {}. Profile {} / {}. Select candidate {}, component {}. Limits: {} input bases, {} comparisons, {} sites, {} combinations, {} candidates, {} components per candidate, {} product bases, {} report bytes. Annotation limits: {} work units, {} copied bytes, {} features, {} report bytes. All reciprocal components are reconstructed; reference agreement establishes neither physical chemistry, repair, efficacy nor experimental selection.",
            request.reaction,
            source_name(&sources[0], plan),
            source_name(&sources[1], plan),
            request.profile.profile.id,
            request.profile.profile.edition,
            selection.candidate_id + 1,
            selection.component_id + 1,
            request.limits.max_input_bases,
            request.limits.max_comparisons,
            request.limits.max_sites,
            request.limits.max_combinations,
            request.limits.max_candidates,
            request.limits.max_components_per_candidate,
            request.limits.max_product_bases,
            request.limits.max_report_bytes,
            request.annotation_limits.max_work,
            request.annotation_limits.max_copy_bytes,
            request.annotation_limits.max_features,
            request.annotation_limits.max_report_bytes
        ),
        Operation::DeclareSourceModifications {
            template,
            assumptions,
        } => format!(
            "Declare source-generation modification assumptions for {}: Dam {:?}, Dcm {:?}, CpG {:?}. Documentary host: {}. This is an explicit three-mechanism generation model; it is not measured methylation or an imported physical-state claim.",
            source_name(template, plan),
            assumptions.dam,
            assumptions.dcm,
            assumptions.cpg,
            assumptions
                .host
                .as_ref()
                .map(|host| host.preset.name.as_str())
                .unwrap_or("unspecified")
        ),
        Operation::StagedDigest { template, request } => format!(
            "Digest {} in {} stage(s): {}. {}",
            source_name(template, plan),
            request.stages.len(),
            request
                .stages
                .iter()
                .enumerate()
                .map(|(index, stage)| format!(
                    "stage {}: {}",
                    index + 1,
                    stage
                        .selection
                        .enzymes
                        .iter()
                        .map(|enzyme| enzyme.enzyme.name.as_str())
                        .collect::<Vec<_>>()
                        .join(" + ")
                ))
                .collect::<Vec<_>>()
                .join("; "),
            if request.selected_path.is_empty() {
                "Review the resulting fragments and choose the intended product.".to_string()
            } else {
                format!(
                    "Intended fragment path: {}.",
                    request
                        .selected_path
                        .iter()
                        .map(|index| display_number(*index))
                        .collect::<Vec<_>>()
                        .join(" → ")
                )
            }
        ),
        Operation::CheckedDigest {
            template,
            selection,
            options,
            fragment_index,
            ..
        } => format!(
            "Checked digest of {} with {}; select fragment {} in top-reference cut order. Catalog edition {} and limits {} are pinned; unknown/impaired effects withhold products. No enzyme conditions or reaction completion are inferred.",
            source_name(template, plan),
            selection
                .enzymes
                .iter()
                .map(|e| e.enzyme.name.as_str())
                .collect::<Vec<_>>()
                .join(", "),
            display_number(*fragment_index),
            selection.catalog_edition,
            format!(
                "{} comparisons, {} sites, {} fragments, {} report bytes",
                options.max_comparisons,
                options.max_sites,
                options.max_fragments,
                options.max_report_bytes
            )
        ),
        Operation::PcrWithMismatches {
            template,
            forward,
            reverse,
            options,
        } => format!(
            "Intentional-mismatch PCR of {}. Oligos 5′→3′: {} (annealing {}; tail {}), {} (annealing {}; tail {}). Recorded binding/search policy: {}. Primer-derived changes are reconstructed; empirical amplification is not established.",
            source_name(template, plan),
            forward.ordered_sequence(),
            forward.annealing.as_str(),
            forward.tail,
            reverse.ordered_sequence(),
            reverse.annealing.as_str(),
            reverse.tail,
            format!(
                "at most {} mismatches, {} exact 3prime bases required, {} binding hits, {} binding work units; {} pair checks, {} products, {} product bases",
                options.binding.max_mismatches,
                options.binding.min_three_prime_exact,
                options.binding.max_hits,
                options.binding.max_work,
                options.max_pair_checks,
                options.max_products,
                options.max_product_bases
            )
        ),
        Operation::SelectedGoldenGate {
            templates,
            options,
            candidate_index,
            ..
        } => format!(
            "Key-bound Golden Gate with {:?}; inputs {}. Explicit candidate {}. Fresh native enumeration must match both declared sequence keys under policy {}. Finite one-copy search does not establish exhaustive reaction-mixture uniqueness; conditions and quantities are not specified by the molecular model.",
            options.enzyme,
            templates
                .iter()
                .map(|source| source_name(source, plan))
                .collect::<Vec<_>>()
                .join(", "),
            display_number(*candidate_index),
            format!(
                "{} product; both orientations {}; {}–{} fragments, at most {} products and {} states",
                if options.circular {
                    "circular"
                } else {
                    "linear"
                },
                options.both_orientations,
                options.min_fragments,
                options.max_fragments,
                options.max_products,
                options.max_states
            )
        ),
        Operation::GoldenGate {
            templates,
            options,
            candidate_index,
        } => format!(
            "Golden Gate with {:?}; inputs {}. Explicit candidate {} under search policy {}. Complete cleavage, orientation, cohesive ends and recognition-site removal are checked. One-copy fragment search does not establish exhaustive mixture uniqueness; reaction conditions and quantities are not specified by the molecular model.",
            options.enzyme,
            templates
                .iter()
                .map(|source| source_name(source, plan))
                .collect::<Vec<_>>()
                .join(", "),
            display_number(*candidate_index),
            format!(
                "{} product; both orientations {}; {}–{} fragments, at most {} products and {} states",
                if options.circular {
                    "circular"
                } else {
                    "linear"
                },
                options.both_orientations,
                options.min_fragments,
                options.max_fragments,
                options.max_products,
                options.max_states
            )
        ),
        Operation::Pcr {
            template,
            forward,
            reverse,
            template_strand,
            ..
        } => format!(
            "PCR of {} using the actual {:?} template frame. Primers 5′→3′:\n{}: {} (annealing {}; 5′ tail {})\n{}: {} (annealing {}; 5′ tail {}).\nThe molecular model does not specify reaction conditions, enzyme choice or quantities.",
            source_name(template, plan),
            template_strand,
            forward.name,
            forward.ordered_sequence(),
            forward.annealing.as_str(),
            forward.tail,
            reverse.name,
            reverse.ordered_sequence(),
            reverse.annealing.as_str(),
            reverse.tail
        ),
        Operation::CatalogDigest {
            template,
            selection,
            fragment_index,
            ..
        } => format!(
            "Catalog-pinned complete digest of {}. Enzymes: {}. Exact identities and cleavage geometry remain bound to the selected catalogue records. Select fragment {} in top-reference cut ordering. The embedded catalog pin is checked; complete cleavage/conditions remain assumptions. Supplier documentary observations do not prove methylation compatibility, reaction kinetics or experimental completion.",
            source_name(template, plan),
            selection
                .enzymes
                .iter()
                .map(|entry| entry.enzyme.name.as_str())
                .collect::<Vec<_>>()
                .join(", "),
            display_number(*fragment_index)
        ),
        Operation::Digest {
            template,
            enzymes,
            fragment_index,
        } => format!(
            "Complete restriction digest of {} with {}. Select fragment {} in ascending top-reference cut order. Cleavage assumes compatible conditions and no blocking methylation.",
            source_name(template, plan),
            enzymes.join(", "),
            display_number(*fragment_index)
        ),
        Operation::TreatEnds {
            template,
            treatment,
        } => format!(
            "Terminal {treatment:?} treatment of {}. Internal nick repair is not assumed; reaction conditions and quantities are not specified by the molecular model.",
            source_name(template, plan)
        ),
        Operation::Tail3Prime { template, base } => format!(
            "Append one {} nucleotide to BOTH strand3′ ends of {}. Requires reconstructed blunt linear DNA and accessible3′-OH. Retain5′ chemistry and internal nicks. No template ancestry, enzyme kinetics or commercial kit activity is inferred.",
            base.as_str(),
            source_name(template, plan)
        ),
        Operation::ProfiledOverlap {
            fragments,
            overlaps,
            circular,
            options,
        } => format!(
            "{:?} profiled ordered overlap assembly: {}. Homology lengths {:?}bp; {} product. Explicit orientations are checked. Vendor recommendations are advisory; reagent compatibility, completion and uniqueness remain unestablished. Options {}.",
            options.method,
            fragments
                .iter()
                .map(|f| format!(
                    "{} ({})",
                    source_name(&f.source, plan),
                    if f.reverse {
                        "reverse complement"
                    } else {
                        "forward"
                    }
                ))
                .collect::<Vec<_>>()
                .join(" -> "),
            overlaps,
            if *circular { "circular" } else { "linear" },
            format!(
                "scan repeated overlaps {}; at most {} comparisons and {} occurrences",
                options.scan_repeated_overlaps, options.max_comparisons, options.max_occurrences
            )
        ),
        Operation::RepairEnds { template, method } => format!(
            "End repair {method:?} of {}. Reconstruct explicit 3′ fill-in/exonuclease changes. Five-prime chemistry and internal nicks remain unchanged; conditions, reagents and empirical success are not established.",
            source_name(template, plan)
        ),
        Operation::AnnealOligos {
            top,
            bottom,
            options,
            candidate_index,
        } => format!(
            "Anneal declared 5′→3′ ssDNA inputs {} and {}.\nTop ordered oligo 5′→3′: {} (5′ {:?}; 3′ {:?}).\nBottom ordered oligo 5′→3′: {} (5′ {:?}; 3′ {:?}).\nSelect candidate {} under policy {}. Exact antiparallel pairing and placement alternatives are reconstructed. Terminal chemistry is an explicit assumption; annealing performs no ligation or implicit phosphorylation.",
            source_name(top, plan),
            source_name(bottom, plan),
            verification::output::protocol_oligo_sequence(plan, &report, top, index)
                .unwrap_or("Unresolved or unsupported bound oligo sequence"),
            options.top_chemistry.five_prime,
            options.top_chemistry.three_prime,
            verification::output::protocol_oligo_sequence(plan, &report, bottom, index)
                .unwrap_or("Unresolved or unsupported bound oligo sequence"),
            options.bottom_chemistry.five_prime,
            options.bottom_chemistry.three_prime,
            display_number(*candidate_index),
            format!(
                "minimum {} paired bases; at most {} comparisons and {} candidates",
                options.min_paired_bases, options.max_comparisons, options.max_candidates
            )
        ),
        Operation::Ligate {
            fragments,
            circular,
            allow_nicked,
            options,
        } => format!(
            "Ordered intended ligation plus bounded alternative enumeration: {}. {} topology; nicks allowed {}. Exactly one copy of every declared fragment. Up to {} operands are enumerated with at most {} paths, {} retained products, {} product bases, {} report bytes and {} work units. Intended material remains distinct from alternatives; no product isolation, probabilities or experimental success is inferred.",
            fragments
                .iter()
                .map(|f| format!(
                    "{} ({})",
                    source_name(&f.source, plan),
                    if f.reverse { "reverse" } else { "forward" }
                ))
                .collect::<Vec<_>>()
                .join(", "),
            if *circular { "circular" } else { "linear" },
            allow_nicked,
            options.max_enumeration_fragments,
            options.max_path_checks,
            options.max_products,
            options.max_total_product_bases,
            options.max_report_bytes,
            options.max_work
        ),
        Operation::Overlap {
            fragments,
            overlaps,
            circular,
        } => format!(
            "Ordered overlap assembly: {}. Junction overlaps {overlaps:?} bp; {} product. Reagent conditions and quantities are not specified by the molecular model.",
            fragments
                .iter()
                .map(|source| source_name(source, plan))
                .collect::<Vec<_>>()
                .join(", "),
            if *circular { "circular" } else { "linear" }
        ),
    })
}

fn status_text(status: Status) -> &'static str {
    match status {
        Status::Invalid => "DRAFT - INVALID: do not use as a validated protocol",
        Status::Incomplete => "DRAFT - INCOMPLETE: scientific checks are unresolved",
        Status::ConsistentUnderAssumptions => {
            "Consistent under assumptions - laboratory review required"
        }
    }
}

struct EmbeddedEvidence {
    name: String,
    mime: &'static [u8],
    bytes: Vec<u8>,
}
struct EvidenceBytes {
    bytes: Vec<u8>,
    limit: usize,
}
impl io::Write for EvidenceBytes {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        if self
            .bytes
            .len()
            .checked_add(b.len())
            .is_none_or(|n| n > self.limit)
        {
            return Err(io::Error::other("PDF evidence attachment bound"));
        }
        self.bytes
            .try_reserve(b.len())
            .map_err(|_| io::Error::other("PDF attachment allocation"))?;
        self.bytes.extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
fn ligation_pdf_limit(e: Error) -> Error {
    if matches!(e, Error::TooLarge) {
        Error::Unsupported("Ligation alternatives exceed the bounded PDF text, page or file size. No partial protocol was produced; export the full reconstruction evidence instead.".into())
    } else {
        e
    }
}
fn ligation_path(
    path: &[crate::cloning::ligation::outcomes::Placement],
    evidence: &verification::evidence::LigationOutcomeEvidence,
    plan: &DesignPlan,
) -> String {
    path.iter()
        .map(|p| {
            format!(
                "{} ({})",
                evidence
                    .bindings
                    .iter()
                    .find(|binding| binding.key == p.key)
                    .map(|binding| source_name(&binding.source, plan))
                    .unwrap_or_else(|| "saved material".into()),
                if p.reverse { "reverse" } else { "forward" }
            )
        })
        .collect::<Vec<_>>()
        .join(" -> ")
}
fn ligation_evidence_text(
    plan: &DesignPlan,
    e: &verification::evidence::LigationOutcomeEvidence,
) -> Result<String, Error> {
    use io::Write as _;
    e.validate_documentary()?;
    let r = &e.report;
    let mut out = TopoText(Vec::new());
    writeln!(out,"LIGATION INTENDED PATH AND ALTERNATIVES. Exactly one copy of every declared fragment, declared {:?} topology and explicit nick policy only. No partial assemblies, additional copy numbers, vector-only/self-ligation, multimers, concentrations, kinetics, yields or isolation. Alternatives do not establish target success. No probabilities are assigned.",r.intended.topology).map_err(|_|Error::TooLarge)?;
    writeln!(out,"Scope: {} source fragments; enumeration fragment limit {}; checked paths {}; incompatible {}; unresolved {}; withheld products {}; enumeration complete {}; exhaustive within this scope only {}. Limits {:?}. Retained bases {}; work {}.",r.sources.len(),r.request.options.max_enumeration_fragments,r.paths_checked,r.incompatible_paths,r.unresolved_paths,r.withheld_products,r.enumeration_complete,r.exhaustive_within_scope,r.limits,r.retained_product_bases,r.work).map_err(|_|Error::TooLarge)?;
    writeln!(out,"Request limits: paths {}, products {}, product bases {}, report bytes {}, work {}. Alternative product sequences are attached as FASTA; their topology, ends, nicks and modification state are described below.",r.request.options.max_path_checks,r.request.options.max_products,r.request.options.max_total_product_bases,r.request.options.max_report_bytes,r.request.options.max_work).map_err(|_|Error::TooLarge)?;
    for (index, b) in e.bindings.iter().enumerate() {
        writeln!(
            out,
            "Operand {}: {}.",
            index + 1,
            source_name(&b.source, plan)
        )
        .map_err(|_| Error::TooLarge)?;
    }
    for (i, p) in std::iter::once(&r.intended)
        .chain(&r.alternatives)
        .enumerate()
    {
        let label = if i == 0 {
            "Intended path".into()
        } else {
            format!("Alternative {i}")
        };
        writeln!(
            out,
            "{label}: {}. {:?}; {} reference bases. {}",
            ligation_path(&p.path, e, plan),
            p.topology,
            p.sequence.len(),
            p.duplex.summary()?.describe()
        )
        .map_err(|_| Error::TooLarge)?;
        write!(out,"Actual modifications: known modified {}, unknown eligible {}, known unmodified {}. Generation provenance: ",p.modifications.known_modified,p.modifications.unknown_eligible,p.modifications.known_unmodified).map_err(|_|Error::TooLarge)?;
        for (index, generation) in p.modifications.generation.iter().enumerate() {
            write!(
                out,
                "source {}: host {}; Dam {:?}, Dcm {:?}, CpG {:?}; ",
                index + 1,
                generation
                    .assumptions
                    .host
                    .as_ref()
                    .map(|host| host.preset.name.as_str())
                    .unwrap_or("unspecified"),
                generation.assumptions.dam,
                generation.assumptions.dcm,
                generation.assumptions.cpg
            )
            .map_err(|_| Error::TooLarge)?;
        }
        writeln!(out, ".").map_err(|_| Error::TooLarge)?;
        writeln!(
            out,
            "Top strand 5prime to 3prime: {}
Bottom strand 5prime to 3prime: {}",
            p.duplex.top.as_str(),
            p.duplex.bottom.as_str()
        )
        .map_err(|_| Error::TooLarge)?;
    }
    for x in &r.unresolved_examples {
        writeln!(
            out,
            "Unresolved path {}: {}",
            ligation_path(&x.path, e, plan),
            x.reason
        )
        .map_err(|_| Error::TooLarge)?;
    }
    writeln!(out,"Unresolved examples retained {} of {}; examples truncated {}. Unresolved paths and withheld products are not absent alternatives.",r.unresolved_examples.len(),r.unresolved_paths,r.unresolved_examples_truncated).map_err(|_|Error::TooLarge)?;
    for w in &r.warnings {
        writeln!(out, "Scope note: {w}").map_err(|_| Error::TooLarge)?;
    }
    out.finish()
}

#[derive(Clone, Copy)]
pub(crate) enum DocumentaryKind {
    ControlConstructs,
    EditingSequence,
    SequenceComparison,
    PlateLayout,
    ReactionQuantities,
}
impl DocumentaryKind {
    fn header(self) -> &'static str {
        match self {
            Self::ControlConstructs => "COLLAGENE 2 / REQUESTED CONTROL REFERENCES",
            Self::EditingSequence => "COLLAGENE 2 / EDITING SEQUENCE DESIGN",
            Self::SequenceComparison => "COLLAGENE 2 / SEQUENCE COMPARISON",
            Self::PlateLayout => "COLLAGENE 2 / PLATE LAYOUT",
            Self::ReactionQuantities => "COLLAGENE 2 / REACTION QUANTITIES",
        }
    }
    fn producer(self) -> &'static str {
        match self {
            Self::ControlConstructs => "Collagene embedded Rust control reference exporter",
            Self::EditingSequence => "Collagene embedded Rust editing sequence exporter",
            Self::SequenceComparison => "Collagene embedded Rust comparison exporter",
            Self::PlateLayout => "Collagene embedded Rust plate layout exporter",
            Self::ReactionQuantities => "Collagene embedded Rust reaction quantity exporter",
        }
    }
}
struct Layout {
    face: Face<'static>,
    pages: Vec<Content>,
    current: Content,
    y: f32,
    glyphs: BTreeMap<char, u16>,
    escaped: BTreeSet<char>,
    text_bytes: usize,
    status: Status,
    review_label: Option<String>,
    review_kind: Option<DocumentaryKind>,
    attachments: Vec<EmbeddedEvidence>,
}
impl Layout {
    fn new(status: Status) -> Result<Self, Error> {
        Self::with_review_label(status, None, None)
    }
    fn with_review_label(
        status: Status,
        review_label: Option<String>,
        review_kind: Option<DocumentaryKind>,
    ) -> Result<Self, Error> {
        if review_label.is_some() != review_kind.is_some() {
            return Err(Error::Format("documentary PDF kind/label missing".into()));
        }
        let mut layout = Self {
            face: Face::parse(FONT, 0)
                .map_err(|_| Error::Format("bundled PDF font is invalid".into()))?,
            pages: vec![],
            current: Content::new(),
            y: TOP,
            glyphs: BTreeMap::new(),
            escaped: BTreeSet::new(),
            text_bytes: 0,
            status,
            review_label,
            review_kind,
            attachments: vec![],
        };
        layout.header()?;
        Ok(layout)
    }
    fn golden_gate_attachment(
        &mut self,
        step: usize,
        evidence: &crate::cloning::golden_gate::protocol::Evidence,
    ) -> Result<(), Error> {
        evidence.validate_documentary()?;
        let used = self
            .attachments
            .iter()
            .try_fold(0usize, |n, attachment| {
                n.checked_add(attachment.bytes.len())
            })
            .ok_or(Error::TooLarge)?;
        let limit = MAX_PDF_BYTES
            .checked_sub(FONT.len() + used)
            .ok_or(Error::TooLarge)?;
        let mut json = EvidenceBytes {
            bytes: Vec::new(),
            limit,
        };
        serde_json::to_writer(&mut json, evidence).map_err(|_| Error::TooLarge)?;
        self.attachments.push(EmbeddedEvidence {
            name: format!("golden-gate-step-{:04}.json", step + 1),
            mime: b"application/json",
            bytes: json.bytes,
        });
        Ok(())
    }
    fn text_attachment(&mut self, name: String, text: String) -> Result<(), Error> {
        let used = self
            .attachments
            .iter()
            .try_fold(FONT.len(), |used, attachment| {
                used.checked_add(attachment.bytes.len())
            })
            .ok_or(Error::TooLarge)?;
        if text.len() > MAX_PDF_BYTES.saturating_sub(used) {
            return Err(Error::TooLarge);
        }
        self.attachments.push(EmbeddedEvidence {
            name,
            mime: b"text/plain",
            bytes: text.into_bytes(),
        });
        Ok(())
    }
    fn ligation_attachments(
        &mut self,
        step: usize,
        e: &verification::evidence::LigationOutcomeEvidence,
    ) -> Result<(), Error> {
        use io::Write as _;
        let used = self
            .attachments
            .iter()
            .try_fold(0usize, |n, a| n.checked_add(a.bytes.len()))
            .ok_or(Error::TooLarge)?;
        let limit = MAX_PDF_BYTES
            .checked_sub(FONT.len() + used)
            .ok_or(Error::TooLarge)?;
        let mut json = EvidenceBytes {
            bytes: vec![],
            limit,
        };
        serde_json::to_writer(&mut json, e).map_err(|_| Error::TooLarge)?;
        let mut fasta = EvidenceBytes {
            bytes: vec![],
            limit: limit.checked_sub(json.bytes.len()).ok_or(Error::TooLarge)?,
        };
        for (i, p) in std::iter::once(&e.report.intended)
            .chain(&e.report.alternatives)
            .enumerate()
        {
            for (strand, sequence) in [("top", &p.duplex.top), ("bottom", &p.duplex.bottom)] {
                writeln!(
                    fasta,
                    ">step_{}_{}_{}_{} topology={:?} strand_5prime_to_3prime bottom_start={}",
                    step + 1,
                    if i == 0 { "intended" } else { "alternative" },
                    i,
                    strand,
                    p.topology,
                    p.duplex.bottom_start
                )
                .map_err(|_| Error::TooLarge)?;
                for bases in sequence.as_str().as_bytes().chunks(80) {
                    fasta.write_all(bases).map_err(|_| Error::TooLarge)?;
                    fasta.write_all(b"\n").map_err(|_| Error::TooLarge)?;
                }
            }
        }
        self.attachments.push(EmbeddedEvidence {
            name: format!("ligation-step-{:04}.json", step + 1),
            mime: b"application/json",
            bytes: json.bytes,
        });
        self.attachments.push(EmbeddedEvidence {
            name: format!("ligation-step-{:04}.fasta", step + 1),
            mime: b"text/plain",
            bytes: fasta.bytes,
        });
        Ok(())
    }
    fn header(&mut self) -> Result<(), Error> {
        if let Some(label) = self.review_label.clone() {
            self.text_at(MARGIN, 790.0, &label, 10.0, INK)?;
            self.text_at(
                MARGIN,
                822.0,
                self.review_kind
                    .ok_or_else(|| Error::Format("documentary PDF kind missing".into()))?
                    .header(),
                9.0,
                GREEN,
            )?;
            return Ok(());
        }
        let draft = self.status != Status::ConsistentUnderAssumptions;
        let color = if draft { RED } else { GREEN };
        self.current
            .set_fill_rgb(0.95, 0.97, 0.95)
            .rect(MARGIN, 779.0, TEXT_WIDTH, 30.0)
            .fill_nonzero();
        self.text_at(MARGIN + 8.0, 790.0, status_text(self.status), 10.0, color)?;
        self.text_at(MARGIN, 822.0, "COLLAGENE 2 / CLONING PROTOCOL", 9.0, GREEN)?;
        Ok(())
    }
    fn next_page(&mut self) -> Result<(), Error> {
        if self.pages.len() + 1 >= MAX_PDF_PAGES {
            return Err(Error::TooLarge);
        }
        self.pages
            .push(std::mem::replace(&mut self.current, Content::new()));
        self.y = TOP;
        self.header()
    }
    fn ensure(&mut self, height: f32) -> Result<(), Error> {
        if self.y - height < BOTTOM {
            self.next_page()?;
        }
        Ok(())
    }
    fn width(&self, text: &str, size: f32) -> f32 {
        text.chars()
            .map(|c| {
                self.face
                    .glyph_index(c)
                    .and_then(|g| self.face.glyph_hor_advance(g))
                    .unwrap_or(0) as f32
            })
            .sum::<f32>()
            * size
            / self.face.units_per_em() as f32
    }
    fn normalize(&mut self, text: &str) -> Result<String, Error> {
        self.text_bytes = self
            .text_bytes
            .checked_add(text.len())
            .filter(|n| *n <= MAX_PDF_TEXT_BYTES)
            .ok_or(Error::TooLarge)?;
        let mut normalized = String::new();
        for c in text.chars() {
            // No bidi/complex-script shaping is claimed. Render unsupported scalars visibly,
            // rather than reorder names incorrectly or silently substitute an empty glyph.
            let simple = matches!(c as u32, 0x20..=0x2ff | 0x370..=0x52f | 0x1e00..=0x1eff | 0x2000..=0x206f | 0x2100..=0x22ff);
            let bidi = matches!(c as u32, 0x200b..=0x200f | 0x202a..=0x202e | 0x2060..=0x206f);
            if c == '\n' {
                normalized.push(c);
            } else if c == '\t' {
                normalized.push(' ');
            } else if simple && !bidi && self.face.glyph_index(c).is_some() {
                normalized.push(c);
            } else {
                self.escaped.insert(c);
                normalized.push_str(&format!("[U+{:04X}]", c as u32));
            }
            if normalized.len() > MAX_PDF_TEXT_BYTES {
                return Err(Error::TooLarge);
            }
        }
        Ok(normalized)
    }
    fn text_at(
        &mut self,
        x: f32,
        y: f32,
        text: &str,
        size: f32,
        color: [f32; 3],
    ) -> Result<(), Error> {
        let text = self.normalize(text)?;
        if text.contains('\n') {
            return Err(Error::Format("internal PDF line contains newline".into()));
        }
        let mut encoded = Vec::with_capacity(text.len() * 2);
        for c in text.chars() {
            let next = self.glyphs.len() + 1;
            if next > MAX_GLYPHS && !self.glyphs.contains_key(&c) {
                return Err(Error::TooLarge);
            }
            let cid = *self.glyphs.entry(c).or_insert(next as u16);
            encoded.extend_from_slice(&cid.to_be_bytes());
        }
        self.current.set_fill_rgb(color[0], color[1], color[2]);
        self.current
            .begin_text()
            .set_font(Name(b"F1"), size)
            .next_line(x, y)
            .show(Str(&encoded))
            .end_text();
        Ok(())
    }
    fn paragraph(&mut self, text: &str) -> Result<(), Error> {
        self.paragraph_size(text, 10.5, INK)
    }
    fn paragraph_size(&mut self, text: &str, size: f32, color: [f32; 3]) -> Result<(), Error> {
        let text = self.normalize(text)?;
        let line_height = size * 1.4;
        for paragraph in text.split('\n') {
            let mut line = String::new();
            for word in paragraph.split_whitespace() {
                let separator = if line.is_empty() { "" } else { " " };
                if self.width(&format!("{line}{separator}{word}"), size) <= TEXT_WIDTH {
                    line.push_str(separator);
                    line.push_str(word);
                    continue;
                }
                if !line.is_empty() {
                    self.ensure(line_height)?;
                    let y = self.y;
                    self.text_at(MARGIN, y, &line, size, color)?;
                    self.y -= line_height;
                    line.clear();
                }
                // Hashes, long oligos and source URLs may have no whitespace.
                for c in word.chars() {
                    let mut candidate = line.clone();
                    candidate.push(c);
                    if self.width(&candidate, size) > TEXT_WIDTH && !line.is_empty() {
                        self.ensure(line_height)?;
                        let y = self.y;
                        self.text_at(MARGIN, y, &line, size, color)?;
                        self.y -= line_height;
                        line.clear();
                    }
                    line.push(c);
                }
            }
            self.ensure(line_height)?;
            let y = self.y;
            self.text_at(MARGIN, y, &line, size, color)?;
            self.y -= line_height;
        }
        self.y -= 6.0;
        Ok(())
    }
    fn heading(&mut self, text: &str) -> Result<(), Error> {
        self.ensure(48.0)?;
        self.y -= 8.0;
        self.paragraph_size(text, 14.0, GREEN)
    }
    fn circle_arc(&mut self, center: (f32, f32), radius: f32, start: f64, end: f64) {
        let count = ((end - start).abs() / std::f64::consts::FRAC_PI_2)
            .ceil()
            .max(1.0) as usize;
        let delta = (end - start) / count as f64;
        let point = |a: f64| {
            (
                center.0 + radius * a.cos() as f32,
                center.1 + radius * a.sin() as f32,
            )
        };
        let (x, y) = point(start);
        self.current.move_to(x, y);
        for i in 0..count {
            let a = start + i as f64 * delta;
            let b = a + delta;
            let k = (4.0 / 3.0 * (delta / 4.0).tan()) as f32 * radius;
            let p = point(a);
            let q = point(b);
            self.current.cubic_to(
                p.0 - k * a.sin() as f32,
                p.1 + k * a.cos() as f32,
                q.0 + k * b.sin() as f32,
                q.1 - k * b.cos() as f32,
                q.0,
                q.1,
            );
        }
        self.current.stroke();
    }
    fn map(&mut self, scene: &MapScene) -> Result<(), Error> {
        self.next_page()?;
        self.heading("Intended target map (reference, not a proof of construction)")?;
        self.paragraph(&format!(
            "{} | {} symbols | {:?} {:?}",
            scene.name, scene.length, scene.topology, scene.alphabet
        ))?;
        // The scene has the same positions/lanes/strand terminal span as the SVG exporter.
        // PDF coordinates are bottom-up; the source scene is top-down.
        let scale = TEXT_WIDTH / 1000.0;
        let top = self.y - 4.0;
        let px = |x: f64| MARGIN + x as f32 * scale;
        let py = |y: f64| top - y as f32 * scale;
        let coordinate = |position: usize, radius: f64| {
            let a = position as f64 / scene.length as f64 * TAU - FRAC_PI_2;
            (px(500.0 + radius * a.cos()), py(350.0 + radius * a.sin()))
        };
        self.current
            .set_stroke_rgb(0.73, 0.80, 0.76)
            .set_line_width(1.2);
        if scene.topology == Topology::Circular {
            self.circle_arc((px(500.0), py(350.0)), 190.0 * scale, 0.0, TAU);
            let center = format!("{} symbols", scene.length);
            let w = self.width(&center, 12.0);
            self.text_at(px(500.0) - w / 2.0, py(350.0), &center, 12.0, INK)?;
        } else {
            let y = py(scene.linear_feature_y + 40.0);
            self.current
                .move_to(px(80.0), y)
                .line_to(px(920.0), y)
                .stroke();
            self.text_at(px(80.0), y - 15.0, "1", 8.0, INK)?;
            self.text_at(px(900.0), y - 15.0, &scene.length.to_string(), 8.0, INK)?;
        }
        for feature in &scene.features {
            let color = color(feature.color);
            let uncertain =
                feature.fuzzy || feature.ordered || feature.unresolved || feature.partial;
            for (i, span) in feature.spans.iter().enumerate() {
                if uncertain {
                    self.current.set_dash_pattern([3.0, 2.0], 0.0);
                } else {
                    self.current.set_dash_pattern([], 0.0);
                }
                let passes: Vec<([f32; 3], f32)> = if feature.needs_review {
                    vec![(RED, 7.5), (color, 5.0)]
                } else {
                    vec![(color, 5.0)]
                };
                for (stroke, width) in passes {
                    self.current
                        .set_stroke_rgb(stroke[0], stroke[1], stroke[2])
                        .set_line_width(width);
                    if scene.topology == Topology::Circular {
                        self.circle_arc(
                            (px(500.0), py(350.0)),
                            (205.0 + feature.lane as f32 * 14.0) * scale,
                            FRAC_PI_2 - span.start as f64 / scene.length as f64 * TAU,
                            FRAC_PI_2 - span.end as f64 / scene.length as f64 * TAU,
                        );
                    } else {
                        let y = py(scene.linear_feature_y - feature.lane as f64 * 28.0);
                        self.current
                            .move_to(
                                px(80.0 + span.start as f64 / scene.length as f64 * 840.0),
                                y,
                            )
                            .line_to(px(80.0 + span.end as f64 / scene.length as f64 * 840.0), y)
                            .stroke();
                    }
                }
                if feature.terminal_span == Some(i) {
                    let position = if span.reverse { span.start } else { span.end };
                    let (tip, base, normal) = if scene.topology == Topology::Circular {
                        let radius = 205.0 + feature.lane as f64 * 14.0;
                        let tip = coordinate(position, radius);
                        let angle = FRAC_PI_2 - position as f64 / scene.length as f64 * TAU;
                        let direction = if span.reverse { -1.0 } else { 1.0 };
                        let len = (((span.end - span.start) as f64 / scene.length as f64
                            * TAU
                            * radius
                            * 0.7)
                            .min(12.0)) as f32
                            * scale;
                        (
                            tip,
                            (
                                tip.0 - direction * angle.sin() as f32 * len,
                                tip.1 + direction * angle.cos() as f32 * len,
                            ),
                            (angle.cos() as f32 * 3.5, angle.sin() as f32 * 3.5),
                        )
                    } else {
                        let tip = (
                            px(80.0 + position as f64 / scene.length as f64 * 840.0),
                            py(scene.linear_feature_y - feature.lane as f64 * 28.0),
                        );
                        let direction = if span.reverse { -1.0 } else { 1.0 };
                        let len =
                            (((span.end - span.start) as f64 / scene.length as f64 * 840.0 * 0.7)
                                .min(12.0)) as f32
                                * scale;
                        (tip, (tip.0 - direction * len, tip.1), (0.0, 3.5))
                    };
                    self.current
                        .set_fill_rgb(color[0], color[1], color[2])
                        .move_to(tip.0, tip.1)
                        .line_to(base.0 + normal.0, base.1 + normal.1)
                        .line_to(base.0 - normal.0, base.1 - normal.1)
                        .close_path()
                        .fill_nonzero();
                }
            }
        }
        self.current.set_dash_pattern([], 0.0).set_line_width(0.5);
        for label in &scene.labels {
            let feature = &scene.features[label.feature_index];
            self.current
                .set_stroke_rgb(0.62, 0.70, 0.66)
                .move_to(px(label.anchor_x), py(label.anchor_y))
                .line_to(px(label.x), py(label.y - 4.0))
                .stroke();
            let label_text = self.normalize(&label.text)?;
            let size = 6.3;
            let width = self.width(&label_text, size);
            // Text is fitted in the same bounded label slots; full names remain in documents.
            let max_width = if scene.topology == Topology::Circular {
                222.0 * scale
            } else {
                230.0 * scale
            };
            let size = if width > max_width {
                size * max_width / width
            } else {
                size
            };
            let width = self.width(&label_text, size);
            let x = if scene.topology == Topology::Circular {
                if label.right_aligned {
                    px(230.0) - width
                } else {
                    px(770.0)
                }
            } else {
                px(label.x) - width / 2.0
            };
            self.text_at(x, py(label.y), &label_text, size, color(feature.color))?;
        }
        let map_bottom = if scene.topology == Topology::Circular {
            640.0
        } else {
            scene.linear_feature_y + 100.0
        };
        self.y = py(map_bottom);
        let legend = scene
            .legend
            .iter()
            .map(|e| format!("{} ({})", e.name, e.count))
            .collect::<Vec<_>>()
            .join(" | ");
        self.paragraph_size(&legend, 9.0, INK)?;
        self.paragraph_size("Dashed: uncertain/order/partial geometry. Red outline: review required. Arrow: biological terminal strand direction where exact. Labels may be abbreviated; full annotations remain in the sequence document.",9.0,INK)?;
        for warning in &scene.warnings {
            self.paragraph_size(warning, 9.0, RED)?;
        }
        Ok(())
    }
    fn finish(mut self, title: &str) -> Result<(Vec<u8>, usize, Vec<String>), Error> {
        self.pages
            .push(std::mem::replace(&mut self.current, Content::new()));
        let count = self.pages.len();
        // Add final page count without disturbing the scientific content layout.
        for index in 0..count {
            let page = std::mem::replace(&mut self.pages[index], Content::new());
            self.current = page;
            self.text_at(
                MARGIN,
                30.0,
                &format!("Page {} of {}", index + 1, count),
                8.0,
                INK,
            )?;
            self.pages[index] = std::mem::replace(&mut self.current, Content::new());
        }
        let mut pdf = Pdf::new();
        let catalog = Ref::new(1);
        let pages = Ref::new(2);
        let font = Ref::new(3);
        let cid = Ref::new(4);
        let descriptor = Ref::new(5);
        let font_file = Ref::new(6);
        let cmap_id = Ref::new(7);
        let gid_map_id = Ref::new(8);
        let info = Ref::new(9);
        let mut attachment_ids = Vec::new();
        for i in 0..self.attachments.len() {
            attachment_ids.push((
                Ref::new(10 + count as i32 * 2 + i as i32 * 2),
                Ref::new(11 + count as i32 * 2 + i as i32 * 2),
            ));
        }
        {
            let mut cat = pdf.catalog(catalog);
            cat.pages(pages).lang(TextStr("en"));
            if !self.attachments.is_empty() {
                let mut names = cat.names();
                let mut tree = names.embedded_files();
                let mut entries = tree.names();
                let mut ordered: Vec<_> = self.attachments.iter().zip(&attachment_ids).collect();
                ordered.sort_by(|a, b| a.0.name.cmp(&b.0.name));
                for (a, (spec, _)) in ordered {
                    entries.insert(Str(a.name.as_bytes()), *spec);
                }
            }
        }
        let mut attachment_bytes = 0usize;
        for (a, (spec, data)) in self.attachments.iter().zip(&attachment_ids) {
            attachment_bytes = attachment_bytes
                .checked_add(a.bytes.len())
                .filter(|n| *n <= MAX_PDF_BYTES - FONT.len())
                .ok_or(Error::TooLarge)?;
            pdf.file_spec(*spec).path(Str(a.name.as_bytes())).unic_file(TextStr(&a.name)).description(TextStr("Native documentary evidence; sequence-only exports do not convey material authority")).embedded_file_with_unicode(*data);
            pdf.embedded_file(*data, &a.bytes).subtype(Name(a.mime));
        }
        let subject = self
            .review_label
            .as_deref()
            .unwrap_or_else(|| status_text(self.status));
        pdf.document_info(info)
            .title(TextStr(title))
            .subject(TextStr(subject))
            .creator(TextStr("Collagene 2"))
            .producer(TextStr(
                self.review_kind
                    .map(DocumentaryKind::producer)
                    .unwrap_or("Collagene embedded Rust protocol exporter"),
            ));
        let page_ids: Vec<_> = (0..count).map(|i| Ref::new(10 + i as i32 * 2)).collect();
        pdf.pages(pages)
            .kids(page_ids.iter().copied())
            .count(count as i32);
        let mut page_bytes = attachment_bytes;
        for (i, content) in self.pages.into_iter().enumerate() {
            let content_id = Ref::new(11 + i as i32 * 2);
            let mut page = pdf.page(page_ids[i]);
            page.parent(pages)
                .media_box(Rect::new(0.0, 0.0, WIDTH, HEIGHT))
                .contents(content_id);
            page.resources().fonts().pair(Name(b"F1"), font);
            page.finish();
            let bytes = content.finish();
            page_bytes = page_bytes
                .checked_add(bytes.len())
                .filter(|n| *n <= MAX_PDF_BYTES - FONT.len())
                .ok_or(Error::TooLarge)?;
            pdf.stream(content_id, &bytes);
        }
        pdf.type0_font(font)
            .base_font(Name(b"LiberationSans"))
            .encoding_predefined(Name(b"Identity-H"))
            .descendant_font(cid)
            .to_unicode(cmap_id);
        let system = SystemInfo {
            registry: Str(b"Adobe"),
            ordering: Str(b"Identity"),
            supplement: 0,
        };
        let mut cid_font = pdf.cid_font(cid);
        cid_font
            .subtype(CidFontType::Type2)
            .base_font(Name(b"LiberationSans"))
            .system_info(system)
            .font_descriptor(descriptor)
            .cid_to_gid_map_stream(gid_map_id);
        let mut widths = vec![0.0; self.glyphs.len() + 1];
        let mut gid_map = vec![0u8; (self.glyphs.len() + 1) * 2];
        let scale = 1000.0 / self.face.units_per_em() as f32;
        let mut cmap = UnicodeCmap::new(Name(b"CollageneUnicode"), system);
        for (&character, &code) in &self.glyphs {
            let glyph = self
                .face
                .glyph_index(character)
                .ok_or_else(|| Error::Format("internal unsupported PDF glyph".into()))?;
            widths[code as usize] = self.face.glyph_hor_advance(glyph).unwrap_or(0) as f32 * scale;
            gid_map[code as usize * 2..code as usize * 2 + 2]
                .copy_from_slice(&glyph.0.to_be_bytes());
            cmap.pair(code, character);
        }
        cid_font.widths().consecutive(0, widths);
        cid_font.finish();
        let bbox = self.face.global_bounding_box();
        pdf.font_descriptor(descriptor)
            .name(Name(b"LiberationSans"))
            .flags(FontFlags::SYMBOLIC)
            .bbox(Rect::new(
                bbox.x_min as f32 * scale,
                bbox.y_min as f32 * scale,
                bbox.x_max as f32 * scale,
                bbox.y_max as f32 * scale,
            ))
            .italic_angle(0.0)
            .ascent(self.face.ascender() as f32 * scale)
            .descent(self.face.descender() as f32 * scale)
            .cap_height(self.face.capital_height().unwrap_or(self.face.ascender()) as f32 * scale)
            .stem_v(80.0)
            .font_file2(font_file);
        pdf.stream(font_file, FONT)
            .pair(Name(b"Length1"), FONT.len() as i32);
        pdf.stream(gid_map_id, &gid_map);
        let cmap_bytes = cmap.finish();
        let cmap_text = std::str::from_utf8(&cmap_bytes)
            .map_err(|_| Error::Format("internal PDF CMap encoding".into()))?
            .replace("/CMapType 0 def", "/CMapType 2 def");
        pdf.cmap(cmap_id, cmap_text.as_bytes());
        let bytes = pdf.finish();
        if bytes.len() > MAX_PDF_BYTES {
            return Err(Error::TooLarge);
        }
        let warnings = if self.escaped.is_empty() {
            vec![]
        } else {
            vec![format!(
                "PDF font/layout cannot represent {} distinct scalars without unsupported shaping or missing glyphs. They are displayed as [U+XXXX] escapes; original Unicode remains in source documents and title metadata. Examples: {}",
                self.escaped.len(),
                self.escaped
                    .iter()
                    .take(16)
                    .map(|c| format!("U+{:04X}", *c as u32))
                    .collect::<Vec<_>>()
                    .join(", ")
            )]
        };
        Ok((bytes, count, warnings))
    }
}

/// Shared bounded text/report renderer. Fixed lines position each ASCII glyph in
/// an equal-width cell; the bundled proportional font cannot align base columns
/// by merely drawing an ordinary text paragraph.
pub(crate) enum ReviewBlock {
    Heading(String),
    Paragraph(String),
    Fixed(Vec<String>),
}
pub(crate) fn export_documentary_pdf(
    kind: DocumentaryKind,
    title: &str,
    label: &str,
    reference_revision: &str,
    query_revision: &str,
    blocks: &[ReviewBlock],
) -> Result<(Vec<u8>, usize, Vec<String>), Error> {
    if title.len() > 8192
        || label.len() > 256
        || reference_revision.len() != 64
        || query_revision.len() != 64
    {
        return Err(Error::TooLarge);
    }
    let mut layout = Layout::with_review_label(Status::Incomplete, Some(label.into()), Some(kind))?;
    for block in blocks {
        match block {
            ReviewBlock::Heading(text) => layout.heading(text)?,
            ReviewBlock::Paragraph(text) => layout.paragraph(text)?,
            ReviewBlock::Fixed(lines) => {
                let height = lines.len() as f32 * 11.0 + 6.0;
                if lines.len() > 8
                    || lines.iter().any(|line| {
                        !line.is_ascii()
                            || line.len() > 84
                            || line.bytes().any(|b| b.is_ascii_control())
                    })
                {
                    return Err(Error::Format(
                        "invalid fixed-column documentary block".into(),
                    ));
                }
                layout.ensure(height)?;
                for line in lines {
                    for (column, character) in line.chars().enumerate() {
                        let mut buffer = [0; 4];
                        layout.text_at(
                            MARGIN + column as f32 * 6.0,
                            layout.y,
                            character.encode_utf8(&mut buffer),
                            8.0,
                            INK,
                        )?;
                    }
                    layout.y -= 11.0;
                }
                layout.y -= 6.0;
            }
        }
    }
    layout.finish(title)
}
fn color(hex: &str) -> [f32; 3] {
    let component =
        |start| u8::from_str_radix(&hex[start..start + 2], 16).unwrap_or(0) as f32 / 255.0;
    [component(1), component(3), component(5)]
}

/// Reconstructs the plan against this exact target at export time. An externally
/// asserted report/status cannot be supplied. Invalid/incomplete plans export as
/// conspicuously marked drafts, including successfully reconstructed intermediates.
#[cfg(not(target_arch = "wasm32"))]
pub fn export_protocol_pdf(plan: &DesignPlan, target: &Molecule) -> Result<PdfReport, Error> {
    preflight(plan, target)?;
    let checked = verification::output::CheckedProtocol::new(plan, target);
    export_protocol_pdf_checked(&checked)
}
/// Only a fresh in-process native reconstruction can supply this shared renderer.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn export_protocol_pdf_checked(
    checked: &verification::output::CheckedProtocol<'_>,
) -> Result<PdfReport, Error> {
    export_protocol_pdf_checked_inner(checked).map_err(|error| {
        if checked
            .plan()
            .steps
            .iter()
            .any(|step| matches!(step, Operation::Ligate { .. }))
        {
            ligation_pdf_limit(error)
        } else {
            error
        }
    })
}
#[cfg(not(target_arch = "wasm32"))]
fn export_protocol_pdf_checked_inner(
    checked: &verification::output::CheckedProtocol<'_>,
) -> Result<PdfReport, Error> {
    let plan = checked.plan();
    let target = checked.target();
    preflight(plan, target)?;
    let report = checked.report();
    let mut layout = Layout::new(report.status)?;
    for line in crate::output::standard_review::lines(plan, report)? {
        layout.paragraph(&line)?;
    }

    layout.paragraph_size(&plan.name, 21.0, GREEN)?;
    layout.paragraph("Computed sequence/chemistry checks. Reaction conditions, quantities and experimental outcome require laboratory review.")?;
    layout.paragraph(&format!(
        "Target: {} | {} symbols | {:?} {:?}",
        target.name,
        target.sequence.len(),
        target.topology,
        target.sequence.alphabet()
    ))?;
    layout.heading("Starting materials")?;
    for (index, input) in plan.inputs.iter().enumerate() {
        layout.paragraph(&format!(
            "Source {}: {} | {} symbols | {:?}",
            index + 1,
            input.molecule.name,
            input.molecule.sequence.len(),
            input.molecule.topology
        ))?;
        for key in [
            "source:provider",
            "source:canonical_url",
            "source:identifier",
            "source:accession_version",
            "source:retrieved_at",
        ] {
            if let Some(value) = input.molecule.metadata.get(key) {
                let label = match key {
                    "source:provider" => "Provider",
                    "source:canonical_url" => "Source URL",
                    "source:identifier" => "Accession",
                    "source:accession_version" => "Accession version",
                    "source:retrieved_at" => "Retrieved",
                    _ => unreachable!("fixed source metadata roster"),
                };
                layout.paragraph_size(&format!("{label}: {value}"), 9.0, INK)?;
            }
        }
    }
    layout.heading("Cloning steps")?;
    for (index, step) in plan.steps.iter().enumerate() {
        let body = step_text(step, plan, &report, index)?;
        layout.paragraph(&format!("Step {}. {body}", index + 1))?;
        if matches!(
            step,
            Operation::CatalogDigest { .. } | Operation::CheckedDigest { .. }
        ) {
            if let Some(evidence) = report
                .step_reports
                .iter()
                .find(|entry| entry.step_index == index)
                .and_then(|entry| entry.reaction_conditions())
            {
                for line in evidence.protocol_lines()? {
                    layout.paragraph(&line)?;
                }
            } else {
                layout.paragraph("Documentary reaction conditions unassessed: no explicit formulation/buffer/temperature/time choices were declared. Complete cleavage remains an explicit molecular assumption.")?;
            }
        }
        if let Some(review) = report
            .step_reports
            .iter()
            .find(|entry| entry.step_index == index)
            .and_then(|entry| entry.parental_template_review())
        {
            for line in review.protocol_lines()? {
                layout.paragraph(&line)?;
            }
        }
        if let Some(evidence) = report
            .step_reports
            .iter()
            .find(|entry| entry.step_index == index)
            .and_then(|entry| entry.golden_gate_protocol())
        {
            layout.paragraph("Golden Gate: intended path and alternative products.")?;
            for line in evidence.protocol_lines()? {
                layout.paragraph_size(&line, 9.0, INK)?;
            }
            layout.golden_gate_attachment(index, evidence)?;
        }
        if matches!(step, Operation::Digest { .. }) {
            layout.paragraph("Documentary reaction conditions unsupported for uncatalogued Digest: use an exact catalog selection to retain formulation-specific choices.")?;
        }
        if let Some(exchange) = report
            .step_reports
            .iter()
            .find(|entry| entry.step_index == index)
            .and_then(|entry| entry.physical_recombination())
        {
            for line in exchange.protocol_lines()? {
                layout.paragraph(&line)?;
            }
        }
        if matches!(
            step,
            Operation::GoldenGate { .. } | Operation::SelectedGoldenGate { .. }
        ) {
            layout.paragraph("Golden Gate mixture documentary conditions unassessed: supplier formulations, buffer, temperature schedule, ligase, duration and star-activity compatibility are not assessed.")?;
        }

        if let Some(topo) = report
            .step_reports
            .iter()
            .find(|entry| entry.step_index == index)
            .and_then(|entry| entry.topo())
        {
            layout.paragraph_size(&topo_evidence_text(topo)?, 9.0, INK)?;
        }
        if let Some(entry) = report
            .reference_step_reports
            .iter()
            .find(|entry| entry.step_index == index)
        {
            let verification::evidence::ReferenceStepEvidence::MultiSiteRecombination {
                selection,
                batch,
            } = &entry.evidence;
            layout.paragraph_size(&format!("Whole reference network: {} original parents, {} candidate networks, {} reciprocal components retained; complete within declared model {}. Selected candidate {}, component {}. No target chooses pairings. Reference provenance supplies no physical strand/modification authority.",batch.sources.len(),batch.reference.candidates.len(),batch.documents.len(),batch.reference.complete,selection.candidate_id+1,selection.component_id+1),9.0,INK)?;
            for note in batch
                .reference
                .warnings
                .iter()
                .chain(&batch.reference.limits)
                .chain(&batch.reference.unsupported)
                .chain(&batch.warnings)
            {
                layout.paragraph_size(note, 9.0, INK)?;
            }
        }
        if let Some(entry) = report
            .physical_processing_reports
            .iter()
            .find(|entry| entry.step_index == index)
        {
            match &entry.evidence {
                verification::evidence::PhysicalProcessingEvidence::StagedDigest(evidence) => {
                    for line in evidence.protocol_lines()? {
                        layout.paragraph(&line)?;
                    }
                    layout.text_attachment(
                        format!("step-{}-digest-fragments.fasta", index + 1),
                        evidence.fasta()?,
                    )?;
                }
                verification::evidence::PhysicalProcessingEvidence::LigationOutcomes(evidence) => {
                    let text =
                        ligation_evidence_text(plan, evidence).map_err(ligation_pdf_limit)?;
                    layout
                        .ligation_attachments(index, evidence)
                        .map_err(ligation_pdf_limit)?;
                    layout
                        .paragraph_size(&text, 9.0, INK)
                        .map_err(ligation_pdf_limit)?;
                }

                verification::evidence::PhysicalProcessingEvidence::DerivedOrigin(evidence) => {
                    evidence.validate_documentary()?;
                    layout.paragraph("Origin report documentary reaction-condition provenance: these retained choices do not declare current reaction conditions or establish compatibility.")?;
                    for conditions in &evidence.reaction_conditions {
                        for line in conditions.protocol_lines()? {
                            layout.paragraph(&line)?;
                        }
                    }

                    let material = &evidence.material;
                    layout.paragraph_size(&format!("Fresh saved material derivation. Actual top/bottom lengths {}/{} nt, bottom start {}, retained nicks {}. Modified / chemically unknown eligible / known unmodified bases: {} / {} / {}. Origin incomplete: {}. This documentary summary does not grant imported chemical authority, isolation or a newly performed historical reaction.", material.duplex.top_length, material.duplex.bottom_length, material.duplex.bottom_start, material.duplex.nicks.len(), material.modifications.known_modified, material.modifications.unknown_eligible, material.modifications.known_unmodified, material.origin_incomplete),9.0,INK)?;
                    layout.paragraph_size(
                        &format!(
                            "Origin findings shown {} of {}; excerpt truncated: {}. {}",
                            material.origin_findings.len(),
                            material.origin_findings_total,
                            material.origin_findings_truncated,
                            material.duplex.describe()
                        ),
                        9.0,
                        INK,
                    )?;
                    for finding in &material.origin_findings {
                        layout.paragraph_size(&format!("Origin finding: {finding}"), 9.0, INK)?;
                    }
                }
                verification::evidence::PhysicalProcessingEvidence::ThreePrimeResection(
                    geometry,
                ) => {
                    geometry.validate_documentary()?;
                    layout.paragraph_size(&format!("Actual3′ resection left/right {}/{} nt. Retained top/bottom {}/{} nt; bottom start {}. Unchanged5′ groups left/right {:?}/{:?};3′ groups {:?}/{:?}. Detailed copied/removed strand mappings remain in the reconstruction report.",geometry.cuts.left,geometry.cuts.right,geometry.product.top.len(),geometry.product.bottom.len(),geometry.product.bottom_start,geometry.product.left.five_prime,geometry.product.right.five_prime,geometry.product.left.three_prime,geometry.product.right.three_prime),9.0,INK)?;
                }
                verification::evidence::PhysicalProcessingEvidence::HomologyAnnealing(geometry) => {
                    geometry.validate_documentary()?;
                    layout.paragraph_size(&format!("Annealed diagnostic: {} separate surviving strands, {} junctions; gapless paired view {}, terminal search complete {}. No assembled private material. Missing strand intervals remain gaps, not filled bases.",geometry.segments.len(),geometry.junctions.len(),geometry.paired_diagnostic.is_some(),geometry.terminal_search_complete),9.0,INK)?;
                    for j in &geometry.junctions {
                        layout.paragraph_size(&format!("Sources {} → {}, homology {} bp. Unsealed top [{}..{})3′{:?}/5′{:?}, bottom [{}..{})5′{:?}/3′{:?}. Equal boundaries are nicks. Circular coordinates are unwrapped to preserve actual gap lengths.",j.left_source+1,j.right_source+1,j.overlap,j.top.start,j.top.end,j.top.three_prime,j.top.five_prime,j.bottom.start,j.bottom.end,j.bottom.five_prime,j.bottom.three_prime),9.0,INK)?;
                    }
                }
                verification::evidence::PhysicalProcessingEvidence::HomologyAssembly(geometry) => {
                    geometry.validate_documentary()?;
                    layout.paragraph_size(&format!("Homology assembly physical evidence: selected product top length {:?}; terminal search complete {}; incomplete {}; comparisons {}. Full strand/resection/mapping evidence remains in the retained report.", geometry.product.as_ref().map(|product|product.top.len()), geometry.terminal_search_complete, geometry.incomplete, geometry.comparisons), 9.0, INK)?;
                }
                verification::evidence::PhysicalProcessingEvidence::OverlapExtension(geometry) => {
                    geometry.validate_documentary()?;
                    layout.paragraph_size(&format!("Reciprocal extension evidence: selected homology {} bp; retained terminal pairings {:?}; complete {}; unique within terminal model {}; {} comparisons. Exact copied/synthesized strand mappings are retained in the reconstruction report.", geometry.options.overlap, geometry.terminal_pairings.overlaps, geometry.terminal_pairings.complete, geometry.terminal_pairings.unique, geometry.terminal_pairings.comparisons), 9.0, INK)?;
                }
                verification::evidence::PhysicalProcessingEvidence::TopoActions(evidence) => layout
                    .paragraph_size(
                        &topo_actions_evidence_text(evidence, plan, index)?,
                        9.0,
                        INK,
                    )?,
                verification::evidence::PhysicalProcessingEvidence::RunProduct(evidence) => {
                    evidence.validate_documentary()?;
                    let origin_report = evidence.decode_report()?;
                    layout.paragraph("Origin report documentary reaction-condition provenance: these retained choices do not declare current reaction conditions or establish compatibility.")?;
                    for conditions in
                        crate::material::derivation::reaction_conditions::from_origin_report(
                            &evidence.origin,
                            &origin_report,
                        )?
                    {
                        for line in conditions.protocol_lines()? {
                            layout.paragraph(&line)?;
                        }
                    }

                    layout.paragraph_size(&format!("Fresh originating reconstruction: {:?}, original target {}. Selected originating step {} of {}. Complete origin products and typed graph evidence are retained in the reconstruction report. No component isolation or newly performed historical reaction is inferred.",origin_report.status,evidence.origin.target.name,evidence.origin.selection.step_index+1,origin_report.planned_steps),9.0,INK)?;
                    for finding in &origin_report.findings {
                        layout.paragraph_size(
                            &format!("Origin finding: {}", finding.summary()),
                            9.0,
                            INK,
                        )?;
                    }
                    for assumption in &origin_report.assumptions {
                        layout.paragraph_size(
                            &format!("Origin assumption: {assumption}"),
                            9.0,
                            INK,
                        )?;
                    }
                }
            }
        }
        for annotations in report
            .step_reports
            .iter()
            .filter(|entry| entry.step_index == index)
            .filter_map(|entry| entry.topo())
            .filter_map(|product| product.annotations.as_ref())
        {
            layout.paragraph_size("TOPO annotation correspondence follows actual top-reference source calls. It is not inherited chemical state or experimental validation.",9.0,INK)?;
            for source in &annotations.sources {
                layout.paragraph_size(&format!("Source {}: {} projected, {} outside this selected contour, {} retained only as original unmapped evidence. Projection supported: {}. Review all disrupted/PCR-derived annotations.",annotation_source_name(&source.role, plan, index),source.projected,source.dropped,source.unmapped.len(),source.projection_supported),9.0,INK)?;
                for warning in source.warnings.iter().take(8) {
                    layout.paragraph_size(warning, 9.0, INK)?;
                }
            }
        }
        if let Some(product) = report.product(index) {
            layout.paragraph_size(
                &format!(
                    "Reconstructed: {} | {} symbols | {:?}",
                    product.name,
                    product.sequence.len(),
                    product.topology
                ),
                9.0,
                INK,
            )?;
            if let Some(summary) = product
                .metadata
                .get("duplex_model")
                .and_then(|s| serde_json::from_str::<DuplexSummary>(s).ok())
            {
                layout.paragraph_size(&summary.describe(), 9.0, INK)?;
            }
        } else {
            layout.paragraph_size("No reconstructed product for this step. Review its typed outcome and direct dependencies; independent later steps are reported separately.",9.0,RED)?;
        }
    }
    layout.heading("Verification findings")?;
    for finding in &report.findings {
        layout.paragraph(&format!("- {}", finding.summary()))?;
        for citation in &finding.citations {
            layout.paragraph_size(
                &format!("{} · {}", citation.source, citation.locator),
                9.0,
                INK,
            )?;
        }
    }
    layout.heading("Assumptions and limits")?;
    for assumption in &report.assumptions {
        layout.paragraph(&format!("- {assumption}"))?;
    }
    layout.paragraph(&format!(
        "Exhaustive alternative-product search: {}",
        report.exhaustive_alternative_search
    ))?;
    if let Some(appendix) = checked.appendix() {
        layout.heading("Declared reaction quantities")?;
        layout.paragraph("Arithmetic for the declared reaction subset is separate from molecular verification. Unlisted operations and omitted reagents remain unspecified.")?;
        for line in &appendix.paragraphs {
            layout.paragraph(line)?;
        }
        for table in &appendix.tables {
            layout.heading(&table.heading)?;
            layout.paragraph(&table.columns.join(" | "))?;
            for row in &table.rows {
                layout.paragraph(&row.join(" | "))?;
            }
        }
    }
    layout.heading("Laboratory details to complete before use")?;
    layout.paragraph(if checked.appendix().is_some() {
        "The appendix records only explicitly declared quantities. Review all unlisted operations/reagents, stock measurements, buffer, temperature/time program, purification/selection and experimental confirmation. Arithmetic does not validate chemical suitability or laboratory outcome."
    } else {
        "Record reaction volumes, material quantities/concentrations, enzymes/reagents, buffer, temperature/time program, purification/selection and experimental confirmation. These are not supplied or validated by the sequence model."
    })?;
    layout.heading("Source context")?;
    layout.paragraph(&format!("Plan: {}\nTarget: {}", plan.name, target.name))?;
    let mut map_warnings = Vec::new();
    match svg::layout_map(target) {
        Ok(scene) => {
            map_warnings.extend(scene.warnings.iter().cloned());
            layout.map(&scene)?;
        }
        Err(e) => {
            let warning = format!("Target map unavailable: {e}");
            layout.paragraph(&warning)?;
            map_warnings.push(warning);
        }
    }
    if !layout.escaped.is_empty() {
        layout.heading("PDF text rendering limits")?;
        layout.paragraph("Some Unicode scalars need shaping or a different font. They are visibly written as [U+XXXX] escapes, never silently removed. Full Unicode names remain in the original sequence documents and PDF title metadata. This export is not tagged PDF, PDF/A, or a claim of complete script shaping.")?;
    }
    let (bytes, pages, mut warnings) = layout.finish(&plan.name).map_err(|e| {
        if report.physical_processing_reports.iter().any(|r| {
            matches!(
                &r.evidence,
                verification::evidence::PhysicalProcessingEvidence::LigationOutcomes(_)
            )
        }) {
            ligation_pdf_limit(e)
        } else {
            e
        }
    })?;
    warnings.extend(map_warnings);
    Ok(PdfReport {
        bytes,
        pages,
        warnings,
        status: report.status,
        plan_revision: report.plan_revision.clone(),
        target_revision: report.target_revision.clone(),
        engine_version: report.engine_version.clone(),
    })
}
