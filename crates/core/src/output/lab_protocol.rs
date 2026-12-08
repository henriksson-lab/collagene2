//! Ephemeral laboratory instructions derived from one checked molecular plan.
//! Reagent choices are workflow settings; this is not another saved design plan.
mod assembly;
mod ends;
mod gel;
mod kits;
mod pcr;
mod restriction;
#[cfg(test)]
mod tests;

use crate::{
    planning::{
        plan::{DesignPlan, Operation, Source},
        workflow::{Workflow, lab_settings::LabSettings},
    },
    verification::evidence::VerificationReport,
};
use collagene_model::{Error, Molecule};
pub(crate) use collagene_protocol_units as units;
use units::{Rational, Volume, VolumeUnit};

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Reference {
    pub title: String,
    pub url: String,
    pub catalog_id: String,
    pub accessed: String,
}
impl Reference {
    pub(super) fn label(&self) -> String {
        if self.catalog_id.is_empty() {
            self.title.clone()
        } else {
            format!("{} ({})", self.title, self.catalog_id)
        }
    }
    fn new(catalog: &str, title: &str, url: &str) -> Self {
        Self {
            title: title.into(),
            url: url.into(),
            catalog_id: catalog.into(),
            accessed: "2026-12-04".into(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Reagent {
    pub name: String,
    pub volume: Option<Volume>,
    pub amount: String,
}
impl Reagent {
    fn fixed(
        name: impl Into<String>,
        microliters: Rational,
        amount: impl Into<String>,
    ) -> Result<Self, Error> {
        Ok(Self {
            name: name.into(),
            volume: Some(
                Volume::from_unit(microliters, VolumeUnit::Microliter).map_err(arithmetic)?,
            ),
            amount: amount.into(),
        })
    }
    fn variable(name: impl Into<String>, amount: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            volume: None,
            amount: amount.into(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct WaterBalance {
    pub available: Volume,
    pub subtract: Vec<String>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Reaction {
    pub total: Volume,
    pub diluent: String,
    pub reagents: Vec<Reagent>,
    pub water: WaterBalance,
}
impl Reaction {
    fn new(total: Volume, reagents: Vec<Reagent>) -> Result<Self, Error> {
        let specified = reagents
            .iter()
            .enumerate()
            .filter_map(|(index, reagent)| {
                reagent.volume.map(|volume| units::MixtureComponent {
                    role: format!("reagent-{index}"),
                    volume: Some(volume),
                })
            })
            .collect();
        let balanced = units::balance_mixture(&units::MixtureRecipe {
            schema_version: units::SCHEMA_VERSION,
            final_volume: total,
            components: specified,
        })
        .map_err(arithmetic)?;
        let subtract = reagents
            .iter()
            .filter(|reagent| reagent.volume.is_none())
            .map(|reagent| reagent.name.clone())
            .collect();
        Ok(Self {
            total,
            diluent: "Nuclease-free water".into(),
            reagents,
            water: WaterBalance {
                available: balanced.remaining_diluent,
                subtract,
            },
        })
    }
    fn with_diluent(mut self, name: &str) -> Self {
        self.diluent = name.into();
        self
    }
    /// Resolve symbolic volumes only when actual values have been supplied.
    /// Unknown DNA concentrations never acquire an invented stock volume.
    pub(crate) fn water_for(&self, variables: &[(String, Volume)]) -> Result<Volume, Error> {
        if variables.len() != self.water.subtract.len() {
            return Err(bad("Supply every variable reagent volume."));
        }
        if self.water.subtract.is_empty() {
            return Ok(self.water.available);
        }
        let mut components = Vec::new();
        for (index, name) in self.water.subtract.iter().enumerate() {
            let mut matching = variables.iter().filter(|(key, _)| key == name);
            let (_, volume) = matching
                .next()
                .ok_or_else(|| bad("A reagent volume is missing."))?;
            if matching.next().is_some() {
                return Err(bad("A reagent volume was supplied twice."));
            }
            components.push(units::MixtureComponent {
                role: format!("variable-{index}"),
                volume: Some(*volume),
            });
        }
        Ok(units::balance_mixture(&units::MixtureRecipe {
            schema_version: units::SCHEMA_VERSION,
            final_volume: self.water.available,
            components,
        })
        .map_err(arithmetic)?
        .remaining_diluent)
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Incubation {
    pub temperature: String,
    pub seconds_min: u32,
    pub seconds_max: u32,
}
impl Incubation {
    fn new(temperature: impl Into<String>, minimum: u32, maximum: u32) -> Self {
        Self {
            temperature: temperature.into(),
            seconds_min: minimum,
            seconds_max: maximum,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Cycle {
    pub repeat: u16,
    pub steps: Vec<Incubation>,
}
impl Cycle {
    fn once(temperature: impl Into<String>, minimum: u32, maximum: u32) -> Self {
        Self {
            repeat: 1,
            steps: vec![Incubation::new(temperature, minimum, maximum)],
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Band {
    pub length: usize,
    pub selected: bool,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Stage {
    pub step_index: usize,
    pub title: String,
    pub reaction: Option<Reaction>,
    pub program: Vec<Cycle>,
    pub setup: Vec<String>,
    pub instructions: Vec<String>,
    pub purification: Vec<String>,
    pub bands: Vec<Band>,
    pub sources: Vec<Reference>,
    pub unsupported: Option<String>,
}
impl Stage {
    fn new(index: usize, title: impl Into<String>) -> Self {
        Self {
            step_index: index,
            title: title.into(),
            reaction: None,
            program: Vec::new(),
            setup: Vec::new(),
            instructions: Vec::new(),
            purification: Vec::new(),
            bands: Vec::new(),
            sources: Vec::new(),
            unsupported: None,
        }
    }
    fn unsupported(index: usize, title: &str, message: &str) -> Self {
        let mut stage = Self::new(index, title);
        stage.unsupported = Some(message.into());
        stage
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct LabProtocol {
    pub stages: Vec<Stage>,
}
fn bad(message: &str) -> Error {
    Error::Format(message.into())
}
fn arithmetic(error: units::Error) -> Error {
    bad(&format!("Reaction quantities: {error}"))
}
fn ul(value: u64) -> Result<Volume, Error> {
    Volume::from_unit(Rational::integer(value), VolumeUnit::Microliter).map_err(arithmetic)
}
fn source<'a>(
    plan: &'a DesignPlan,
    report: &'a VerificationReport,
    operand: &Source,
    before: usize,
) -> Option<&'a Molecule> {
    match operand {
        Source::Input(id) => plan
            .inputs
            .iter()
            .find(|input| &input.id == id)
            .map(|input| &input.molecule),
        Source::Step(index) if *index < before => report.product(*index),
        _ => None,
    }
}
/// Number of displayed laboratory stages generated by one causal operation.
fn laboratory_stage_count(operation: &Operation) -> usize {
    match operation {
        Operation::DeclareSourceModifications { .. } | Operation::DeclareSourceTermini { .. } => 0,
        Operation::StagedDigest { request, .. } => request.stages.len(),
        Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
            kits::topo_stage_count(request)
        }
        Operation::Pcr {
            parental_template_treatment: Some(_),
            ..
        } => 2,
        _ => 1,
    }
}
fn laboratory_first_stage(plan: &DesignPlan, operation: usize) -> usize {
    // DesignPlan and staged-digest collections have finite schema bounds. This
    // is a display mapping, not a second plan or a changed causal identifier.
    plan.steps
        .iter()
        .take(operation)
        .map(laboratory_stage_count)
        .sum::<usize>()
        + 1
}
pub(super) fn laboratory_product_stage(plan: &DesignPlan, operation: usize) -> usize {
    laboratory_first_stage(plan, operation)
        + plan
            .steps
            .get(operation)
            .map(laboratory_stage_count)
            .unwrap_or(1)
            .saturating_sub(1)
}
fn source_name(
    plan: &DesignPlan,
    report: &VerificationReport,
    operand: &Source,
    before: usize,
) -> String {
    if let Source::Step(index) = operand {
        if *index < before {
            match plan.steps.get(*index) {
                Some(
                    Operation::DeclareSourceModifications { template, .. }
                    | Operation::DeclareSourceTermini { template, .. },
                ) => {
                    return source_name(plan, report, template, *index);
                }
                _ => (),
            }
        }
    }
    let name = source(plan, report, operand, before)
        .map(|molecule| molecule.name.chars().take(160).collect::<String>())
        .unwrap_or_else(|| "DNA".into());
    match operand {
        Source::Input(_) => name,
        Source::Step(index) => format!("{name} (step {})", laboratory_product_stage(plan, *index)),
    }
}
/// Exact finite decimal where possible; otherwise retain the exact fraction.
pub(crate) fn format_number(value: Rational) -> String {
    let n = u128::from(value.numerator());
    let d = u128::from(value.denominator());
    let whole = n / d;
    let mut remainder = n % d;
    if remainder == 0 {
        return whole.to_string();
    }
    let mut digits = String::new();
    for _ in 0..12 {
        remainder *= 10;
        digits.push((b'0' + (remainder / d) as u8) as char);
        remainder %= d;
        if remainder == 0 {
            return format!("{whole}.{digits}");
        }
    }
    value.to_string()
}
fn dna_mass(length: usize, pmol: Rational) -> Result<String, Error> {
    let model = units::DuplexDnaMassModel {
        schema_version: units::SCHEMA_VERSION,
        model_id: "vendor-dsdna-650".into(),
        grams_per_mole_per_base_pair: Rational::integer(650),
        assumptions: "Double-stranded DNA mass conversion using 650 g/mol per base pair.".into(),
        source: Some("https://www.neb.com/en/protocols/gibson-assembly-master-mix-assembly".into()),
    };
    let mass = units::dna_mass(
        &model,
        length as u64,
        units::Amount::from_unit(pmol, units::AmountUnit::Picomole).map_err(arithmetic)?,
    )
    .map_err(arithmetic)?;
    Ok(format!(
        "{} pmol ({} ng)",
        format_number(pmol),
        format_number(
            mass.in_unit(units::MassUnit::Nanogram)
                .map_err(arithmetic)?
        )
    ))
}
fn cleanup(stage: &mut Stage, length: usize) {
    if length < 50 {
        stage.purification.push(
            "Purify this short DNA using an oligonucleotide-compatible cleanup method.".into(),
        );
        return;
    }
    stage.purification.extend([
        "Purify the DNA using the lab’s cleanup method.".into(),
        "Measure the recovered DNA concentration before setting up the next reaction.".into(),
    ]);
}
pub(crate) fn add_digest_bands(
    lab: &mut LabProtocol,
    checked: &crate::verification::output::CheckedProtocol<'_>,
) -> Result<(), Error> {
    gel::add_digest_bands(lab, checked)
}

pub(crate) fn build(
    plan: &DesignPlan,
    report: &VerificationReport,
    workflow: &Workflow,
) -> Result<LabProtocol, Error> {
    let settings = &workflow.lab_settings;
    use crate::planning::workflow::lab_settings::PcrCleanup;
    for (index, operation) in plan.steps.iter().enumerate() {
        match operation {
            Operation::Pcr {
                parental_template_treatment,
                ..
            } => {
                if settings.pcr_cleanup == PcrCleanup::GelExtraction
                    && parental_template_treatment.is_some()
                {
                    return Err(bad(&format!(
                        "PCR step {} already specifies DpnI treatment; choose DpnI cleanup or remove that treatment.",
                        laboratory_first_stage(plan, index)
                    )));
                }
                if settings.pcr_cleanup == PcrCleanup::DpnI && parental_template_treatment.is_none()
                {
                    return Err(bad(&format!(
                        "Add DpnI treatment to PCR step {}.",
                        laboratory_first_stage(plan, index)
                    )));
                }
                if parental_template_treatment.is_some()
                    && settings.pcr_polymerase.adds_a_overhang()
                {
                    return Err(bad(
                        "DpnI cleanup cannot interrupt the selected polymerase’s A-tailing step.",
                    ));
                }
            }
            Operation::PcrWithMismatches { .. } if settings.pcr_cleanup == PcrCleanup::DpnI => {
                return Err(bad("DpnI cleanup is not supported for mismatch-PCR steps."));
            }
            _ => (),
        }
    }
    if report.plan_revision != plan.revision() || report.planned_steps != plan.steps.len() {
        return Err(bad("Laboratory instructions belong to another workflow."));
    }
    settings.validate_for_plan(plan).map_err(Error::Format)?;
    let analyses =
        crate::planning::workflow::primer_analysis::Frame::new(workflow).map_err(Error::Format)?;
    let mut stages = Vec::new();
    for (index, operation) in plan.steps.iter().enumerate() {
        let mut stage = match operation {
            Operation::Pcr {
                template,
                forward,
                reverse,
                ..
            }
            | Operation::PcrWithMismatches {
                template,
                forward,
                reverse,
                ..
            } => pcr::stage(plan, report, index, template, forward, reverse, &analyses)?,
            Operation::ProfiledOverlap {
                fragments,
                options,
                backbone_fragment,
                ..
            }
            | Operation::HomologyAssembly {
                fragments,
                options,
                backbone_fragment,
                ..
            }
            | Operation::HomologyAnnealing {
                fragments,
                options,
                backbone_fragment,
                ..
            } => assembly::overlap(
                plan,
                report,
                index,
                fragments,
                options.method,
                *backbone_fragment,
            )?,
            Operation::GoldenGate {
                templates, options, ..
            }
            | Operation::SelectedGoldenGate {
                templates, options, ..
            } => assembly::golden_gate(plan, report, index, templates, options.enzyme)?,
            Operation::CatalogDigest {
                template,
                selection,
                conditions,
                ..
            }
            | Operation::CheckedDigest {
                template,
                selection,
                conditions,
                ..
            } => restriction::digest(
                plan,
                report,
                index,
                template,
                selection,
                conditions.as_ref(),
                settings,
            )?,
            Operation::Digest {
                template, enzymes, ..
            } => restriction::named_digest(plan, report, index, template, enzymes, settings)?,
            Operation::StagedDigest { template, request } => {
                stages.extend(restriction::staged(
                    plan, report, index, template, request, settings,
                )?);
                continue;
            }
            Operation::TreatEnds {
                template,
                treatment,
            } => ends::treatment(plan, report, index, template, *treatment, settings)?,
            Operation::RepairEnds { template, method } => {
                ends::repair(plan, report, index, template, *method)?
            }
            Operation::Ligate { fragments, .. } => {
                ends::ligation(plan, report, index, fragments, settings)?
            }
            Operation::Tail3Prime { template, base } => {
                ends::tail(plan, report, index, template, *base, settings)?
            }
            Operation::AnnealOligos { top, bottom, .. } => {
                ends::anneal(plan, report, index, top, bottom)?
            }
            Operation::ReconstructRunProduct { template, .. }
            | Operation::ReconstructMaterial { template, .. } => {
                let mut stage = Stage::new(index, "Use prepared DNA");
                stage.instructions.push(format!(
                    "Use {}.",
                    source_name(plan, report, template, index)
                ));
                stage
            }
            Operation::DeclareSourceModifications { .. }
            | Operation::DeclareSourceTermini { .. } => continue,
            Operation::RecombineReference { .. }
            | Operation::MultiSiteRecombineReference { .. }
            | Operation::PhysicalRecombine { .. } => kits::gateway(plan, report, index, operation)?,
            Operation::Topo {
                sources, request, ..
            }
            | Operation::CheckedTopo {
                sources, request, ..
            } => {
                stages.extend(kits::topo(
                    plan, report, index, sources, request, &analyses,
                )?);
                continue;
            }
            Operation::TopoActions { .. } => Stage::unsupported(
                index,
                "TOPO processing",
                "Use the declared processing reagents for this custom TOPO graph.",
            ),
            Operation::Overlap { .. } => Stage::unsupported(
                index,
                "Overlap assembly",
                "Choose a Gibson or HiFi reagent profile for this assembly.",
            ),
            Operation::OverlapExtension { .. } => Stage::unsupported(
                index,
                "Overlap-extension PCR",
                "Add the overlap-extension reaction setup and cycling program.",
            ),
            Operation::ResectThreePrime { .. } => Stage::unsupported(
                index,
                "3′ end processing",
                "Add the enzyme and reaction conditions for this resection.",
            ),
        };
        let name = |source: &Source| source_name(plan, report, source, index);
        let parts = |sources: Vec<&Source>| {
            sources
                .into_iter()
                .map(name)
                .collect::<Vec<_>>()
                .join(" + ")
        };
        match operation {
            Operation::Pcr { .. } | Operation::PcrWithMismatches { .. } => (),
            Operation::ProfiledOverlap {
                fragments, options, ..
            }
            | Operation::HomologyAssembly {
                fragments, options, ..
            }
            | Operation::HomologyAnnealing {
                fragments, options, ..
            } => {
                let method = match options.method {
                    crate::cloning::overlap::profiles::OverlapMethod::Gibson => "Gibson assembly",
                    crate::cloning::overlap::profiles::OverlapMethod::HiFi => "HiFi assembly",
                    crate::cloning::overlap::profiles::OverlapMethod::InFusion => {
                        "In-Fusion assembly"
                    }
                };
                stage.title = format!(
                    "{method} of {}",
                    parts(fragments.iter().map(|f| &f.source).collect())
                );
            }
            Operation::GoldenGate { templates, .. }
            | Operation::SelectedGoldenGate { templates, .. } => {
                stage.title = format!(
                    "Golden Gate assembly of {}",
                    parts(templates.iter().collect())
                )
            }
            Operation::Topo { .. }
            | Operation::CheckedTopo { .. }
            | Operation::TopoActions { .. } => {
                stage.title = format!("TOPO cloning of {}", plan.name)
            }
            Operation::RecombineReference { .. }
            | Operation::MultiSiteRecombineReference { .. }
            | Operation::PhysicalRecombine { .. } => {
                stage.title = format!("Recombination for {}", plan.name)
            }
            Operation::Ligate { fragments, .. } => {
                stage.title = format!(
                    "Ligation of {}",
                    parts(fragments.iter().map(|f| &f.source).collect())
                )
            }
            Operation::Digest { template, .. }
            | Operation::CatalogDigest { template, .. }
            | Operation::CheckedDigest { template, .. } => {
                stage.title = format!("Digest of {}", name(template))
            }
            Operation::TreatEnds {
                template,
                treatment,
            } => {
                stage.title = format!(
                    "{} {}",
                    if *treatment == crate::chemistry::EndTreatment::Phosphorylate {
                        "Phosphorylate"
                    } else {
                        "Dephosphorylate"
                    },
                    name(template)
                )
            }
            Operation::RepairEnds { template, .. } => {
                stage.title = format!("Repair ends of {}", name(template))
            }
            Operation::Tail3Prime { template, .. } => {
                stage.title = format!("Add 3′ tails to {}", name(template))
            }
            Operation::AnnealOligos { top, bottom, .. } => {
                stage.title = format!("Anneal {}", parts(vec![top, bottom]))
            }
            _ => (),
        }
        stages.push(stage);
        let parental = match operation {
            Operation::Pcr {
                parental_template_treatment,
                ..
            } => parental_template_treatment.as_ref(),
            _ => None,
        };
        if let Some(treatment) = parental {
            stages.push(restriction::parental_treatment(
                plan, report, index, treatment, settings,
            )?);
        }
    }
    if stages.len() > 512 {
        return Err(Error::TooLarge);
    }
    Ok(LabProtocol { stages })
}
