//! Explicit whole-template, whole-amplicon and isolated-substrate reaction inputs.
//! The final native enumeration is captured once, including failed probe selection.
use crate::{
    chemistry::EndTreatment,
    cloning::{
        assembly::recipe::{self as assembly_recipe, FragmentSpec, Preparation},
        golden_gate::{
            self, GoldenGateOptions, GoldenGateReport,
            prepared::{Assessment, Selection, SelectionReport},
        },
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    verification::{self, evidence::VerificationReport},
};
use collagene_model::{Alphabet, Error, Molecule};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
pub const ENGINE_VERSION: &str = "golden-gate-reaction-2";
macro_rules! dto{($($t:tt)*)=>{#[derive(Clone,Debug,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($t)*};}
dto! {pub enum Substrate{WholeSource{#[serde(deserialize_with="crate::encoding::required_option")]#[cfg_attr(feature="json-schema",schemars(required))]origin:Option<crate::material::run::MaterialOrigin>},Prepared{preparation:Preparation,treatment:Option<EndTreatment>}}}
dto! {pub struct Row{pub role:String,pub input_id:String,pub substrate:Substrate,#[serde(deserialize_with="crate::encoding::required_option")]#[cfg_attr(feature="json-schema",schemars(required))]pub generation:Option<crate::chemistry::tracked_duplex::GenerationAssumptions>}}
dto! {pub struct Request{
 pub name:String,pub rows:Vec<Row>,pub options:GoldenGateOptions,
 #[serde(deserialize_with="crate::encoding::required_option")]
 #[cfg_attr(feature="json-schema",schemars(required))]
 pub standard:Option<crate::cloning::assembly::standards::declaration::Declaration>
}}
dto! {pub struct Material{pub index:usize,pub role:String,pub input_id:String,pub source:Source}}
dto! {pub struct Report{pub context_revision:String,pub request:Request,pub target:Molecule,pub probe_plan:DesignPlan,pub materials:Vec<Material>,pub verification:VerificationReport,#[cfg_attr(feature="json-schema",schemars(with="serde_json::Value"))]pub pool:Option<GoldenGateReport>,pub assessments:Vec<Assessment>,pub warnings:Vec<String>}}
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("Golden Gate reaction: {s}"))
}
fn token(s: &str, n: usize) -> bool {
    !s.is_empty() && s.len() <= n && !s.chars().any(char::is_control)
}
fn options(o: &GoldenGateOptions) -> Result<(), Error> {
    if o.min_fragments == 0
        || o.min_fragments > o.max_fragments
        || o.max_fragments > 32
        || o.max_products == 0
        || o.max_products > 1000
        || o.max_states == 0
        || o.max_states > 1_000_000
    {
        return Err(bad("invalid finite fragment/product/state limits"));
    }
    Ok(())
}
fn specs(r: &Request) -> Vec<FragmentSpec> {
    r.rows
        .iter()
        .filter_map(|row| match &row.substrate {
            Substrate::WholeSource { .. } => None,
            Substrate::Prepared { preparation, .. } => Some(FragmentSpec {
                role: row.role.clone(),
                input_id: row.input_id.clone(),
                preparation: preparation.clone(),
                reverse: false,
                generation: row.generation.clone(),
            }),
        })
        .collect()
}
pub fn material_origins(
    r: &Request,
) -> Vec<(&str, &str, crate::material::capsule::MaterialOriginRef<'_>)> {
    use crate::material::{capsule::MaterialOriginRef, run::MaterialOrigin};
    r.rows
        .iter()
        .filter_map(|row| {
            let origin = match &row.substrate {
                Substrate::WholeSource {
                    origin: Some(MaterialOrigin::Run(c)),
                } => MaterialOriginRef::Run(c),
                Substrate::WholeSource {
                    origin: Some(MaterialOrigin::Derived(c)),
                } => MaterialOriginRef::Derived(c),
                Substrate::Prepared {
                    preparation: Preparation::FromRun { origin, .. },
                    ..
                } => MaterialOriginRef::Run(origin),
                Substrate::Prepared {
                    preparation: Preparation::FromDerived { origin, .. },
                    ..
                } => MaterialOriginRef::Derived(origin),
                _ => return None,
            };
            Some((row.role.as_str(), row.input_id.as_str(), origin))
        })
        .collect()
}
pub fn preflight(
    inputs: &[(&str, &Molecule)],
    target: &Molecule,
    r: &Request,
) -> Result<(), Error> {
    if let Some(standard) = &r.standard {
        standard.validate()?;
    }

    options(&r.options)?;
    if inputs.is_empty()
        || inputs.len() > 32
        || r.rows.is_empty()
        || r.rows.len() > 32
        || !token(&r.name, 1024)
    {
        return Err(bad("choose1..32 bound inputs and explicit reaction roles"));
    }
    crate::material::capsule::material_capsules_preflight(
        material_origins(r).into_iter().map(|(_, _, origin)| origin),
    )?;
    let mut models = inputs.iter().map(|(_, m)| *m).collect::<Vec<_>>();
    models.push(target);
    collagene_model::bounds::model_preflight(&models)?;
    let mut bases = 0usize;
    let mut ids = BTreeSet::new();
    for (id, m) in inputs {
        if !token(id, 128) || !ids.insert(*id) {
            return Err(bad("invalid/duplicate original input ID"));
        }
        m.validate()?;
        if m.sequence.alphabet() != Alphabet::Dna {
            return Err(bad("reaction inputs must be DNA"));
        }
        bases = bases.checked_add(m.sequence.len()).ok_or(Error::TooLarge)?;
    }
    target.validate()?;
    if target.sequence.alphabet() != Alphabet::Dna
        || bases
            .checked_add(target.sequence.len())
            .is_none_or(|n| n > 8 << 20)
    {
        return Err(Error::TooLarge);
    }
    let mut roles = BTreeSet::new();
    for row in &r.rows {
        if !token(&row.role, 128)
            || !roles.insert(&row.role)
            || !ids.contains(row.input_id.as_str())
        {
            return Err(bad("invalid/duplicate role or missing original input"));
        }
    }
    crate::encoding::bounded_json::hash(r)?;
    for row in &r.rows {
        if let Substrate::WholeSource { origin } = &row.substrate {
            if origin.is_some() && row.generation.is_some() {
                return Err(bad(
                    "Saved whole-source material cannot receive new original-generation declarations",
                ));
            }
            if let Some(origin) = origin {
                let source = inputs
                    .iter()
                    .find(|(id, _)| *id == row.input_id)
                    .ok_or_else(|| bad("whole source missing"))?
                    .1;
                if origin.event().revision != source.revision() {
                    return Err(bad("whole saved origin differs from exact source revision"));
                }
            }
        }
    }
    let prepared = specs(r);
    if !prepared.is_empty() {
        assembly_recipe::preparation_source_preflight(inputs, target, &r.name, &prepared)?;
    }
    crate::encoding::bounded_json::hash(&(inputs, target, r))?;
    Ok(())
}
pub fn inspect_revision(
    inputs: &[PlanInput],
    target: &Molecule,
    r: &Request,
) -> Result<String, Error> {
    preflight(
        &inputs
            .iter()
            .map(|i| (i.id.as_str(), &i.molecule))
            .collect::<Vec<_>>(),
        target,
        r,
    )?;
    for i in inputs {
        if i.revision != i.molecule.revision() {
            return Err(bad("original source revision changed"));
        }
    }
    crate::encoding::bounded_json::hash(&(
        ENGINE_VERSION,
        inputs
            .iter()
            .map(|i| (&i.id, &i.revision))
            .collect::<Vec<_>>(),
        target.revision(),
        r,
    ))
}
fn compile(
    inputs: &[PlanInput],
    target: &Molecule,
    r: &Request,
) -> Result<(DesignPlan, Vec<Material>), Error> {
    let prepared = specs(r);
    let (mut steps, prepared_rows) = if prepared.is_empty() {
        (vec![], vec![])
    } else {
        let c = assembly_recipe::compile_preparations(
            inputs,
            target,
            &r.name,
            &prepared,
            assembly_recipe::CleavagePolicy::PositionalChecked,
        )?;
        (c.steps, c.rows)
    };
    let mut materials = Vec::with_capacity(r.rows.len());
    let mut first_steps = Vec::with_capacity(r.rows.len());
    for (index, row) in r.rows.iter().enumerate() {
        let mut source = match &row.substrate {
            Substrate::WholeSource { origin } => {
                let template = Source::Input(row.input_id.clone());
                let op = match origin {
                    Some(crate::material::run::MaterialOrigin::Run(origin)) => {
                        Some(Operation::ReconstructRunProduct {
                            template: template.clone(),
                            origin: origin.clone(),
                        })
                    }
                    Some(crate::material::run::MaterialOrigin::Derived(origin)) => {
                        Some(Operation::ReconstructMaterial {
                            template: template.clone(),
                            origin: origin.clone(),
                        })
                    }
                    None => row.generation.as_ref().map(|assumptions| {
                        Operation::DeclareSourceModifications {
                            template: template.clone(),
                            assumptions: assumptions.clone(),
                        }
                    }),
                };
                if let Some(op) = op {
                    let i = steps.len();
                    steps.push(op);
                    Source::Step(i)
                } else {
                    template
                }
            }
            Substrate::Prepared { .. } => prepared_rows
                .iter()
                .find(|p| p.role == row.role)
                .ok_or_else(|| bad("compiled preparation role missing"))?
                .prepared_source
                .clone(),
        };
        let first_step = match &row.substrate {
            Substrate::WholeSource { .. } => match &source {
                Source::Step(index) => Some(*index),
                Source::Input(_) => None,
            },
            Substrate::Prepared { .. } => prepared_rows
                .iter()
                .find(|prepared| prepared.role == row.role)
                .and_then(|prepared| prepared.preparation_step),
        };
        first_steps.push(first_step);
        if let Substrate::Prepared {
            treatment: Some(treatment),
            ..
        } = &row.substrate
        {
            steps.push(Operation::TreatEnds {
                template: source,
                treatment: *treatment,
            });
            source = Source::Step(steps.len() - 1);
        }
        materials.push(Material {
            index,
            role: row.role.clone(),
            input_id: row.input_id.clone(),
            source,
        });
    }
    steps.push(Operation::GoldenGate {
        templates: materials.iter().map(|m| m.source.clone()).collect(),
        options: r.options.clone(),
        candidate_index: 0,
    });
    let standard = r.standard.clone();
    let mut plan = DesignPlan {
        standard,
        name: r.name.clone(),
        inputs: inputs.to_vec(),
        target_revision: target.revision(),
        steps,
    };
    plan.bind_standard_contexts(materials.iter().zip(&first_steps).map(|(row, first_step)| {
        crate::cloning::assembly::standards::declaration::CompiledRole {
            role: &row.role,
            prepared_source: &row.source,
            first_step: *first_step,
        }
    }))?;
    Ok((plan, materials))
}
/// Compile explicit reaction intent without enumerating or accepting imported reports.
/// Native verification must check both keys against its own fresh enumeration.
pub fn compile_selected(
    inputs: &[PlanInput],
    target: &Molecule,
    r: &Request,
    selection: &Selection,
) -> Result<DesignPlan, Error> {
    if selection.context_revision != inspect_revision(inputs, target, r)?
        || selection.candidate_index >= r.options.max_products
        || [
            &selection.directed_sequence_key,
            &selection.physical_sequence_key,
        ]
        .iter()
        .any(|key| {
            key.len() != 64
                || !key
                    .bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        })
    {
        return Err(bad(
            "selection context, bounded index or candidate keys changed",
        ));
    }
    let (mut plan, _) = compile(inputs, target, r)?;
    let Some(Operation::GoldenGate {
        templates, options, ..
    }) = plan.steps.pop()
    else {
        return Err(bad("compiled reaction operation missing"));
    };
    plan.steps.push(Operation::SelectedGoldenGate {
        templates,
        options,
        candidate_index: selection.candidate_index,
        directed_sequence_key: selection.directed_sequence_key.clone(),
        physical_sequence_key: selection.physical_sequence_key.clone(),
    });
    Ok(plan)
}
fn matches(
    plan: &DesignPlan,
    duplex: &crate::chemistry::Duplex,
    target: &Molecule,
) -> Result<bool, Error> {
    let m = Molecule::dna("candidate comparison", duplex.top.as_str(), duplex.topology)?;
    Ok(verification::engine::plan_target_matches(plan, &m, target))
}
fn assessments(
    plan: &DesignPlan,
    target: &Molecule,
    pool: &GoldenGateReport,
) -> Result<Vec<Assessment>, Error> {
    pool.candidates
        .iter()
        .enumerate()
        .map(|(candidate_index, c)| {
            let mut roles = BTreeSet::new();
            for p in &c.path {
                roles.insert(
                    pool.fragments
                        .get(p.fragment)
                        .ok_or_else(|| bad("candidate path fragment missing"))?
                        .source_index,
                );
            }
            Ok(Assessment {
                candidate_index,
                directed_sequence_key: c.directed_sequence_key.clone(),
                physical_sequence_key: c.physical_sequence_key.clone(),
                target_matches: matches(plan, &c.duplex, target)?,
                source_roles: roles.into_iter().collect(),
            })
        })
        .collect()
}
pub fn inspect(inputs: &[PlanInput], target: &Molecule, r: &Request) -> Result<Report, Error> {
    let context_revision = inspect_revision(inputs, target, r)?;
    let (probe_plan, materials) = compile(inputs, target, r)?;
    let verification::engine::Evaluation {
        report: verification,
        golden_gate: pool,
        ..
    } = verification::engine::verify_with_tracked(&probe_plan, target);
    let assessments = pool
        .as_ref()
        .map(|p| assessments(&probe_plan, target, p))
        .transpose()?
        .unwrap_or_default();
    let report=Report{context_revision:context_revision.clone(),request:r.clone(),target:target.clone(),probe_plan,materials,verification,pool,assessments,warnings:vec![
        "Each declared role contributes one actual reaction substrate. WholeSource includes the complete original circular/linear DNA; Prepared ExactPcr includes the complete amplicon, without discarding flanking digest fragments. Other explicit preparations may intentionally select isolated material.".into(),
        "The probe plan uses index0 only to collect preparation and enumeration diagnostics. Its target assessment is not an automatic choice or saved candidate. Select an exact path and freshly verify the selected plan.".into(),
        "Complete cleavage and the finite one-copy/orientation limits are assumptions, not kinetic cycling, repeated-copy stoichiometry, methylation clearance, real-mixture exhaustiveness or experimental yield. Carryover is reported separately from newly assembled products.".into()]};
    report.validate_binding(&context_revision)?;
    Ok(report)
}
impl Report {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.verification.validate_documentary()?;
        self.verification.validate_for_plan(&self.probe_plan)?;
        let actual = inspect_revision(&self.probe_plan.inputs, &self.target, &self.request)?;
        if expected != actual || self.context_revision != actual {
            return Err(bad("reaction context changed"));
        }
        let (plan, materials) = compile(&self.probe_plan.inputs, &self.target, &self.request)?;
        if crate::encoding::bounded_json::hash(&plan)?
            != crate::encoding::bounded_json::hash(&self.probe_plan)?
            || crate::encoding::bounded_json::hash(&materials)?
                != crate::encoding::bounded_json::hash(&self.materials)?
            || self.verification.plan_revision != crate::planning::plan::DesignPlan::revision(&plan)
            || self.verification.target_revision != self.target.revision()
            || self.verification.engine_version != verification::ENGINE_VERSION
            || self.verification.planned_steps != plan.steps.len()
        {
            return Err(bad("reaction plan/preparation receipt changed"));
        }
        for product in self
            .verification
            .steps
            .iter()
            .filter_map(|step| step.product.as_ref())
        {
            collagene_model::bounds::model_preflight(&[product])?;
            product.validate()?;
            if product.metadata.get("plan_revision") != Some(&self.verification.plan_revision) {
                return Err(bad("preparation product belongs to another plan"));
            }
        }
        if let Some(pool) = &self.pool {
            if pool.model != golden_gate::MODEL
                || crate::encoding::bounded_json::hash(&pool.options)?
                    != crate::encoding::bounded_json::hash(&self.request.options)?
                || pool.sources.len() != materials.len()
                || pool.fragments.len() > 128
                || pool.candidates.len() > self.request.options.max_products
                || pool.states_examined > self.request.options.max_states + 1
                || pool.exhaustive_mixture_search
                || self
                    .verification
                    .steps
                    .iter()
                    .take(plan.steps.len().saturating_sub(1))
                    .any(|step| {
                        step.state != crate::verification::evidence::StepState::Reconstructed
                            || step.product.is_none()
                    })
            {
                return Err(bad("reaction enumeration scope changed"));
            }
            for (index, (material, s)) in materials.iter().zip(&pool.sources).enumerate() {
                let actual = match &material.source {
                    Source::Input(id) => {
                        &plan
                            .inputs
                            .iter()
                            .find(|i| &i.id == id)
                            .ok_or_else(|| bad("reaction original missing"))?
                            .molecule
                    }
                    Source::Step(i) => self
                        .verification
                        .product(*i)
                        .ok_or_else(|| bad("actual preparation missing"))?,
                };
                if s.source_index != index || s.revision != actual.revision() {
                    return Err(bad(
                        "reaction substrate revision differs from its actual source",
                    ));
                }
            }
            for f in &pool.fragments {
                f.duplex.validate()?;
                if f.source_index >= materials.len()
                    || f.source_revision != pool.sources[f.source_index].revision
                {
                    return Err(bad("reaction fragment source changed"));
                }
            }
            let mut stable = BTreeSet::new();
            for c in &pool.candidates {
                c.duplex.validate()?;
                if c.restriction_site_free != c.recut_sites.is_empty()
                    || (c.duplex.topology == collagene_model::Topology::Circular)
                        != self.request.options.circular
                {
                    return Err(bad("reaction candidate topology or recut scope changed"));
                }
                if c.restriction_site_free {
                    stable.insert(&c.physical_sequence_key);
                }
                let (directed, physical) = golden_gate::sequence_keys(&c.duplex)?;
                if c.directed_sequence_key != directed
                    || c.physical_sequence_key != physical
                    || c.path.len() < self.request.options.min_fragments
                    || c.path.len() > self.request.options.max_fragments
                {
                    return Err(bad("reaction candidate identity or path scope changed"));
                }
                let mut used = BTreeSet::new();
                for p in &c.path {
                    if p.fragment >= pool.fragments.len()
                        || !used.insert(p.fragment)
                        || p.reverse && !self.request.options.both_orientations
                    {
                        return Err(bad("reaction path violates one-copy/orientation scope"));
                    }
                }
            }
            if stable.len() != pool.stable_physical_product_count
                || pool.carryover_sources.iter().any(|i| *i >= materials.len())
                || pool.enumeration_complete && !pool.truncation_reasons.is_empty()
            {
                return Err(bad("reaction completeness or carryover scope changed"));
            }
            if crate::encoding::bounded_json::hash(&self.assessments)?
                != crate::encoding::bounded_json::hash(&assessments(&plan, &self.target, pool)?)?
            {
                return Err(bad("reaction candidate assessments changed"));
            }
        } else if !self.assessments.is_empty() {
            return Err(bad("withheld reaction cannot retain candidate assessments"));
        }
        if self.warnings.len() > 64 || self.warnings.iter().any(|w| w.len() > 8192) {
            return Err(Error::TooLarge);
        }
        crate::encoding::bounded_json::hash(self)?;
        Ok(())
    }
}
fn selected_plan(report: &Report, s: &Selection) -> Result<DesignPlan, Error> {
    report.validate_binding(&s.context_revision)?;
    let c = report
        .pool
        .as_ref()
        .and_then(|p| p.candidates.get(s.candidate_index))
        .ok_or_else(|| bad("reaction candidate unavailable"))?;
    if c.directed_sequence_key != s.directed_sequence_key
        || c.physical_sequence_key != s.physical_sequence_key
        || !c.restriction_site_free
    {
        return Err(bad("candidate keys changed or recognition sites remain"));
    }
    let mut plan = report.probe_plan.clone();
    let Some(Operation::GoldenGate {
        candidate_index, ..
    }) = plan.steps.last_mut()
    else {
        return Err(bad("final reaction operation missing"));
    };
    *candidate_index = s.candidate_index;
    Ok(plan)
}
pub fn selection_revision(report: &Report, s: &Selection) -> Result<String, Error> {
    crate::encoding::bounded_json::hash(&(
        "prepared-golden-gate-selection-1",
        &report.context_revision,
        s,
        selected_plan(report, s)?,
    ))
}
pub fn select(report: &Report, s: &Selection) -> Result<SelectionReport, Error> {
    let plan = selected_plan(report, s)?;
    let context_revision = crate::encoding::bounded_json::hash(&(
        "prepared-golden-gate-selection-1",
        &report.context_revision,
        s,
        &plan,
    ))?;
    let selected=SelectionReport{context_revision:context_revision.clone(),parent_context:report.context_revision.clone(),selection:s.clone(),plan,warnings:vec!["Unverified whole-reaction candidate. All original source and explicit preparation steps remain bound. Fresh native verification must reconstruct this exact candidate; target correspondence is not a laboratory or uniqueness verdict.".into()]};
    selected.validate_binding(&context_revision)?;
    Ok(selected)
}
