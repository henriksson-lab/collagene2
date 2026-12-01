//! Finite Golden Gate alternatives from the same fresh preparation verifier pass.
//! Serialized summaries and pool duplexes never restore source physical authority.
use crate::{
    cloning::{
        assembly::recipe as assembly_recipe,
        golden_gate::{self, GoldenGateOptions, GoldenGateReport},
        ligation::recipe as ligation_recipe,
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    verification,
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
pub const ENGINE_VERSION: &str = "prepared-golden-gate-2";
macro_rules! dto{($($t:tt)*)=>{#[derive(Clone,Debug,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($t)*};}
dto! {pub struct Request {pub recipe:ligation_recipe::Recipe,pub options:GoldenGateOptions}}
dto! {pub struct Assessment {pub candidate_index:usize,pub directed_sequence_key:String,pub physical_sequence_key:String,pub target_matches:bool,pub source_roles:Vec<usize>}}
dto! {pub struct Report {pub context_revision:String,pub request:Request,pub target:Molecule,pub preview:ligation_recipe::Preview,pub missing_physical:Vec<usize>,#[cfg_attr(feature="json-schema",schemars(with="serde_json::Value"))] pub pool:Option<GoldenGateReport>,pub assessments:Vec<Assessment>,pub warnings:Vec<String>}}
dto! {pub struct Selection {pub context_revision:String,pub candidate_index:usize,pub directed_sequence_key:String,pub physical_sequence_key:String}}
dto! {pub struct SelectionReport {pub context_revision:String,pub parent_context:String,pub selection:Selection,pub plan:DesignPlan,pub warnings:Vec<String>}}
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("prepared Golden Gate: {s}"))
}
fn hex(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
pub fn material_origins(
    r: &Request,
) -> Vec<(&str, &str, crate::material::capsule::MaterialOriginRef<'_>)> {
    r.recipe
        .fragments
        .iter()
        .filter_map(|f| {
            let origin = match &f.source.preparation {
                assembly_recipe::Preparation::FromRun { origin, .. } => {
                    crate::material::capsule::MaterialOriginRef::Run(origin)
                }
                assembly_recipe::Preparation::FromDerived { origin, .. } => {
                    crate::material::capsule::MaterialOriginRef::Derived(origin)
                }
                _ => return None,
            };
            Some((f.source.role.as_str(), f.source.input_id.as_str(), origin))
        })
        .collect()
}
pub fn preflight(
    inputs: &[(&str, &Molecule)],
    target: &Molecule,
    r: &Request,
) -> Result<(), Error> {
    r.options.validate()?;
    if inputs.is_empty()
        || inputs.len() > 32
        || r.recipe.fragments.is_empty()
        || r.recipe.fragments.len() > 32
    {
        return Err(Error::TooLarge);
    }
    ligation_recipe::source_preflight(inputs, target, &r.recipe)?;
    crate::encoding::bounded_json::hash(&(inputs, target, r))?;
    Ok(())
}
pub fn source_preflight(
    inputs: &[(&str, &Molecule)],
    target: &Molecule,
    r: &Request,
) -> Result<(), Error> {
    preflight(inputs, target, r)
}
pub fn inspect_revision(
    inputs: &[PlanInput],
    target: &Molecule,
    r: &Request,
) -> Result<String, Error> {
    if inputs.len() > 32 {
        return Err(Error::TooLarge);
    }
    preflight(
        &inputs
            .iter()
            .map(|i| (i.id.as_str(), &i.molecule))
            .collect::<Vec<_>>(),
        target,
        r,
    )?;
    for i in inputs {
        if i.revision != crate::encoding::bounded_json::hash(&i.molecule)? {
            return Err(bad("original input revision changed"));
        }
    }
    crate::encoding::bounded_json::hash(&(
        ENGINE_VERSION,
        inputs
            .iter()
            .map(|i| (&i.id, &i.revision))
            .collect::<Vec<_>>(),
        crate::encoding::bounded_json::hash(target)?,
        r,
    ))
}
fn roles(pool: &GoldenGateReport, candidate: usize) -> Result<Vec<usize>, Error> {
    let mut result = Vec::new();
    let mut seen = BTreeSet::new();
    for part in &pool
        .candidates
        .get(candidate)
        .ok_or_else(|| bad("candidate is unavailable"))?
        .path
    {
        let source = pool
            .fragments
            .get(part.fragment)
            .ok_or_else(|| bad("pool fragment index is unavailable"))?
            .source_index;
        if seen.insert(source) {
            result.push(source);
        }
    }
    Ok(result)
}
fn target_matches(plan: &DesignPlan, duplex: &crate::chemistry::Duplex, target: &Molecule) -> bool {
    // Readonly reference view for the existing coordinate comparison only. This is
    // never fed back as a physical substrate, preparation, target or simulated input.
    let reference = Molecule {
        name: "Candidate reference comparison".into(),
        sequence: duplex.top.clone(),
        topology: duplex.topology,
        features: vec![],
        metadata: BTreeMap::new(),
        original_genbank: None,
    };
    verification::engine::plan_target_matches(plan, &reference, target)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect(inputs: &[PlanInput], target: &Molecule, r: &Request) -> Result<Report, Error> {
    let context_revision = inspect_revision(inputs, target, r)?;
    let mut budget = crate::chemistry::tracked_duplex::CleavageBudget::new(100_000_000)?;
    let (preview, physical) = ligation_recipe::preview_with_tracked(
        inputs,
        target,
        &r.recipe,
        assembly_recipe::CleavagePolicy::PositionalChecked,
        &mut budget,
    )?;
    let missing_physical = (0..r.recipe.fragments.len())
        .filter(|i| {
            preview.prepared.get(*i).is_none_or(Option::is_none)
                || physical.get(*i).is_none_or(Option::is_none)
        })
        .collect::<Vec<_>>();
    let pool = if preview.preparation_complete && missing_physical.is_empty() {
        // This branch has every original row. Never compact sparse preparations.
        let references = preview
            .prepared
            .iter()
            .map(|m| {
                m.as_ref()
                    .ok_or_else(|| bad("complete original-row reference unavailable"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        collagene_model::bounds::model_preflight(&references)?;
        crate::encoding::bounded_json::preflight(&references, 32 * 1024 * 1024)?;
        let references = references.into_iter().cloned().collect::<Vec<_>>();
        let substrates = physical
            .into_iter()
            .map(|d| d.ok_or_else(|| bad("fresh prepared physical state unavailable")))
            .collect::<Result<Vec<_>, _>>()?;
        Some(
            golden_gate::simulate_tracked(&references, &substrates, &r.options, None, &mut budget)?
                .report,
        )
    } else {
        None
    };
    let mut assessments = Vec::new();
    if let Some(pool) = &pool {
        for (i, c) in pool.candidates.iter().enumerate() {
            assessments.push(Assessment {
                candidate_index: i,
                directed_sequence_key: c.directed_sequence_key.clone(),
                physical_sequence_key: c.physical_sequence_key.clone(),
                target_matches: target_matches(&preview.compiled.plan, &c.duplex, target),
                source_roles: roles(pool, i)?,
            });
        }
    }
    let mut warnings=vec!["Finite prepared-pool alternatives use actual private duplexes from the same fresh preparation pass. Ordered ligation and independent target correspondence do not establish a unique mixture outcome or experimental success.".into(),"both_orientations=false refers to the raw stored prepared substrates, not the ordered recipe's reverse flags. All source roles and all reported candidate paths, including subsets, self-products and recuttable products, remain visible.".into(),"Complete cleavage, tracked modification uncertainty and every originating verifier limitation still apply. No serialized endpoint summary restores physical substrate state; selection produces an unverified native operation requiring fresh verification.".into()];
    warnings.push("Pool scope is the explicitly selected prepared roles after any requested digest isolation, repair and treatment. Discarded digest fragments and uncut original-source/amplicon material are not automatically included. This is not a complete one-pot original reaction/carryover model; reported carryover refers only to these prepared substrates.".into());
    if pool.is_none() {
        warnings.push("Pool withheld: one or more requested preparations or actual physical duplex states are unavailable. No available subset was silently simulated as the complete requested pool.".into());
    }
    let result = Report {
        context_revision: context_revision.clone(),
        request: r.clone(),
        target: target.clone(),
        preview,
        missing_physical,
        pool,
        assessments,
        warnings,
    };
    result.validate_binding(&context_revision)?;
    Ok(result)
}
fn texts(v: &[String]) -> Result<(), Error> {
    if v.len() > 10_000 || v.iter().any(|s| s.len() > 8192) {
        return Err(Error::TooLarge);
    }
    Ok(())
}
fn pool_guard(report: &Report, pool: &GoldenGateReport) -> Result<(), Error> {
    let sources = report
        .preview
        .prepared
        .iter()
        .map(|source| {
            source
                .as_ref()
                .ok_or_else(|| bad("pool source original row is unavailable"))
        })
        .collect::<Result<Vec<_>, Error>>()?;
    pool.validate_sources(&sources, &report.request.options)
}

impl Report {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        if !hex(expected) || self.context_revision != expected {
            return Err(bad("inspection context changed"));
        }
        collagene_model::bounds::model_preflight(&[&self.target])?;
        self.target.validate()?;
        let inputs = &self.preview.compiled.plan.inputs;
        if self.preview.verification.target_revision
            != crate::encoding::bounded_json::hash(&self.target)?
            || inspect_revision(inputs, &self.target, &self.request)? != self.context_revision
        {
            return Err(bad("actual source/target/request binding changed"));
        }
        self.preview
            .validate_binding(&ligation_recipe::preview_revision(
                inputs,
                &self.target,
                &self.request.recipe,
                assembly_recipe::CleavagePolicy::PositionalChecked,
            )?)?;
        let expected_compiled = ligation_recipe::compile(
            inputs,
            &self.target,
            &self.request.recipe,
            assembly_recipe::CleavagePolicy::PositionalChecked,
        )?;
        if crate::encoding::bounded_json::hash(&expected_compiled)?
            != crate::encoding::bounded_json::hash(&self.preview.compiled)?
        {
            return Err(bad(
                "ordered preview no longer compiles from its declared original-source recipe",
            ));
        }
        let n = self.request.recipe.fragments.len();
        let mut missing = BTreeSet::new();
        for i in &self.missing_physical {
            if *i >= n || !missing.insert(*i) {
                return Err(bad("invalid missing-physical role index"));
            }
        }
        for i in 0..n {
            if (self.preview.prepared.get(i).is_none_or(Option::is_none)
                || self.preview.physical.get(i).is_none_or(Option::is_none))
                != missing.contains(&i)
            {
                return Err(bad(
                    "missing physical roles disagree with the original-row-indexed fresh preparation",
                ));
            }
        }
        match &self.pool {
            None => {
                if missing.is_empty() && self.preview.preparation_complete
                    || !self.assessments.is_empty()
                {
                    return Err(bad(
                        "withheld pool has no missing preparation or contains invented assessments",
                    ));
                }
            }
            Some(pool) => {
                if !missing.is_empty()
                    || !self.preview.preparation_complete
                    || self.assessments.len() != pool.candidates.len()
                {
                    return Err(bad(
                        "partial preparations cannot be substituted for the complete requested pool",
                    ));
                }
                pool_guard(self, pool)?;
                for (i, a) in self.assessments.iter().enumerate() {
                    let c = &pool.candidates[i];
                    if a.candidate_index != i
                        || a.directed_sequence_key != c.directed_sequence_key
                        || a.physical_sequence_key != c.physical_sequence_key
                        || a.source_roles != roles(pool, i)?
                        || a.target_matches
                            != target_matches(&self.preview.compiled.plan, &c.duplex, &self.target)
                    {
                        return Err(bad(
                            "candidate assessment changed its reference, source roles or target correspondence",
                        ));
                    }
                }
            }
        }
        texts(&self.warnings)?;
        crate::encoding::bounded_json::hash(self)?;
        Ok(())
    }
}
fn selected_plan(report: &Report, selection: &Selection) -> Result<DesignPlan, Error> {
    report.validate_binding(&selection.context_revision)?;
    if !hex(&selection.directed_sequence_key) || !hex(&selection.physical_sequence_key) {
        return Err(bad("exact candidate sequence keys are required"));
    }
    let pool = report
        .pool
        .as_ref()
        .ok_or_else(|| bad("prepared pool is withheld"))?;
    let candidate = pool
        .candidates
        .get(selection.candidate_index)
        .ok_or_else(|| bad("candidate index is outside this retained pool"))?;
    if candidate.directed_sequence_key != selection.directed_sequence_key
        || candidate.physical_sequence_key != selection.physical_sequence_key
        || !candidate.cleavage.complete
        || !candidate.restriction_site_free
    {
        return Err(bad(
            "selection key changed or candidate retains recognition sites",
        ));
    }
    let mut plan = report.preview.compiled.plan.clone();
    if !matches!(plan.steps.pop(), Some(Operation::Ligate { .. })) {
        return Err(bad(
            "selection requires the final ordered ligation operation",
        ));
    }
    plan.steps.push(Operation::SelectedGoldenGate {
        directed_sequence_key: selection.directed_sequence_key.clone(),
        physical_sequence_key: selection.physical_sequence_key.clone(),
        templates: report
            .preview
            .compiled
            .rows
            .iter()
            .map(|r| r.prepared_source.clone())
            .collect(),
        options: report.request.options.clone(),
        candidate_index: selection.candidate_index,
    });
    Ok(plan)
}
pub fn selection_revision(report: &Report, selection: &Selection) -> Result<String, Error> {
    let plan = selected_plan(report, selection)?;
    crate::encoding::bounded_json::hash(&(
        "prepared-golden-gate-selection-2",
        &report.context_revision,
        selection,
        &plan,
    ))
}
pub fn select(report: &Report, selection: &Selection) -> Result<SelectionReport, Error> {
    let plan = selected_plan(report, selection)?;
    let context_revision = crate::encoding::bounded_json::hash(&(
        "prepared-golden-gate-selection-2",
        &report.context_revision,
        selection,
        &plan,
    ))?;
    let mut warnings=vec!["Unverified explicit candidate selection only. All original inputs and preparation/treatment steps are retained; the sole change replaces ordered Ligate with the keyed native Golden Gate operation over exact prepared-source references.".into(),"Target correspondence is not a selection rule, unique-product claim or experimental result. Freshly verify this entire native plan against its separately bound target before review or output capture.".into()];
    if report
        .pool
        .as_ref()
        .is_some_and(|p| !p.enumeration_complete)
    {
        warnings.push("This candidate comes from a truncated finite search. Fresh verification retains that incompleteness; omitted products were not ruled out.".into());
    }
    let result = SelectionReport {
        context_revision: context_revision.clone(),
        parent_context: report.context_revision.clone(),
        selection: selection.clone(),
        plan,
        warnings,
    };
    result.validate_binding(&context_revision)?;
    Ok(result)
}
impl SelectionReport {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        if !hex(expected)
            || self.context_revision != expected
            || !hex(&self.parent_context)
            || self.selection.context_revision != self.parent_context
            || !hex(&self.selection.directed_sequence_key)
            || !hex(&self.selection.physical_sequence_key)
            || self.plan.inputs.is_empty()
            || self.plan.inputs.len() > 32
            || self.plan.steps.is_empty()
            || self.plan.steps.len() > 1000
            || !hex(&self.plan.target_revision)
        {
            return Err(bad("invalid selection context or native plan shape"));
        }
        collagene_model::bounds::model_preflight(
            &self
                .plan
                .inputs
                .iter()
                .map(|i| &i.molecule)
                .collect::<Vec<_>>(),
        )?;
        verification::sources::validate_retained_reference_steps(&self.plan)?;
        assembly_recipe::validate_prepared_inputs(&self.plan.inputs, &self.plan.steps)?;
        let mut ids = BTreeSet::new();
        for i in &self.plan.inputs {
            if i.id.is_empty()
                || i.id.len() > 128
                || !ids.insert(i.id.as_str())
                || i.revision != crate::encoding::bounded_json::hash(&i.molecule)?
            {
                return Err(bad("selected plan original source changed"));
            }
            i.molecule.validate()?;
        }
        let last = self.plan.steps.len() - 1;
        for (index, op) in self.plan.steps.iter().enumerate() {
            if index < last
                && !matches!(
                    op,
                    Operation::Pcr { .. }
                        | Operation::PcrWithMismatches { .. }
                        | Operation::OverlapExtension { .. }
                        | Operation::ReconstructRunProduct { .. }
                        | Operation::ReconstructMaterial { .. }
                        | Operation::AnnealOligos { .. }
                        | Operation::DeclareSourceModifications { .. }
                        | Operation::DeclareSourceTermini { .. }
                        | Operation::CheckedDigest { .. }
                        | Operation::RepairEnds { .. }
                        | Operation::TreatEnds { .. }
                )
            {
                return Err(bad(
                    "selection altered the preparation/reference prefix scope",
                ));
            }
            if let Operation::DeclareSourceModifications { template, .. }
            | Operation::DeclareSourceTermini { template, .. } = op
            {
                let Source::Input(id) = template else {
                    return Err(bad(
                        "original chemistry declaration must retain its exact original input",
                    ));
                };
                let input = self
                    .plan
                    .inputs
                    .iter()
                    .find(|i| &i.id == id)
                    .ok_or_else(|| bad("original chemistry declaration lost its input"))?;
                match op {
                    Operation::DeclareSourceModifications { .. } => {
                        crate::chemistry::methylation::source_preflight(
                            &input.molecule,
                            &Default::default(),
                        )?
                    }
                    Operation::DeclareSourceTermini { .. } => {
                        verification::sources::declared_source_termini_preflight(&input.molecule)?
                    }
                    _ => unreachable!(),
                }
            }
            for source in crate::planning::plan::Operation::sources(op) {
                match source {
                    Source::Input(id) if ids.contains(id.as_str()) => {}
                    Source::Step(i) if *i < index => {}
                    _ => return Err(bad("selected plan has unknown or forward source")),
                }
            }
        }
        let Operation::SelectedGoldenGate {
            templates,
            options: pool_options,
            candidate_index,
            directed_sequence_key,
            physical_sequence_key,
        } = self
            .plan
            .steps
            .last()
            .ok_or_else(|| bad("missing selected operation"))?
        else {
            return Err(bad("selected plan must end with keyed native Golden Gate"));
        };
        pool_options.validate()?;
        if templates.is_empty()
            || templates.len() > 32
            || *candidate_index != self.selection.candidate_index
            || *candidate_index >= pool_options.max_products
            || directed_sequence_key != &self.selection.directed_sequence_key
            || physical_sequence_key != &self.selection.physical_sequence_key
        {
            return Err(bad("selected candidate/template mapping changed"));
        }
        if crate::encoding::bounded_json::hash(&(
            "prepared-golden-gate-selection-2",
            &self.parent_context,
            &self.selection,
            &self.plan,
        ))? != self.context_revision
        {
            return Err(bad("selected plan revision changed"));
        }
        texts(&self.warnings)?;
        crate::encoding::bounded_json::hash(self)?;
        Ok(())
    }
}
