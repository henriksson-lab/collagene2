//! Selective proposals preserve every unselected preparation literally. Intended
//! DNA stays source/edit-declared, independent of the later complete recipe check.
use crate::{
    cloning::{
        assembly::{
            intent as assembly_intent,
            junction_edit::{self as junction, Edit, Intent},
            recipe::{self as assembly_recipe, FragmentSpec, Preparation},
        },
        overlap::{primer_design as overlap_primer_design, profiles::ProfileOptions},
        pcr::primers::{
            self,
            design::{self, DesignReport, PrimerSearchSettings},
        },
    },
    planning::plan::PlanInput,
};
use collagene_model::{Error, Molecule, Sequence};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
pub const ENGINE_VERSION: &str = "selective-junction-edit-1";
const MAX_ROWS: usize = 32;
macro_rules! dto{($($t:tt)*)=>{#[derive(Clone,Debug,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($t)*};}
dto! {pub enum Row {Retain(FragmentSpec),DesignPcr{role:String,input_id:String,reverse:bool}}}
dto! {pub struct Request {pub base:assembly_intent::Request,pub edits:Vec<Edit>,pub rows:Vec<Row>,pub overlaps:Vec<usize>,pub primer_options:PrimerSearchSettings,pub profile_options:ProfileOptions}}
dto! {pub struct Report {pub context_revision:String,pub request:Request,pub intent:Intent,pub recipe:assembly_recipe::Recipe,#[cfg_attr(feature="json-schema",schemars(with="serde_json::Value"))] pub designs:Vec<Option<DesignReport>>,pub retained_rows:Vec<usize>,pub warnings:Vec<String>}}
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("selective junction edit: {s}"))
}
fn hex(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
fn raw_preparation(f: &FragmentSpec) -> Result<(), Error> {
    if f.role.len() > 128 || f.input_id.len() > 128 {
        return Err(Error::TooLarge);
    }
    let primer = |p: &crate::sequence::analysis::Primer| -> Result<(), Error> {
        if p.name.len() > 256 || p.annealing.len() > 1000 || p.tail.len() > 1000 {
            return Err(Error::TooLarge);
        }
        Ok(())
    };
    match &f.preparation {
        Preparation::MismatchPcrCatalogDigest {
            forward,
            reverse,
            options,
            selection,
            fragment_index,
            ..
        } => assembly_recipe::mismatch_pcr_catalog_shape(
            forward,
            reverse,
            options,
            selection,
            *fragment_index,
        )?,
        Preparation::MismatchPcr {
            forward,
            reverse,
            options,
        } => assembly_recipe::mismatch_pcr_shape(forward, reverse, options)?,
        Preparation::FromRun {
            origin,
            preparation,
        } => assembly_recipe::from_run_shape(origin, preparation)?,
        Preparation::AnnealedOligos {
            bottom_input_id,
            options,
            candidate_index,
        } => {
            assembly_recipe::anneal_shape(bottom_input_id, options, *candidate_index)?;
        }
        Preparation::ExactPcr {
            forward,
            reverse,
            template_strand: crate::chemistry::Strand::Top,
            ..
        } => {
            primer(forward)?;
            primer(reverse)?;
        }
        Preparation::PcrCatalogDigest {
            forward,
            reverse,
            selection,
            template_strand: crate::chemistry::Strand::Top,
            ..
        } => {
            primer(forward)?;
            primer(reverse)?;
            selection.validate()?;
        }
        Preparation::CatalogDigest { selection, .. } => {
            selection.validate()?;
        }
        Preparation::Digest { enzymes, .. } => {
            if enzymes.len() > 32 || enzymes.iter().any(|s| s.len() > 128) {
                return Err(Error::TooLarge);
            }
        }
        _ => {}
    }
    Ok(())
}
fn shape(r: &Request) -> Result<(), Error> {
    if !r.base.material_bindings.is_empty() {
        return Err(bad(
            "selected primer proposals require reference ranges; material-strand primer templates are unsupported",
        ));
    }
    let n = r.base.fragments.len();
    if n == 0
        || n > MAX_ROWS
        || r.rows.len() != n
        || r.overlaps.len() != n - 1 + usize::from(r.base.circular)
        || r.overlaps.iter().any(|h| *h == 0 || *h > 10_000)
    {
        return Err(bad(
            "rows/order and explicit positive junction homologies must match the base intent",
        ));
    }
    r.profile_options.validate()?;
    let o = &r.primer_options;
    if r.rows
        .iter()
        .any(|row| matches!(row, Row::DesignPcr { .. }))
    {
        o.validate()?;
    } else {
        // Retained primer declarations do not run a new length search. Keep the
        // numeric/resource criteria bounded without imposing unused search ranges.
        o.criteria.validate()?;
    }
    if [
        o.criteria.target_tm_c,
        o.criteria.max_tm_difference_c,
        o.criteria.min_gc_fraction,
        o.criteria.max_gc_fraction,
    ]
    .iter()
    .any(|v| !v.is_finite())
    {
        return Err(bad(
            "nonfinite primer configuration cannot form a canonical request",
        ));
    }

    let total = r
        .overlaps
        .iter()
        .try_fold(0usize, |s, h| s.checked_add(*h).ok_or(Error::TooLarge))?;
    if total > 1_000_000 || total > r.profile_options.max_comparisons {
        return Err(Error::TooLarge);
    }
    for (row, f) in r.rows.iter().zip(&r.base.fragments) {
        let f = f.reference_fragment()?;
        let (role, input, reverse) = match row {
            Row::Retain(spec) => {
                raw_preparation(spec)?;
                (&spec.role, &spec.input_id, spec.reverse)
            }
            Row::DesignPcr {
                role,
                input_id,
                reverse,
            } => (role, input_id, *reverse),
        };
        if role != &f.role || input != &f.input_id || reverse != f.reverse {
            return Err(bad(
                "row order, role, original input or orientation differs from base intent",
            ));
        }
    }

    Ok(())
}
fn lens(
    inputs: &[(&str, &Molecule)],
    base: &assembly_intent::Request,
) -> Result<Vec<usize>, Error> {
    base.fragments
        .iter()
        .map(|f| {
            inputs
                .iter()
                .find(|(id, _)| *id == f.input_id)
                .map(|(_, m)| m.sequence.len())
                .ok_or_else(|| bad("unknown original source"))
        })
        .collect()
}
fn options(r: &Request, adjusted: &[overlap_primer_design::Fragment]) -> Result<(), Error> {
    if r.rows.iter().any(|r| matches!(r, Row::DesignPcr { .. })) {
        overlap_primer_design::options(&overlap_primer_design::Request {
            name: r.base.name.clone(),
            fragments: adjusted.to_vec(),
            overlap: 1,
            circular: r.base.circular,
            primer_options: r.primer_options.clone(),
            profile_options: r.profile_options.clone(),
        })?;
    }
    Ok(())
}
/// Guard originals and retained fields before copying; only selected rows require
/// a usable PCR source, concrete core/domain geometry or primer design work.
pub fn preflight(inputs: &[(&str, &Molecule)], r: &Request) -> Result<(), Error> {
    shape(r)?;
    junction::intent_preflight(inputs, &r.base, &r.edits, None)?;
    let adjusted = junction::adjustment(&r.base, &r.edits, &lens(inputs, &r.base)?)?
        .iter()
        .map(assembly_intent::Contribution::reference_fragment)
        .collect::<Result<Vec<_>, _>>()?;
    let insert = junction::inserts(&r.base, &r.edits)?;
    options(r, &adjusted)?;
    let retained = r
        .rows
        .iter()
        .filter_map(|row| {
            if let Row::Retain(f) = row {
                Some(f.clone())
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    if !retained.is_empty() {
        assembly_recipe::preparation_rows_preflight(inputs, &r.base.name, &retained)?;
    }
    let mut work = 0usize;
    let mut scans = 0usize;
    for (i, (row, f)) in r.rows.iter().zip(&adjusted).enumerate() {
        if !matches!(row, Row::DesignPcr { .. }) {
            continue;
        }
        let source = inputs
            .iter()
            .find(|(id, _)| *id == f.input_id)
            .map(|(_, m)| *m)
            .ok_or_else(|| bad("missing selected PCR original"))?;
        overlap_primer_design::pcr_source(source)?;
        let core = f.end - f.start;
        if core < r.primer_options.min_length * 2 {
            return Err(bad(
                "selected core must fit both nonoverlapping anchored annealing domains",
            ));
        }
        for j in 0..core {
            if !b"ACGT".contains(
                &source.sequence.as_str().as_bytes()[(f.start + j) % source.sequence.len()],
            ) {
                return Err(bad("selected PCR core contains ambiguous calls"));
            }
        }
        let tail = if i < r.overlaps.len() {
            let next = &adjusted[(i + 1) % adjusted.len()];
            if r.overlaps[i] > next.end - next.start {
                return Err(bad(
                    "selected overlap exceeds the next adjusted original core",
                ));
            }
            if r.primer_options
                .max_length
                .checked_add(insert[i].len())
                .and_then(|n| n.checked_add(r.overlaps[i]))
                .is_none_or(|n| n > primers::MAX_OLIGO)
            {
                return Err(bad("complete selected oligo exceeds200 bases"));
            }
            let next_source = inputs
                .iter()
                .find(|(id, _)| *id == next.input_id)
                .map(|(_, m)| *m)
                .ok_or_else(|| bad("missing downstream original"))?;
            if !junction::prefix(next_source, next, r.overlaps[i])?
                .bytes()
                .chain(insert[i].bytes())
                .all(|b| b"ACGT".contains(&b))
            {
                return Err(bad(
                    "selected insert and homology must provide concrete DNA",
                ));
            }
            insert[i].len() + r.overlaps[i]
        } else {
            0
        };
        let a = r.primer_options.max_length;
        let b = a.checked_add(tail).ok_or(Error::TooLarge)?;
        if b > primers::MAX_OLIGO {
            return Err(bad(
                "complete selected oligo including insert and homology exceeds200 bases",
            ));
        }
        let count = r.primer_options.max_length - r.primer_options.min_length + 1;
        let pairs = count.checked_mul(count).ok_or(Error::TooLarge)?;
        if pairs
            .checked_mul(a)
            .and_then(|n| n.checked_mul(b))
            .and_then(|n| n.checked_mul(2))
            .is_none_or(|n| n > 20_000_000)
        {
            return Err(bad(
                "selected pair workload exceeds its native profile; narrow lengths",
            ));
        }
        let pairwork = pairs
            .checked_mul(a + b)
            .and_then(|n| n.checked_mul(a.max(b)))
            .ok_or(Error::TooLarge)?;
        let metrics = count
            .checked_mul(a * a + b * b)
            .and_then(|n| n.checked_mul(8))
            .ok_or(Error::TooLarge)?;
        work = work
            .checked_add(pairwork)
            .and_then(|n| n.checked_add(metrics))
            .filter(|n| *n <= 100_000_000)
            .ok_or(Error::TooLarge)?;
        scans = scans
            .checked_add(
                source
                    .sequence
                    .len()
                    .checked_mul(a)
                    .and_then(|n| n.checked_mul(8))
                    .ok_or(Error::TooLarge)?,
            )
            .filter(|n| *n <= 100_000_000)
            .ok_or(Error::TooLarge)?;
    }
    crate::encoding::bounded_json::hash(&(inputs, r))?;
    Ok(())
}
fn pins(inputs: &[PlanInput]) -> Result<Vec<(&str, &str)>, Error> {
    if inputs.len() > MAX_ROWS {
        return Err(Error::TooLarge);
    }
    for i in inputs {
        if !hex(&i.revision) || i.revision != i.molecule.revision() {
            return Err(bad("original source revision changed"));
        }
    }
    Ok(inputs
        .iter()
        .map(|i| (i.id.as_str(), i.revision.as_str()))
        .collect())
}
pub fn design_revision(inputs: &[PlanInput], r: &Request) -> Result<String, Error> {
    if inputs.len() > MAX_ROWS {
        return Err(Error::TooLarge);
    }
    preflight(
        &inputs
            .iter()
            .map(|i| (i.id.as_str(), &i.molecule))
            .collect::<Vec<_>>(),
        r,
    )?;
    crate::encoding::bounded_json::hash(&(ENGINE_VERSION, pins(inputs)?, r))
}
#[cfg(not(target_arch = "wasm32"))]
pub fn design(inputs: &[PlanInput], r: &Request) -> Result<Report, Error> {
    let context_revision = design_revision(inputs, r)?;
    let intent = junction::build_intent(inputs, &r.base, &r.edits, None)?;
    let adjusted = intent
        .adjusted_fragments
        .iter()
        .map(assembly_intent::Contribution::reference_fragment)
        .collect::<Result<Vec<_>, _>>()?;
    let inserts = junction::inserts(&r.base, &r.edits)?;
    let mut fragments = Vec::with_capacity(r.rows.len());
    let mut designs = Vec::with_capacity(r.rows.len());
    let mut retained_rows = Vec::new();
    let mut primer_budget = design::DesignBudget {
        max_work: 100_000_000,
        ..Default::default()
    };
    for (i, (row, f)) in r.rows.iter().zip(&adjusted).enumerate() {
        match row {
            Row::Retain(spec) => {
                fragments.push(spec.clone());
                designs.push(None);
                retained_rows.push(i);
            }
            Row::DesignPcr { .. } => {
                let source = &inputs
                    .iter()
                    .find(|s| s.id == f.input_id)
                    .ok_or_else(|| bad("missing selected source"))?
                    .molecule;
                let mut options = r.primer_options.fixed_interval(
                    f.start,
                    f.end,
                    String::new(),
                    String::new(),
                )?;
                options.criteria.max_pairs = 1;
                if i < r.overlaps.len() {
                    let next = &adjusted[(i + 1) % intent.fragments.len()];
                    let next_source = &inputs
                        .iter()
                        .find(|s| s.id == next.input_id)
                        .ok_or_else(|| bad("missing downstream source"))?
                        .molecule;
                    let added = format!(
                        "{}{}",
                        inserts[i],
                        junction::prefix(next_source, next, r.overlaps[i])?
                    );
                    let tail = Sequence::dna(&added)?
                        .reverse_complement()?
                        .as_str()
                        .to_owned();
                    if f.reverse {
                        options.forward.set_tail(tail)?;
                    } else {
                        options.reverse.set_tail(tail)?;
                    }
                }
                let mut report = design::design_primers_view(
                    crate::sequence::analysis::TemplateView::reference(source),
                    &options,
                    &source.revision(),
                    &mut primer_budget,
                )?;
                if !report.search_complete {
                    return Err(Error::TooLarge);
                }
                report.rename_pair(
                    0,
                    format!("{}-forward", f.role),
                    format!("{}-reverse", f.role),
                )?;
                let pair=report.pairs.first_mut().ok_or_else(||bad("no selected anchored pair passes the full-tail filters; retained rows were not changed"))?;

                fragments.push(FragmentSpec {
                    generation: None,
                    role: f.role.clone(),
                    input_id: f.input_id.clone(),
                    preparation: Preparation::ExactPcr {
                        forward: pair.forward.primer.clone(),
                        reverse: pair.reverse.primer.clone(),
                        template_strand: crate::chemistry::Strand::Top,
                    },
                    reverse: f.reverse,
                });
                designs.push(Some(report));
            }
        }
    }
    let recipe = assembly_recipe::Recipe {
        standard: None,
        name: r.base.name.clone(),
        fragments,
        overlaps: r.overlaps.clone(),
        circular: r.base.circular,
        options: r.profile_options.clone(),
    };
    assembly_recipe::source_preflight(
        &inputs
            .iter()
            .map(|i| (i.id.as_str(), &i.molecule))
            .collect::<Vec<_>>(),
        &intent.target,
        &recipe,
    )?;
    let result=Report{context_revision:context_revision.clone(),request:r.clone(),intent,recipe,designs,retained_rows,warnings:vec!["Only explicitly selected PCR rows were regenerated. Every retained preparation, oligo name/tail, enzyme pin and repair choice is unchanged.".into(),"Retained preparations can be incompatible with the newly declared intent or overlaps. Freshly verify the complete recipe against this independent intent; a selective proposal establishes no positive preparation, assembly, mixture-specificity or experimental verdict.".into()]};
    result.validate_binding(&context_revision)?;
    Ok(result)
}
fn warnings(values: &[String]) -> Result<(), Error> {
    if values.len() > 1024 || values.iter().any(|s| s.len() > 8192) {
        return Err(Error::TooLarge);
    }
    Ok(())
}
impl Report {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        shape(&self.request)?;
        if !hex(expected)
            || self.context_revision != expected
            || self.designs.len() != self.request.rows.len()
            || self.recipe.fragments.len() != self.request.rows.len()
        {
            return Err(bad("selective report context or row shape changed"));
        }
        self.intent
            .validate_binding(&self.intent.context_revision)?;
        if crate::encoding::bounded_json::hash(&self.request.base)?
            != crate::encoding::bounded_json::hash(&self.intent.base_request)?
            || self.request.edits != self.intent.edits
            || self.recipe.name != self.request.base.name
            || self.recipe.circular != self.request.base.circular
            || self.recipe.overlaps != self.request.overlaps
            || self.recipe.options != self.request.profile_options
        {
            return Err(bad("independent intent or recipe options changed"));
        }
        let raw = self
            .intent
            .target
            .metadata
            .get("assembly_junction_edit:inputs")
            .filter(|s| s.len() < 16_384)
            .ok_or_else(|| bad("missing original source pins"))?;
        let pins: Vec<(String, String)> =
            serde_json::from_str(raw).map_err(|_| bad("invalid source pins"))?;
        if crate::encoding::bounded_json::hash(&(ENGINE_VERSION, &pins, &self.request))?
            != self.context_revision
        {
            return Err(bad("request/source revision binding changed"));
        }
        let adjusted = self
            .intent
            .adjusted_fragments
            .iter()
            .map(assembly_intent::Contribution::reference_fragment)
            .collect::<Result<Vec<_>, _>>()?;
        options(&self.request, &adjusted)?;
        let inserts = junction::inserts(&self.request.base, &self.request.edits)?;
        let mut retained = Vec::new();
        for (i, ((request, row), design)) in self
            .request
            .rows
            .iter()
            .zip(&self.recipe.fragments)
            .zip(&self.designs)
            .enumerate()
        {
            match request {
                Row::Retain(original) => {
                    if design.is_some()
                        || crate::encoding::bounded_json::hash(original)?
                            != crate::encoding::bounded_json::hash(row)?
                    {
                        return Err(bad("retained preparation changed"));
                    }
                    retained.push(i);
                }
                Row::DesignPcr { .. } => {
                    let f = &adjusted[i];
                    let d = design
                        .as_ref()
                        .ok_or_else(|| bad("selected design evidence missing"))?;
                    d.validate_binding(&d.context_revision)?;
                    if d.pairs.len() != 1
                        || d.source_revision != self.intent.fragments[i].input_revision
                        || d.options.criteria.max_pairs != 1
                        || d.options.window.start != f.start
                        || d.options.window.end()? != f.end
                        || row.role != f.role
                        || row.input_id != f.input_id
                        || row.reverse != f.reverse
                    {
                        return Err(bad("selected design no longer binds its source/interval"));
                    }
                    let Preparation::ExactPcr {
                        forward,
                        reverse,
                        template_strand: crate::chemistry::Strand::Top,
                        ..
                    } = &row.preparation
                    else {
                        return Err(bad("selected row must remain original-source exact PCR"));
                    };
                    let pair = &d.pairs[0];
                    let mut options = self.request.primer_options.fixed_interval(
                        f.start,
                        f.end,
                        String::new(),
                        String::new(),
                    )?;
                    options.criteria.max_pairs = 1;
                    options.forward.set_tail(forward.tail.clone())?;
                    options.reverse.set_tail(reverse.tail.clone())?;
                    if options != d.options
                        || crate::encoding::bounded_json::hash(forward)?
                            != crate::encoding::bounded_json::hash(&pair.forward.primer)?
                        || crate::encoding::bounded_json::hash(reverse)?
                            != crate::encoding::bounded_json::hash(&pair.reverse.primer)?
                    {
                        return Err(bad(
                            "selected recipe primers differ from actual ranked pair",
                        ));
                    }
                    if i < self.request.overlaps.len()
                        && self
                            .request
                            .primer_options
                            .max_length
                            .checked_add(inserts[i].len())
                            .and_then(|n| n.checked_add(self.request.overlaps[i]))
                            .is_none_or(|n| n > primers::MAX_OLIGO)
                    {
                        return Err(bad("selected tail exceeds its bounded ordered profile"));
                    }
                    let added = if i < self.request.overlaps.len() {
                        let ni = (i + 1) % self.intent.fragments.len();
                        let next = &self.intent.fragments[ni];
                        let end = next
                            .output_start
                            .checked_add(self.request.overlaps[i])
                            .filter(|e| *e <= next.output_end - inserts[ni].len())
                            .ok_or_else(|| bad("overlap exceeds downstream original core"))?;
                        format!(
                            "{}{}",
                            inserts[i],
                            &self.intent.target.sequence.as_str()[next.output_start..end]
                        )
                    } else {
                        String::new()
                    };
                    let tail = if added.is_empty() {
                        String::new()
                    } else {
                        Sequence::dna(&added)?
                            .reverse_complement()?
                            .as_str()
                            .to_owned()
                    };
                    let (actual, empty) = if f.reverse {
                        (&forward.tail, &reverse.tail)
                    } else {
                        (&reverse.tail, &forward.tail)
                    };
                    if actual != &tail
                        || !empty.is_empty()
                        || pair.ordered_product_length
                            != f.end - f.start + forward.tail.len() + reverse.tail.len()
                    {
                        return Err(bad("selected actual tail geometry changed"));
                    }
                    for (candidate, p) in [(&pair.forward, forward), (&pair.reverse, reverse)] {
                        junction::location_guard(&candidate.location)?;
                        if p.name.len() > 256
                            || p.annealing.len() + p.tail.len() > 200
                            || p.annealing.alphabet() != collagene_model::Alphabet::Dna
                            || !p
                                .annealing
                                .as_str()
                                .bytes()
                                .chain(p.tail.bytes())
                                .all(|b| b"ACGT".contains(&b))
                            || candidate.analysis.name != p.name
                            || candidate.analysis.annealing != p.annealing.as_str()
                            || candidate.analysis.tail != p.tail
                            || candidate.analysis.ordered_sequence != p.ordered_sequence()
                        {
                            return Err(bad(
                                "selected metrics no longer describe the full returned oligo",
                            ));
                        }
                    }
                    warnings(&d.warnings)?;
                }
            }
        }
        if self.retained_rows != retained
            || retained.iter().collect::<BTreeSet<_>>().len() != retained.len()
        {
            return Err(bad("retained row index receipt changed"));
        }
        warnings(&self.warnings)?;
        crate::encoding::bounded_json::hash(self)?;
        Ok(())
    }
}
