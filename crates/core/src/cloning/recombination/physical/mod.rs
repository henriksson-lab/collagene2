//! Conditional completed-exchange material, reconstructed from actual private
//! strands and the same chosen reference graph. Documentary reports are not state.
use super::{Selection, reference};
use crate::{
    chemistry::{
        self,
        tracked_duplex::{
            self, GenerationAssumptions, ModificationSummary, StrandModifications, TrackedDuplex,
        },
    },
    documents::workspace::Workspace,
    encoding::bounded_json,
    material::{
        lineage::{self, EventBinding},
        run::{self, MaterialSelection},
    },
    planning::plan::TopoSource,
    verification::projection::SourceProjection,
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
use std::io::{self, Write};
mod strand_state;
pub const ENGINE_VERSION: &str = "physical-recombination-1";
pub const MODEL_VERSION: &str = "lambda-int-completed-exchange-1";
pub const MAX_REPORT_BYTES: usize = 32 << 20;
macro_rules! dto {($($t:tt)*)=>{#[derive(Clone,Debug,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($t)*};}
dto! {
    pub enum Exchange {
        TwoParent(super::Request),
        MultiSite(super::multisite::Request),
    }
}
dto! {
    pub enum ActivityAssumption {
        DeclaredActive { rationale:String },
    }
}
dto! {
    pub struct Hypothesis {
        pub model_version:String,
        pub substrate_activity:ActivityAssumption,
    }
}
impl Hypothesis {
    pub fn completed(rationale: impl Into<String>) -> Result<Self, Error> {
        let value = Self {
            model_version: MODEL_VERSION.into(),
            substrate_activity: ActivityAssumption::DeclaredActive {
                rationale: rationale.into(),
            },
        };
        value.validate()?;
        Ok(value)
    }
    pub fn validate(&self) -> Result<(), Error> {
        let ActivityAssumption::DeclaredActive { rationale } = &self.substrate_activity;
        if self.model_version != MODEL_VERSION {
            return Err(unsupported(
                "unsupported completed-exchange hypothesis version",
            ));
        }
        if rationale.trim().is_empty()
            || rationale.len() > 4096
            || rationale.chars().any(char::is_control)
        {
            return Err(format("declare a bounded substrate-activity rationale"));
        }
        Ok(())
    }
}
dto! {
    pub struct CaptureLimits {
        pub max_segments:usize,
        pub max_bonds:usize,
        pub max_audit_calls:usize,
    }
}
impl Default for CaptureLimits {
    fn default() -> Self {
        let l = reference::physical::Limits::default();
        Self {
            max_segments: l.max_segments,
            max_bonds: l.max_bonds,
            max_audit_calls: l.max_audit_calls,
        }
    }
}
impl CaptureLimits {
    fn native(&self) -> Result<reference::physical::Limits, Error> {
        if self.max_segments > reference::physical::MAX_SEGMENTS
            || self.max_bonds > reference::physical::MAX_BONDS
            || self.max_audit_calls > reference::physical::MAX_AUDIT_CALLS
        {
            return Err(Error::TooLarge);
        }
        Ok(reference::physical::Limits {
            max_segments: self.max_segments,
            max_bonds: self.max_bonds,
            max_audit_calls: self.max_audit_calls,
        })
    }
}
dto! {
    pub struct Request {
        pub exchange:Exchange,
        pub selection:Selection,
        pub hypothesis:Hypothesis,
        pub capture_limits:CaptureLimits,
    }
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        self.hypothesis.validate()?;
        self.capture_limits.native()?;
        if !digest(&self.selection.batch_revision)
            || self.selection.candidate_id >= 256
            || self.selection.component_id >= 32
        {
            return Err(format("invalid selected candidate/component"));
        }
        match &self.exchange {
            Exchange::TwoParent(r) => {
                r.validate()?;
                reference::limits_preflight(&r.limits)?;
            }
            Exchange::MultiSite(r) => super::multisite::request_preflight(r)?,
        }
        if self.selection.candidate_id >= self.limits().max_candidates
            || self.selection.component_id >= self.limits().max_components_per_candidate
        {
            return Err(format(
                "selection exceeds the declared candidate/component domain",
            ));
        }
        bytes(self, 1 << 20)?;
        Ok(())
    }
    fn limits(&self) -> &reference::Limits {
        match &self.exchange {
            Exchange::TwoParent(r) => &r.limits,
            Exchange::MultiSite(r) => &r.reaction.limits,
        }
    }
}
dto! {
    pub struct SourceState {
        pub input:usize,
        pub role:String,
        pub reference_revision:String,
        pub state_revision:String,
        pub length:usize,
        pub topology:collagene_model::Topology,
    }
}
dto! {
    pub struct SourceMapping {
        pub input:usize,
        pub mapping:chemistry::StrandMapping,
    }
}
dto! {
    pub struct Endpoint {
        pub input:usize,
        pub strand:chemistry::Strand,
        pub boundary:usize,
    }
}
dto! {
    pub struct ExchangeBond {
        pub strand:chemistry::Strand,
        pub boundary:usize,
        pub from:Endpoint,
        pub to:Endpoint,
        pub subtype:u8,
    }
}
dto! {
    pub struct Component {
        pub component_id:usize,
        pub reference_revision:String,
        pub state_revision:String,
        pub duplex:chemistry::DuplexSummary,
        pub modifications:ModificationSummary,
        pub top_modifications:StrandModifications,
        pub bottom_modifications:StrandModifications,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, SourceMapping, 1024>")]
        pub mappings:Vec<SourceMapping>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, ExchangeBond, 256>")]
        pub bonds:Vec<ExchangeBond>,
    }
}
dto! {
    pub enum ReferenceBatch {
        TwoParent(super::RecombinationReport),
        MultiSite(super::multisite::Batch),
    }
}
dto! {
    pub struct ReferenceReport {
        pub geometry_revision:String,
        pub batch:ReferenceBatch,
    }
}
dto! {
    pub struct Citation {
        pub title:String,
        pub url:String,
        pub locator:String,
    }
}
dto! {
    pub struct Reservations {
        pub reserved_reference_comparisons:u64,
        pub reserved_product_bases:usize,
        pub reserved_capture_audit_calls:usize,
        pub reserved_segments:usize,
        pub reserved_bonds:usize,
    }
}
/// Private aggregate admission, independent of declared activity and nested replay.
/// Failed attempts retain reservations. These counters are not measured runtime.
#[derive(Default)]
pub(crate) struct Budget {
    used: Reservations,
}
impl Default for Reservations {
    fn default() -> Self {
        Self {
            reserved_reference_comparisons: 0,
            reserved_product_bases: 0,
            reserved_capture_audit_calls: 0,
            reserved_segments: 0,
            reserved_bonds: 0,
        }
    }
}
impl Budget {
    fn reserve(&mut self, r: &Request) -> Result<(), Error> {
        let l = r.limits();
        // Charge each dimension before running any graph search. A later refusal
        // never rolls back an already admitted dimension.
        self.used.reserved_reference_comparisons = self
            .used
            .reserved_reference_comparisons
            .checked_add(l.max_comparisons)
            .filter(|n| *n <= 100_000_000)
            .ok_or(Error::TooLarge)?;
        self.used.reserved_product_bases = self
            .used
            .reserved_product_bases
            .checked_add(l.max_product_bases)
            .filter(|n| *n <= 16_000_000)
            .ok_or(Error::TooLarge)?;
        self.used.reserved_capture_audit_calls = self
            .used
            .reserved_capture_audit_calls
            .checked_add(r.capture_limits.max_audit_calls)
            .filter(|n| *n <= 16_000_000)
            .ok_or(Error::TooLarge)?;
        self.used.reserved_segments = self
            .used
            .reserved_segments
            .checked_add(r.capture_limits.max_segments)
            .filter(|n| *n <= 4096)
            .ok_or(Error::TooLarge)?;
        self.used.reserved_bonds = self
            .used
            .reserved_bonds
            .checked_add(r.capture_limits.max_bonds)
            .filter(|n| *n <= 1024)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
}
dto! {
    pub struct BoundSource {
        pub input_id:String,
        pub event:EventBinding,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required))]
        pub material:Option<MaterialSelection>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(required))]
        pub generation:Option<GenerationAssumptions>,
    }
}
dto! {
    pub struct Inspection {
        pub context_revision:String,
        pub workspace_fingerprint:String,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, BoundSource, 5>")]
        pub sources:Vec<BoundSource>,
        pub report:Report,
    }
}
dto! {
    pub struct Report {
        pub engine_version:String,
        pub model_version:String,
        pub context_revision:String,
        pub request:Request,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, SourceState, 5>")]
        pub sources:Vec<SourceState>,
        pub reference:ReferenceReport,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Component, 32>")]
        pub components:Vec<Component>,
        pub complete:bool,
        pub reservations:Reservations,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, String, 16>")]
        pub warnings:Vec<String>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Citation, 4>")]
        pub citations:Vec<Citation>,
        pub report_revision:String,
    }
}
pub(crate) struct Fresh {
    pub report: Report,
    pub molecule: Molecule,
    pub tracked: TrackedDuplex,
    pub projections: Option<Vec<SourceProjection>>,
}
fn format(s: &str) -> Error {
    Error::Format(format!("Physical recombination: {s}"))
}
fn unsupported(s: &str) -> Error {
    Error::Unsupported(format!("Physical recombination: {s}"))
}
fn digest(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
struct Counter {
    used: usize,
    max: usize,
}
impl Write for Counter {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.used = self
            .used
            .checked_add(b.len())
            .filter(|n| *n <= self.max)
            .ok_or_else(|| io::Error::other("physical evidence limit"))?;
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
fn bytes(v: &impl Serialize, max: usize) -> Result<usize, Error> {
    let mut c = Counter { used: 0, max };
    serde_json::to_writer(&mut c, v).map_err(|_| Error::TooLarge)?;
    Ok(c.used)
}
pub fn revision(
    inputs: &[reference::Input],
    state_revisions: &[String],
    request: &Request,
) -> Result<String, Error> {
    request.validate()?;
    geometry_preflight(inputs, &request.exchange)?;
    if inputs.len() != state_revisions.len() || state_revisions.iter().any(|s| !digest(s)) {
        return Err(format("native source state pins absent"));
    }
    let sources = inputs
        .iter()
        .zip(state_revisions)
        .enumerate()
        .map(|(input, (s, state))| SourceState {
            input,
            role: s.role.clone(),
            reference_revision: s.molecule.revision(),
            state_revision: state.clone(),
            length: s.molecule.sequence.len(),
            topology: s.molecule.topology,
        })
        .collect::<Vec<_>>();
    context_from_sources(&sources, request)
}

pub mod plan;

impl Exchange {
    pub fn validate(&self) -> Result<(), Error> {
        match self {
            Self::TwoParent(r) => {
                r.validate()?;
                reference::limits_preflight(&r.limits)
            }
            Self::MultiSite(r) => super::multisite::request_preflight(r),
        }
    }
}
impl CaptureLimits {
    pub fn validate(&self) -> Result<(), Error> {
        self.native().map(|_| ())
    }
}
fn geometry_preflight(inputs: &[reference::Input], exchange: &Exchange) -> Result<(), Error> {
    exchange.validate()?;
    match exchange {
        Exchange::TwoParent(r) => super::preflight(inputs, r),
        Exchange::MultiSite(r) => super::multisite::preflight(inputs, r),
    }
}
pub fn geometry_revision(
    inputs: &[reference::Input],
    exchange: &Exchange,
) -> Result<String, Error> {
    geometry_preflight(inputs, exchange)?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        "canonical-geometry",
        inputs
            .iter()
            .map(|i| (&i.role, &i.molecule.sequence, i.molecule.topology))
            .collect::<Vec<_>>(),
        exchange,
    ))
}
pub fn geometry_inputs(inputs: &[reference::Input]) -> Result<Vec<reference::Input>, Error> {
    if !(2..=5).contains(&inputs.len()) {
        return Err(Error::TooLarge);
    }
    reference::model_preflight(&inputs.iter().map(|i| &i.molecule).collect::<Vec<_>>())?;
    let mut bases = 0usize;
    let mut roles = std::collections::BTreeSet::new();
    for input in inputs {
        input.molecule.validate()?;
        bases = bases
            .checked_add(input.molecule.sequence.len())
            .filter(|n| *n <= 2_000_000)
            .ok_or(Error::TooLarge)?;
        if input.role.trim().is_empty() || input.role.len() > 256 || !roles.insert(&input.role) {
            return Err(format("distinct bounded input roles required"));
        }
    }
    inputs
        .iter()
        .map(|i| {
            Ok(reference::Input {
                role: i.role.clone(),
                molecule: Molecule::dna(
                    i.role.clone(),
                    i.molecule.sequence.as_str(),
                    i.molecule.topology,
                )?,
            })
        })
        .collect()
}
pub fn discover(
    inputs: &[reference::Input],
    exchange: &Exchange,
) -> Result<ReferenceReport, Error> {
    let geometry_revision = geometry_revision(inputs, exchange)?;
    let batch = match exchange {
        Exchange::TwoParent(r) => ReferenceBatch::TwoParent(super::discover_geometry(inputs, r)?),
        Exchange::MultiSite(r) => {
            ReferenceBatch::MultiSite(super::multisite::discover_geometry(inputs, r)?)
        }
    };
    let report = ReferenceReport {
        geometry_revision,
        batch,
    };
    report.validate_geometry(inputs, exchange)?;
    Ok(report)
}
impl ReferenceReport {
    pub fn geometry_revision(&self) -> &str {
        &self.geometry_revision
    }
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        if !digest(expected) || self.geometry_revision != expected {
            return Err(format("geometry context changed"));
        }
        match &self.batch {
            ReferenceBatch::TwoParent(b) => b.validate()?,
            ReferenceBatch::MultiSite(b) => b.validate_binding(&b.batch_revision)?,
        }
        bytes(self, MAX_REPORT_BYTES)?;
        Ok(())
    }
    pub fn validate_geometry(
        &self,
        inputs: &[reference::Input],
        exchange: &Exchange,
    ) -> Result<(), Error> {
        self.validate_binding(&geometry_revision(inputs, exchange)?)?;
        let actual = inputs
            .iter()
            .map(|i| super::SourceIdentity {
                role: i.role.clone(),
                revision: i.molecule.revision(),
            })
            .collect::<Vec<_>>();
        match (&self.batch, exchange) {
            (ReferenceBatch::TwoParent(batch), Exchange::TwoParent(r)) => {
                if batch.batch_revision != super::batch_revision(inputs, r)?
                    || batch.reference.profile_revision != r.profile.revision
                {
                    return Err(format("actual annotation source/profile binding changed"));
                }
                for d in &batch.documents {
                    if d.annotation_evidence
                        .iter()
                        .map(|e| &e.source)
                        .ne(actual.iter())
                    {
                        return Err(format("actual annotation operands changed"));
                    }
                }
            }
            (ReferenceBatch::MultiSite(batch), Exchange::MultiSite(r)) => {
                if batch.sources != actual
                    || bounded_json::hash(&batch.request)? != bounded_json::hash(r)?
                {
                    return Err(format("actual annotation operands/request changed"));
                }
            }
            _ => return Err(format("geometry exchange variant changed")),
        }
        Ok(())
    }
    pub fn selections(&self) -> Vec<Selection> {
        match &self.batch {
            ReferenceBatch::TwoParent(b) => b
                .documents
                .iter()
                .map(|d| Selection {
                    batch_revision: self.geometry_revision.clone(),
                    candidate_id: d.selection.candidate_id,
                    component_id: d.selection.component_id,
                })
                .collect(),
            ReferenceBatch::MultiSite(b) => b
                .documents
                .iter()
                .map(|d| Selection {
                    batch_revision: self.geometry_revision.clone(),
                    candidate_id: d.selection.candidate_id,
                    component_id: d.selection.component_id,
                })
                .collect(),
        }
    }
    fn products(&self, id: usize) -> Result<&[reference::Product], Error> {
        match &self.batch {
            ReferenceBatch::TwoParent(b) => b
                .reference
                .candidates
                .iter()
                .find(|c| c.id == id)
                .map(|c| c.products.as_slice()),
            ReferenceBatch::MultiSite(b) => b
                .reference
                .candidates
                .iter()
                .find(|c| c.id == id)
                .map(|c| c.products.as_slice()),
        }
        .ok_or_else(|| unsupported("selected candidate was not retained"))
    }
    fn sites(&self, id: usize) -> Result<&[reference::SiteHit], Error> {
        match &self.batch {
            ReferenceBatch::TwoParent(b) => b
                .reference
                .candidates
                .iter()
                .find(|c| c.id == id)
                .map(|c| c.sites.as_slice()),
            ReferenceBatch::MultiSite(b) => b
                .reference
                .candidates
                .iter()
                .find(|c| c.id == id)
                .map(|c| c.sites.as_slice()),
        }
        .ok_or_else(|| unsupported("selected candidate sites unavailable"))
    }
    pub fn selected_document(&self, s: &Selection) -> Result<&Molecule, Error> {
        if s.batch_revision != self.geometry_revision {
            return Err(format("selection geometry changed"));
        }
        match &self.batch {
            ReferenceBatch::TwoParent(b) => b
                .documents
                .iter()
                .find(|d| {
                    d.selection.candidate_id == s.candidate_id
                        && d.selection.component_id == s.component_id
                })
                .map(|d| &d.molecule),
            ReferenceBatch::MultiSite(b) => b
                .documents
                .iter()
                .find(|d| {
                    d.selection.candidate_id == s.candidate_id
                        && d.selection.component_id == s.component_id
                })
                .map(|d| &d.molecule),
        }
        .ok_or_else(|| unsupported("selected component unavailable"))
    }
    pub fn complete(&self) -> bool {
        match &self.batch {
            ReferenceBatch::TwoParent(b) => {
                b.reference.complete && b.reference.unsupported_combinations == 0
            }
            ReferenceBatch::MultiSite(b) => {
                b.reference.complete && b.reference.unsupported.is_empty()
            }
        }
    }
}

fn context_from_sources(sources: &[SourceState], request: &Request) -> Result<String, Error> {
    bounded_json::hash(&(ENGINE_VERSION, MODEL_VERSION, sources, request))
}
fn citations() -> Vec<Citation> {
    vec![
    Citation{title:"Hsu and Landy1984".into(),url:"https://doi.org/10.1038/311721a0".into(),locator:"Figure1 directly observed5′ markers; introduction's3′-protrusion wording conflicts with oriented cut diagrams; no publisher erratum asserted".into()},
    Citation{title:"Ross and Landy1983".into(),url:"https://doi.org/10.1016/0092-8674(83)90355-0".into(),locator:"Figure5 paired nucleotide sequences and strand-specific scissile arrows; Figure8/caption assigns top−2/−3 and bottom+4/+5".into()},
    Citation{title:"Tirumalai, Healey and Landy1997".into(),url:"https://doi.org/10.1073/pnas.94.12.6104".into(),locator:"Introduction: top exchange at left overlap boundary, bottom exchange at right;3′ phosphotyrosine and incoming5′ hydroxyl are linkage chemistry, not duplex-overhang polarity".into()},
    Citation{title:"Cheo et al.2004".into(),url:"https://doi.org/10.1101/gr.2512204".into(),locator:"Figure1 site/overlap orientation and exact distinct engineered variants; installed complete vector contexts remain separately pinned".into()},
]
}
pub(crate) fn simulate(
    inputs: &[reference::Input],
    sources: &[&TrackedDuplex],
    request: &Request,
    budget: &mut Budget,
) -> Result<Fresh, Error> {
    request.validate()?;
    geometry_preflight(inputs, &request.exchange)?;
    if request.selection.batch_revision != geometry_revision(inputs, &request.exchange)? {
        return Err(format("physical selection geometry changed"));
    }
    strand_state::admit(inputs, sources)?;
    budget.reserve(request)?;
    let states = sources
        .iter()
        .map(|s| s.state_revision())
        .collect::<Result<Vec<_>, _>>()?;
    let source_pins = inputs
        .iter()
        .zip(&states)
        .enumerate()
        .map(|(input, (s, state))| SourceState {
            input,
            role: s.role.clone(),
            reference_revision: s.molecule.revision(),
            state_revision: state.clone(),
            length: s.molecule.sequence.len(),
            topology: s.molecule.topology,
        })
        .collect::<Vec<_>>();
    let context_revision = context_from_sources(&source_pins, request)?;
    let (batch, capture, mut projections) = match &request.exchange {
        Exchange::TwoParent(r) => {
            let (b, c, p) = super::simulate_physical(
                inputs,
                r,
                &request.selection,
                request.capture_limits.native()?,
            )?;
            (ReferenceBatch::TwoParent(b), c, p)
        }
        Exchange::MultiSite(r) => {
            let (b, c, p) = super::multisite::simulate_physical(
                inputs,
                r,
                &request.selection,
                request.capture_limits.native()?,
            )?;
            (ReferenceBatch::MultiSite(b), c, p)
        }
    };
    let reference = ReferenceReport {
        geometry_revision: request.selection.batch_revision.clone(),
        batch,
    };
    reference.validate_geometry(inputs, &request.exchange)?;
    if !reference.complete() {
        return Err(unsupported(
            "incomplete or unsupported full-site classification cannot authorize physical material",
        ));
    }
    let maps = capture.into_outcome().map_err(|reason| match reason {
        reference::physical::Unavailable::CaptureLimit => Error::TooLarge,
        _ => unsupported("selected graph lacks an admitted complete native strand capture"),
    })?;
    if maps.candidate_id() != request.selection.candidate_id
        || maps.input_roles() != inputs.iter().map(|s| s.role.clone()).collect::<Vec<_>>()
    {
        return Err(format("fresh graph occurrence binding changed"));
    }
    let products = reference.products(request.selection.candidate_id)?;
    if request.selection.component_id >= products.len() {
        return Err(format(
            "selected component does not exist in the complete candidate",
        ));
    }
    strand_state::crossover_nicks(sources, reference.sites(request.selection.candidate_id)?)?;
    if products.len() != maps.products().len() {
        return Err(format("reciprocal component capture is incomplete"));
    }
    let mut components = Vec::new();
    let mut selected = None;
    let mut total_bytes = 0usize;
    for (component_id, (product, map)) in products.iter().zip(maps.products()).enumerate() {
        if map.product_index() != component_id
            || map.product_revision() != product.molecule.revision()
        {
            return Err(format("actual component capture identity differs"));
        }
        let (state, mappings, bonds) = strand_state::compose(sources, product, map)?;
        let evidence = Component {
            component_id,
            reference_revision: product.molecule.revision(),
            state_revision: state.state_revision()?,
            duplex: state.duplex.summary()?,
            modifications: state.summary()?,
            top_modifications: state.top_modifications.clone(),
            bottom_modifications: state.bottom_modifications.clone(),
            mappings,
            bonds,
        };
        total_bytes = total_bytes
            .checked_add(bytes(&evidence, MAX_REPORT_BYTES)?)
            .filter(|n| *n <= MAX_REPORT_BYTES)
            .ok_or(Error::TooLarge)?;
        components.push(evidence);
        if component_id == request.selection.component_id {
            selected = Some(state);
        }
    }
    let tracked = selected.ok_or_else(|| unsupported("selected reciprocal component absent"))?;
    let mut molecule = reference.selected_document(&request.selection)?.clone();
    for key in [
        super::REFERENCE_ONLY_KEY,
        super::CHEMISTRY_UNMAPPED_KEY,
        super::RECIPE_KEY,
        super::multisite::RECIPE_KEY,
    ] {
        molecule.metadata.remove(key);
    }
    molecule.metadata.insert(
        "duplex_model".into(),
        serde_json::to_string(&tracked.duplex.summary()?).map_err(|e| format(&e.to_string()))?,
    );
    molecule
        .metadata
        .insert("recombination:physical_model".into(), MODEL_VERSION.into());
    molecule.metadata.insert(
        "recombination:conditional_exchange".into(),
        context_revision.clone(),
    );
    if tracked.top != molecule.sequence || tracked.topology != molecule.topology {
        return Err(format(
            "physical strands disagree with same-graph annotated reference",
        ));
    }
    if let Some(projections) = &mut projections {
        let selected = &components[request.selection.component_id];
        for source in projections {
            let length = inputs
                .get(source.input)
                .ok_or_else(|| format("annotation source ordinal changed"))?
                .molecule
                .sequence
                .len();
            source.reference.map = selected
                .mappings
                .iter()
                .filter(|m| {
                    m.input == source.input && m.mapping.product_strand == chemistry::Strand::Top
                })
                .map(|m| {
                    let p = &m.mapping;
                    let (source_start, source_end, reverse) =
                        if p.source_strand == chemistry::Strand::Top {
                            (p.source_start, p.source_end, p.reverse)
                        } else {
                            (length - p.source_end, length - p.source_start, !p.reverse)
                        };
                    collagene_model::annotations::MappingSegment {
                        source_start,
                        source_end,
                        destination_start: p.product_start,
                        reverse,
                    }
                })
                .collect();
            source.reference.introduced.clear();
        }
    }
    let mut report=Report{
        engine_version:ENGINE_VERSION.into(),model_version:MODEL_VERSION.into(),context_revision,request:request.clone(),sources:source_pins,reference,components,complete:true,reservations:budget.used.clone(),
        warnings:vec![
            "Completed exchange and substrate activity are explicit conditional hypotheses, not observations or predicted probabilities. No general methylation tolerance, reaction yield, host repair or product isolation is inferred.".into(),
            "Physical strand maps inherit each source atom exactly once across all reciprocal components; annotation overlap co-sourcing remains reference correspondence only.".into(),
            "Unknown/modified calls retain their original physical strands. Supported exterior nicks and terminal groups are preserved; crossover-domain nicks, ragged or mismatched strands and unrepresented chemistry refuse material.".into(),
            "Component contours do not model linking number, knots, catenation or experimentally separated molecules. Selecting a component does not remove reciprocal by-products.".into(),
            "Reservation counters bound admitted declared graph/capture budgets across operations; nested source replay retains separate actual PCR/cleavage/native limits and is not claimed as measured end-to-end runtime.".into(),
        ],citations:citations(),report_revision:String::new(),
    };
    report.report_revision = report.contents_revision()?;
    report.validate_binding(&report.context_revision)?;
    Ok(Fresh {
        report,
        molecule,
        tracked,
        projections,
    })
}

impl Report {
    fn contents_revision(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine_version,
            &self.model_version,
            &self.context_revision,
            &self.request,
            &self.sources,
            &self.reference,
            &self.components,
            self.complete,
            &self.reservations,
            &self.warnings,
            &self.citations,
        ))
    }
    pub fn validate_documentary(&self) -> Result<(), Error> {
        self.request.validate()?;
        if self.engine_version != ENGINE_VERSION
            || self.model_version != MODEL_VERSION
            || !digest(&self.context_revision)
            || !digest(&self.report_revision)
            || !(2..=5).contains(&self.sources.len())
            || self.components.is_empty()
            || self.components.len() > 32
            || !self.complete
            || self.warnings.len() > 16
            || self.warnings.iter().any(|s| s.len() > 8192)
            || self.citations.len() != 4
        {
            return Err(format("unsupported or malformed physical report"));
        }
        for (index, s) in self.sources.iter().enumerate() {
            if s.input != index
                || s.role.trim().is_empty()
                || s.role.len() > 256
                || !digest(&s.reference_revision)
                || !digest(&s.state_revision)
                || s.length == 0
                || s.length > 2_000_000
            {
                return Err(format("invalid native source-state pins"));
            }
        }
        self.reference
            .validate_binding(&self.request.selection.batch_revision)?;
        if !self.reference.complete() {
            return Err(format(
                "physical report claims incomplete reference classification",
            ));
        }
        let products = self
            .reference
            .products(self.request.selection.candidate_id)?;
        if products.len() != self.components.len()
            || self.request.selection.component_id >= products.len()
        {
            return Err(format("reciprocal components omitted"));
        }
        // Native model/tree guards above precede recursive report serialization.
        bytes(self, MAX_REPORT_BYTES)?;
        if self.reservations.reserved_reference_comparisons > 100_000_000
            || self.reservations.reserved_product_bases > 16_000_000
            || self.reservations.reserved_capture_audit_calls > 16_000_000
            || self.reservations.reserved_segments > 4096
            || self.reservations.reserved_bonds > 1024
            || self.reservations.reserved_reference_comparisons
                < self.request.limits().max_comparisons
            || self.reservations.reserved_product_bases < self.request.limits().max_product_bases
            || self.reservations.reserved_capture_audit_calls
                < self.request.capture_limits.max_audit_calls
            || self.reservations.reserved_segments < self.request.capture_limits.max_segments
            || self.reservations.reserved_bonds < self.request.capture_limits.max_bonds
        {
            return Err(format("reservation scope changed"));
        }
        let mut mappings = 0usize;
        let mut bonds = 0usize;
        for (index, (component, product)) in self.components.iter().zip(products).enumerate() {
            if component.component_id != index
                || component.reference_revision != product.molecule.revision()
                || !digest(&component.state_revision)
                || component.duplex.top_length != product.molecule.sequence.len()
                || component.duplex.bottom_length != component.duplex.top_length
                || component.duplex.bottom_start != 0
                || component.mappings.len() > 1024
                || component.bonds.len() > 256
                || component.duplex.nicks.len() > 10_000
                || component.modifications.generation.len() > 1000
                || component.top_modifications.spans.len() > 16_384
                || component.bottom_modifications.spans.len() > 16_384
            {
                return Err(format(
                    "component physical bounds or reference identity changed",
                ));
            }
            mappings = mappings
                .checked_add(component.mappings.len())
                .filter(|n| *n <= 1024)
                .ok_or(Error::TooLarge)?;
            bonds = bonds
                .checked_add(component.bonds.len())
                .filter(|n| *n <= 256)
                .ok_or(Error::TooLarge)?;
            let n = product.molecule.sequence.len();
            for strand in [chemistry::Strand::Top, chemistry::Strand::Bottom] {
                let mut intervals = component
                    .mappings
                    .iter()
                    .filter(|m| m.mapping.product_strand == strand)
                    .collect::<Vec<_>>();
                intervals.sort_by_key(|m| m.mapping.product_start);
                let mut end = 0;
                for mapped in intervals {
                    let m = &mapped.mapping;
                    if mapped.input >= self.sources.len()
                        || m.product_start != end
                        || m.product_end <= m.product_start
                        || m.product_end > n
                        || m.source_start >= m.source_end
                        || m.source_end > self.sources[mapped.input].length
                        || m.source_end - m.source_start != m.product_end - m.product_start
                        || m.reverse
                        || m.synthesized
                    {
                        return Err(format("physical atom mapping changed or synthesized"));
                    }
                    end = m.product_end;
                }
                if end != n {
                    return Err(format("physical strand coverage incomplete"));
                }
            }
            for bond in &component.bonds {
                if bond.from.input >= self.sources.len()
                    || bond.to.input >= self.sources.len()
                    || bond.boundary >= n
                    || bond.from.boundary > self.sources[bond.from.input].length
                    || bond.to.boundary > self.sources[bond.to.input].length
                    || bond.subtype == 0
                    || bond.subtype > 16
                {
                    return Err(format("invalid sealed exchange bond"));
                }
            }
            for bond in &component.bonds {
                let before = if bond.boundary == 0
                    && product.molecule.topology == collagene_model::Topology::Circular
                {
                    n
                } else {
                    bond.boundary
                };
                let a = component
                    .mappings
                    .iter()
                    .find(|m| {
                        m.mapping.product_strand == bond.strand && m.mapping.product_end == before
                    })
                    .ok_or_else(|| format("sealed bond lacks3′ source piece"))?;
                let b = component
                    .mappings
                    .iter()
                    .find(|m| {
                        m.mapping.product_strand == bond.strand
                            && m.mapping.product_start == bond.boundary
                    })
                    .ok_or_else(|| format("sealed bond lacks5′ source piece"))?;
                let boundary = |input: usize, p: usize| {
                    if self.sources[input].topology == collagene_model::Topology::Circular {
                        p % self.sources[input].length
                    } else {
                        p
                    }
                };
                if bond.from.input != a.input
                    || bond.from.strand != a.mapping.source_strand
                    || bond.from.boundary != boundary(a.input, a.mapping.source_end)
                    || bond.to.input != b.input
                    || bond.to.strand != b.mapping.source_strand
                    || bond.to.boundary != boundary(b.input, b.mapping.source_start)
                    || component.duplex.nicks.iter().any(|nick| {
                        nick.strand == bond.strand
                            && nick.position
                                == if bond.strand == chemistry::Strand::Top {
                                    bond.boundary as i64
                                } else {
                                    (n - bond.boundary) as i64 % n as i64
                                }
                    })
                {
                    return Err(format(
                        "sealed bond/source pieces or inherited nick contradict one another",
                    ));
                }
            }
            let (left, right) = match (&component.duplex.ends, product.molecule.topology) {
                (Some((a, b)), collagene_model::Topology::Linear)
                    if a.polarity == chemistry::Polarity::Blunt
                        && b.polarity == chemistry::Polarity::Blunt
                        && a.overhang.is_empty()
                        && b.overhang.is_empty() =>
                {
                    (a.chemistry, b.chemistry)
                }
                (None, collagene_model::Topology::Circular) => {
                    (chemistry::Terminus::UNKNOWN, chemistry::Terminus::UNKNOWN)
                }
                _ => return Err(format("component paired exterior shape changed")),
            };
            let retained = TrackedDuplex {
                duplex: chemistry::Duplex {
                    top: product.molecule.sequence.clone(),
                    bottom: product.molecule.sequence.reverse_complement()?,
                    bottom_start: 0,
                    topology: product.molecule.topology,
                    left,
                    right,
                    nicks: component.duplex.nicks.clone(),
                },
                top_modifications: component.top_modifications.clone(),
                bottom_modifications: component.bottom_modifications.clone(),
                generation: component.modifications.generation.clone(),
            };
            retained.validate()?;
            if retained.state_revision()? != component.state_revision
                || bounded_json::hash(&retained.summary()?)?
                    != bounded_json::hash(&component.modifications)?
                || bounded_json::hash(&retained.duplex.summary()?)?
                    != bounded_json::hash(&component.duplex)?
            {
                return Err(format("retained positional state summary changed"));
            }
        }
        let mut source_atoms = self
            .components
            .iter()
            .flat_map(|c| c.mappings.iter())
            .map(|p| {
                (
                    p.input,
                    p.mapping.source_strand == chemistry::Strand::Bottom,
                    p.mapping.source_start,
                    p.mapping.source_end,
                )
            })
            .collect::<Vec<_>>();
        source_atoms.sort_unstable();
        let mut ordinal = 0;
        for source in &self.sources {
            for bottom in [false, true] {
                let mut end = 0;
                while let Some(&(input, strand, a, b)) = source_atoms.get(ordinal) {
                    if input != source.input || strand != bottom {
                        break;
                    }
                    if a != end {
                        return Err(format(
                            "source atoms duplicated or omitted across reciprocal components",
                        ));
                    }
                    end = b;
                    ordinal += 1;
                }
                if end != source.length {
                    return Err(format("source strand conservation incomplete"));
                }
            }
        }
        if ordinal != source_atoms.len() {
            return Err(format("unknown source atoms in physical mapping"));
        }
        if context_from_sources(&self.sources, &self.request)? != self.context_revision
            || self.contents_revision()? != self.report_revision
            || bounded_json::hash(&self.citations)? != bounded_json::hash(&citations())?
        {
            return Err(format(
                "physical report context/content/source facts changed",
            ));
        }
        Ok(())
    }
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        if self.context_revision != context || !digest(context) {
            return Err(format("physical report context changed"));
        }
        self.validate_documentary()
    }
    pub fn validate_request(
        &self,
        inputs: &[reference::Input],
        states: &[String],
        request: &Request,
    ) -> Result<(), Error> {
        self.validate_binding(&revision(inputs, states, request)?)?;
        if bounded_json::hash(&self.request)? != bounded_json::hash(request)? {
            return Err(format("physical request changed"));
        }
        self.reference.validate_geometry(inputs, &request.exchange)
    }
    pub fn validate_for_operation(
        &self,
        sources: &[TopoSource],
        request: &Request,
    ) -> Result<(), Error> {
        self.validate_documentary()?;
        if sources.len() != self.sources.len()
            || sources
                .iter()
                .zip(&self.sources)
                .any(|(a, b)| a.role != b.role)
            || bounded_json::hash(&self.request)? != bounded_json::hash(request)?
        {
            return Err(format("operation role/request binding changed"));
        }
        Ok(())
    }
    pub fn protocol_lines(&self) -> Result<Vec<String>, Error> {
        self.validate_documentary()?;
        let ActivityAssumption::DeclaredActive { rationale } =
            &self.request.hypothesis.substrate_activity;
        let mut out = vec![
            format!(
                "Physical Gateway model: {}. Conditional completed exchange; substrate activity declared: {}",
                self.model_version, rationale
            ),
            format!(
                "Selected candidate{}, component{}; all{} reciprocal components retained.",
                self.request.selection.candidate_id,
                self.request.selection.component_id,
                self.components.len()
            ),
        ];
        for s in &self.sources {
            out.push(format!(
                "Source{} role{}: full reference{}; actual strand state{}.",
                s.input, s.role, s.reference_revision, s.state_revision
            ));
        }
        for c in &self.components {
            out.push(format!("Component{}: reference{}; state{}; Top{}nt Bottom{}nt;{} inherited mappings;{} completed-exchange bonds;{} retained nicks. Modified eligible calls{}, unknown{}, unmodified{}.",c.component_id,c.reference_revision,c.state_revision,c.duplex.top_length,c.duplex.bottom_length,c.mappings.len(),c.bonds.len(),c.duplex.nicks.len(),c.modifications.known_modified,c.modifications.unknown_eligible,c.modifications.known_unmodified));
            for m in &c.mappings {
                let p = &m.mapping;
                out.push(format!("Physical atoms: input{} {:?}[{}..{}) -> {:?}[{}..{}); inherited, no synthesis.",m.input,p.source_strand,p.source_start,p.source_end,p.product_strand,p.product_start,p.product_end));
            }
            for b in &c.bonds {
                out.push(format!("Completed-exchange bond {:?}@{}: input{} {:?}@{} -> input{} {:?}@{}; specificity{}.",b.strand,b.boundary,b.from.input,b.from.strand,b.from.boundary,b.to.input,b.to.strand,b.to.boundary,b.subtype));
            }
        }
        out.extend(self.warnings.clone());
        for c in &self.citations {
            out.push(format!("Source: {}; {}; {}", c.title, c.url, c.locator));
        }
        Ok(out)
    }
}

#[cfg(test)]
mod independent_tests;

fn bound_preflight(
    workspace: &Workspace,
    sources: &[BoundSource],
    exchange: &Exchange,
) -> Result<(), Error> {
    exchange.validate()?;
    if !(2..=5).contains(&sources.len()) {
        return Err(Error::TooLarge);
    }
    collagene_model::bounds::native_frame_preflight(workspace.revisions.values(), 128 << 20)?;
    workspace.validate_receipt()?;
    let mut ids = std::collections::BTreeSet::new();
    let mut borrowed = Vec::new();
    for source in sources {
        if source.input_id.trim().is_empty()
            || source.input_id.len() > 256
            || !ids.insert(&source.input_id)
        {
            return Err(format("distinct bounded source roles required"));
        }
        if let Some(g) = &source.generation {
            g.validate()?;
        }
        if let Some(selection) = &source.material {
            selection.validate()?;
            if selection.event() != &source.event || source.generation.is_some() {
                return Err(format(
                    "saved material selection/event changed or generation override attempted",
                ));
            }
        }
        borrowed.push(crate::planning::combinatorial::resolve_event(
            workspace,
            &source.event,
        )?);
    }
    reference::model_preflight(&borrowed)?;
    let mut bases = 0usize;
    for m in borrowed {
        bases = bases
            .checked_add(m.sequence.len())
            .filter(|n| *n <= 2_000_000)
            .ok_or(Error::TooLarge)?;
    }
    bytes(&(sources, exchange), 1 << 20)?;
    Ok(())
}
pub fn inspection_preflight(
    workspace: &Workspace,
    sources: &[BoundSource],
    request: &Request,
) -> Result<(), Error> {
    request.validate()?;
    bound_preflight(workspace, sources, &request.exchange)
}
pub fn inspect_revision(
    workspace: &Workspace,
    sources: &[BoundSource],
    request: &Request,
) -> Result<String, Error> {
    inspection_preflight(workspace, sources, request)?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        "inspection",
        lineage::workspace_receipt_fingerprint(workspace)?,
        sources,
        request,
    ))
}
enum BoundState {
    Original(TrackedDuplex),
    Saved(run::FreshMaterial),
}
impl BoundState {
    fn tracked(&self) -> &TrackedDuplex {
        match self {
            Self::Original(s) => s,
            Self::Saved(s) => s.tracked(),
        }
    }
}
#[cfg(not(target_arch = "wasm32"))]
fn resolve_bound(
    workspace: &Workspace,
    sources: &[BoundSource],
    replay: &mut crate::verification::replay_budget::ReplayBudget<'_>,
) -> Result<(Vec<reference::Input>, Vec<BoundState>), Error> {
    let selections = sources
        .iter()
        .filter_map(|s| s.material.clone())
        .collect::<Vec<_>>();
    let origins =
        crate::material::capsule::documentary_origins(workspace, &selections, &[])?.materials;
    let mut next_origin = origins.into_iter();
    let mut owned = Vec::new();
    let mut inputs = Vec::new();
    for source in sources {
        let molecule = crate::planning::combinatorial::resolve_event(workspace, &source.event)?;
        let state = if source.material.is_some() {
            let origin = next_origin
                .next()
                .ok_or_else(|| format("selected native origin missing"))?;
            if origin.event() != &source.event {
                return Err(format("documentary origin order/event changed"));
            }
            let (fresh, _) = origin.replay_scoped(molecule, replay, None)?;
            if fresh.incomplete() {
                return Err(unsupported(
                    "saved source reconstruction remains incomplete",
                ));
            }
            BoundState::Saved(fresh)
        } else {
            BoundState::Original(match &source.generation {
                Some(generation) => TrackedDuplex::from_input(molecule, generation)?,
                None => TrackedDuplex::from_unknown_duplex(&chemistry::Duplex::from_molecule(
                    molecule,
                )?)?,
            })
        };
        inputs.push(reference::Input {
            role: source.input_id.clone(),
            molecule: molecule.clone(),
        });
        owned.push(state);
    }
    Ok((inputs, owned))
}
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect(
    workspace: &Workspace,
    sources: &[BoundSource],
    request: &Request,
) -> Result<Inspection, Error> {
    workspace.validate()?;

    workspace.validate_receipt()?;
    let context_revision = inspect_revision(workspace, sources, request)?;
    let mut cleavage = tracked_duplex::CleavageBudget::new(100_000_000)?;
    let mut replay = crate::verification::replay_budget::ReplayBudget::shared_job(&mut cleavage);
    let (inputs, owned) = resolve_bound(workspace, sources, &mut replay)?;
    let states = owned.iter().map(BoundState::tracked).collect::<Vec<_>>();
    let fresh = simulate(&inputs, &states, request, &mut replay.physical)?;
    let inspection = Inspection {
        context_revision,
        workspace_fingerprint: lineage::workspace_receipt_fingerprint(workspace)?,
        sources: sources.to_vec(),
        report: fresh.report,
    };
    inspection.validate_request(workspace, sources, request)?;
    Ok(inspection)
}

impl Inspection {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        if !digest(context)
            || self.context_revision != context
            || !digest(&self.workspace_fingerprint)
            || !(2..=5).contains(&self.sources.len())
        {
            return Err(format("inspection binding changed"));
        }
        self.report.validate_documentary()?;
        if self.sources.len() != self.report.sources.len()
            || self
                .sources
                .iter()
                .zip(&self.report.sources)
                .any(|(a, b)| a.input_id != b.role || a.event.revision != b.reference_revision)
        {
            return Err(format("inspection source/event/native pins changed"));
        }
        let expected = bounded_json::hash(&(
            ENGINE_VERSION,
            "inspection",
            &self.workspace_fingerprint,
            &self.sources,
            &self.report.request,
        ))?;
        if expected != context {
            return Err(format("inspection request provenance changed"));
        }
        bytes(self, MAX_REPORT_BYTES)?;
        Ok(())
    }
    pub fn validate_request(
        &self,
        workspace: &Workspace,
        sources: &[BoundSource],
        request: &Request,
    ) -> Result<(), Error> {
        self.validate_binding(&inspect_revision(workspace, sources, request)?)?;
        if bounded_json::hash(&self.sources)? != bounded_json::hash(&sources)?
            || bounded_json::hash(&self.report.request)? != bounded_json::hash(request)?
        {
            return Err(format("inspection declaration changed"));
        }
        Ok(())
    }
}

dto! {
    pub struct Discovery {
        pub context_revision:String,
        pub workspace_fingerprint:String,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, BoundSource, 5>")]
        pub sources:Vec<BoundSource>,
        pub exchange:Exchange,
        pub geometry:ReferenceReport,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, SourceState, 5>")]
        pub states:Vec<SourceState>,
    }
}
pub fn discovery_revision(
    workspace: &Workspace,
    sources: &[BoundSource],
    exchange: &Exchange,
) -> Result<String, Error> {
    bound_preflight(workspace, sources, exchange)?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        "bound-geometry-discovery",
        lineage::workspace_receipt_fingerprint(workspace)?,
        sources,
        exchange,
    ))
}
#[cfg(not(target_arch = "wasm32"))]
pub fn discover_bound(
    workspace: &Workspace,
    sources: &[BoundSource],
    exchange: &Exchange,
) -> Result<Discovery, Error> {
    workspace.validate()?;

    workspace.validate_receipt()?;
    let context_revision = discovery_revision(workspace, sources, exchange)?;
    let mut cleavage = tracked_duplex::CleavageBudget::new(100_000_000)?;
    let mut replay = crate::verification::replay_budget::ReplayBudget::shared_job(&mut cleavage);
    let (inputs, owned) = resolve_bound(workspace, sources, &mut replay)?;
    let states = inputs
        .iter()
        .zip(&owned)
        .enumerate()
        .map(|(input, (m, state))| {
            Ok(SourceState {
                input,
                role: m.role.clone(),
                reference_revision: m.molecule.revision(),
                state_revision: state.tracked().state_revision()?,
                length: m.molecule.sequence.len(),
                topology: m.molecule.topology,
            })
        })
        .collect::<Result<Vec<_>, Error>>()?;
    let geometry = discover(&inputs, exchange)?;
    let discovery = Discovery {
        context_revision,
        workspace_fingerprint: lineage::workspace_receipt_fingerprint(workspace)?,
        sources: sources.to_vec(),
        exchange: exchange.clone(),
        geometry,
        states,
    };
    discovery.validate_request(workspace, sources, exchange)?;
    Ok(discovery)
}
impl Discovery {
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        if self.context_revision != context
            || !digest(context)
            || !digest(&self.workspace_fingerprint)
            || !(2..=5).contains(&self.sources.len())
            || self.states.len() != self.sources.len()
        {
            return Err(format("bound geometry discovery context changed"));
        }
        self.geometry
            .validate_binding(self.geometry.geometry_revision())?;
        for (index, (source, state)) in self.sources.iter().zip(&self.states).enumerate() {
            if source.input_id != state.role
                || source.event.revision != state.reference_revision
                || state.input != index
                || !digest(&state.state_revision)
                || state.length == 0
                || state.length > 2_000_000
            {
                return Err(format("bound geometry discovery source state pins changed"));
            }
        }
        if bounded_json::hash(&(
            ENGINE_VERSION,
            "bound-geometry-discovery",
            &self.workspace_fingerprint,
            &self.sources,
            &self.exchange,
        ))? != context
        {
            return Err(format("bound geometry declaration changed"));
        }
        bytes(self, MAX_REPORT_BYTES)?;
        Ok(())
    }
    pub fn validate_request(
        &self,
        workspace: &Workspace,
        sources: &[BoundSource],
        exchange: &Exchange,
    ) -> Result<(), Error> {
        self.validate_binding(&discovery_revision(workspace, sources, exchange)?)?;
        if bounded_json::hash(&self.sources)? != bounded_json::hash(&sources)?
            || bounded_json::hash(&self.exchange)? != bounded_json::hash(exchange)?
        {
            return Err(format("bound geometry discovery request changed"));
        }
        Ok(())
    }
    pub fn selection(&self, candidate_id: usize, component_id: usize) -> Result<Selection, Error> {
        self.validate_binding(&self.context_revision)?;
        if self
            .geometry
            .products(candidate_id)?
            .get(component_id)
            .is_none()
        {
            return Err(format("discovered component not retained"));
        }
        Ok(Selection {
            batch_revision: self.geometry.geometry_revision.clone(),
            candidate_id,
            component_id,
        })
    }
}
