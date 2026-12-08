//! Builder declarations for source-bound BP/LR exchange and its reciprocal products.
#[cfg(not(target_arch = "wasm32"))]
use super::native_sources::NativeSources;
use super::{Placement, Workflow};
use crate::cloning::recombination::reference::{self, Reaction};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Settings {
    pub reaction: Reaction,
    pub sources: [String; 2],
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub candidate_id: Option<usize>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub component_id: Option<usize>,
    pub activity_rationale: String,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub bp_pcr_annealing: Option<usize>,
    pub bp_pcr_reverse: bool,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            reaction: Reaction::BP,
            sources: [String::new(), String::new()],
            candidate_id: None,
            component_id: None,
            activity_rationale: "Gateway substrates are declared active under the selected completed-exchange model.".into(),
            bp_pcr_annealing: None,
            bp_pcr_reverse: false,
        }
    }
}
impl Settings {
    /// A declaration draft, without selecting products from target sequence.
    pub fn suggested(workflow: &Workflow, reaction: Reaction) -> Self {
        let mut ids = Vec::new();
        if let Some(builder) = &workflow.builder {
            for placement in &builder.arrangement {
                if let Placement::Component { component, .. } = placement {
                    if !ids.contains(component) {
                        ids.push(component.clone());
                    }
                }
            }
        }
        for component in &workflow.components {
            if !ids.contains(&component.id) {
                ids.push(component.id.clone());
            }
        }
        if reaction == Reaction::BP && ids.len() >= 2 {
            let topology = |id: &str| {
                workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|input| input.id == id)
                    .map(|input| input.molecule.topology)
            };
            if topology(&ids[0]) == Some(collagene_model::Topology::Circular)
                && topology(&ids[1]) == Some(collagene_model::Topology::Linear)
            {
                ids.swap(0, 1);
            }
        }
        let reverse = ids
            .first()
            .and_then(|id| {
                workflow.builder.as_ref().and_then(|builder| {
                    builder
                        .arrangement
                        .iter()
                        .find_map(|placement| match placement {
                            Placement::Component { component, reverse } if component == id => {
                                Some(*reverse)
                            }
                            _ => None,
                        })
                })
            })
            .unwrap_or(false);
        Self {
            reaction,
            sources: [
                ids.first().cloned().unwrap_or_default(),
                ids.get(1).cloned().unwrap_or_default(),
            ],
            bp_pcr_reverse: reverse,
            ..Self::default()
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        if self
            .sources
            .iter()
            .any(|id| id.len() > 256 || id.chars().any(char::is_control))
            || !self.sources[0].is_empty() && self.sources[0] == self.sources[1]
            || self.candidate_id.is_some_and(|id| id >= 64)
            || self.component_id.is_some_and(|id| id >= 4)
            || self.activity_rationale.trim().is_empty()
            || self.activity_rationale.len() > 4096
            || self.activity_rationale.chars().any(char::is_control)
            || self
                .bp_pcr_annealing
                .is_some_and(|length| !(8..=80).contains(&length))
        {
            return Err("Invalid Gateway source, product or PCR settings.".into());
        }
        if self.bp_pcr_annealing.is_some() && self.reaction != Reaction::BP {
            return Err("Adding attB sites by PCR is available for BP reactions.".into());
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn choices(&self, workflow: &Workflow) -> Result<Choices, String> {
        let sources = NativeSources::frozen(workflow);
        self.choices_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn choices_with_sources(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
    ) -> Result<Choices, String> {
        sources.admit_captures()?;
        let context = Context::new(self, workflow, sources)?;
        let crate::cloning::recombination::physical::ReferenceBatch::TwoParent(batch) =
            &context.geometry.batch
        else {
            return Err("Gateway two-source discovery changed reaction type.".into());
        };
        let mut candidates = Vec::new();
        for candidate in &batch.reference.candidates {
            let mut products = Vec::new();
            for (component_id, product) in candidate.products.iter().enumerate() {
                products.push(ProductChoice {
                    component_id,
                    name: format!(
                        "Product {} · {} bp · {}",
                        component_id + 1,
                        product.molecule.sequence.len(),
                        if product.molecule.topology == collagene_model::Topology::Circular {
                            "circular"
                        } else {
                            "linear"
                        }
                    ),
                    length: product.molecule.sequence.len(),
                    topology: product.molecule.topology,
                    segments: product.segments.clone(),
                    junctions: product.junctions.clone(),
                    proposed: context.propose(workflow, self, &product.segments)?,
                });
            }
            candidates.push(CandidateChoice {
                id: candidate.id,
                name: format!(
                    "Exchange {} · {}",
                    candidate.id + 1,
                    candidate
                        .sites
                        .iter()
                        .map(|site| {
                            format!(
                                "att{:?}{} {}:{}{}",
                                site.family,
                                site.subtype,
                                site.input + 1,
                                site.start + 1,
                                if site.reverse { "−" } else { "+" }
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(" / ")
                ),
                sites: candidate.sites.clone(),
                products,
            });
        }
        let choices = Choices {
            geometry_revision: context.geometry.geometry_revision().into(),
            sources: [
                SourceChoice {
                    component: self.sources[0].clone(),
                    name: workflow.component(&self.sources[0])?.label.clone(),
                    length: context.inputs[0].molecule.sequence.len(),
                    topology: context.inputs[0].molecule.topology,
                    prepared_by_pcr: self.bp_pcr_annealing.is_some(),
                    prefix: context.prefix.clone(),
                    suffix: context.suffix.clone(),
                },
                SourceChoice {
                    component: self.sources[1].clone(),
                    name: workflow.component(&self.sources[1])?.label.clone(),
                    length: context.inputs[1].molecule.sequence.len(),
                    topology: context.inputs[1].molecule.topology,
                    prepared_by_pcr: false,
                    prefix: String::new(),
                    suffix: String::new(),
                },
            ],
            candidates,
        };
        choices.validate_receipt(workflow, self)?;
        Ok(choices)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn compile(
        &self,
        workflow: &Workflow,
    ) -> Result<Vec<crate::planning::plan::Operation>, String> {
        let sources = NativeSources::frozen(workflow);
        self.compile_with_sources(workflow, &sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn compile_with_sources(
        &self,
        workflow: &Workflow,
        sources: &NativeSources<'_>,
    ) -> Result<Vec<crate::planning::plan::Operation>, String> {
        sources.admit_captures()?;
        use crate::{
            cloning::recombination::{self, physical},
            planning::plan::Operation,
        };
        let mut context = Context::new(self, workflow, sources)?;
        let physical::ReferenceBatch::TwoParent(batch) = &context.geometry.batch else {
            return Err("Gateway two-source discovery changed reaction type.".into());
        };
        let candidate = match self.candidate_id {
            Some(id) => batch.reference.candidates.iter().find(|candidate| candidate.id == id)
                .ok_or("The selected Gateway exchange is unavailable for these sources.")?,
            None => match batch.reference.candidates.as_slice() {
                [candidate] => candidate,
                [] => return Err("No compatible attachment sites were found. Choose sources with matching attB/attP sites for BP or attL/attR sites for LR.".into()),
                _ => return Err("Choose the Gateway attachment-site exchange.".into()),
            },
        };
        let circular = workflow
            .builder
            .as_ref()
            .ok_or("Add a workflow builder first.")?
            .circular;
        let matching = candidate
            .products
            .iter()
            .enumerate()
            .filter(|(_, product)| {
                (product.molecule.topology == collagene_model::Topology::Circular) == circular
            })
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        let component_id =
            match self.component_id {
                Some(id) => {
                    if !matching.contains(&id) {
                        return Err("Choose a Gateway product with the intended topology.".into());
                    }
                    id
                }
                None => match matching.as_slice() {
                    [id] => *id,
                    [] => {
                        return Err(
                            "This Gateway exchange does not produce the intended topology.".into(),
                        );
                    }
                    _ => return Err(
                        "Choose the intended Gateway product; reciprocal products are retained."
                            .into(),
                    ),
                },
            };
        let request = physical::Request {
            exchange: context.exchange,
            selection: recombination::Selection {
                batch_revision: context.geometry.geometry_revision().into(),
                candidate_id: candidate.id,
                component_id,
            },
            hypothesis: physical::Hypothesis::completed(self.activity_rationale.clone())
                .map_err(|error| error.to_string())?,
            capture_limits: Default::default(),
        };
        request.validate().map_err(|error| error.to_string())?;
        context.steps.push(Operation::PhysicalRecombine {
            sources: context.sources,
            request,
        });
        Ok(context.steps)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct SourceChoice {
    pub component: String,
    pub name: String,
    pub length: usize,
    pub topology: collagene_model::Topology,
    pub prepared_by_pcr: bool,
    pub prefix: String,
    pub suffix: String,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ProductChoice {
    pub component_id: usize,
    pub name: String,
    pub length: usize,
    pub topology: collagene_model::Topology,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, reference::SegmentMap, 1024>"
    )]
    pub segments: Vec<reference::SegmentMap>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, reference::Junction, 4>"
    )]
    pub junctions: Vec<reference::Junction>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ProposedPiece, 64>")]
    pub proposed: Vec<ProposedPiece>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum ProposedPiece {
    Source {
        input_id: String,
        start: usize,
        end: usize,
        reverse: bool,
    },
    Spacer {
        bases: String,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct CandidateChoice {
    pub id: usize,
    pub name: String,
    pub sites: [reference::SiteHit; 4],
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ProductChoice, 4>")]
    pub products: Vec<ProductChoice>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Choices {
    pub geometry_revision: String,
    pub sources: [SourceChoice; 2],
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, CandidateChoice, 64>")]
    pub candidates: Vec<CandidateChoice>,
}

impl Choices {
    pub fn validate_receipt(&self, workflow: &Workflow, settings: &Settings) -> Result<(), String> {
        use std::collections::BTreeSet;
        let invalid = || "Gateway source choices do not match this workflow.".to_string();
        settings.validate()?;
        if self.geometry_revision.len() != 64
            || !self
                .geometry_revision
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
            || self.candidates.len() > 64
        {
            return Err(invalid());
        }
        let mut tails = Vec::new();
        for (index, source) in self.sources.iter().enumerate() {
            let component = workflow.component(&settings.sources[index])?;
            let input = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == component.id)
                .ok_or_else(invalid)?;
            let prepared = index == 0 && settings.bp_pcr_annealing.is_some();
            if source.component != component.id
                || source.name != component.label
                || source.prepared_by_pcr != prepared
                || source.name.len() > 512
                || source.prefix.len() > 100
                || source.suffix.len() > 100
                || !source
                    .prefix
                    .bytes()
                    .chain(source.suffix.bytes())
                    .all(|base| b"ACGT".contains(&base))
            {
                return Err(invalid());
            }
            let expected = if prepared {
                if source.prefix.is_empty()
                    || source.suffix.is_empty()
                    || source.topology != collagene_model::Topology::Linear
                {
                    return Err(invalid());
                }
                (component.end - component.start)
                    .checked_add(source.prefix.len())
                    .and_then(|length| length.checked_add(source.suffix.len()))
                    .ok_or_else(invalid)?
            } else {
                if !source.prefix.is_empty()
                    || !source.suffix.is_empty()
                    || source.topology != input.molecule.topology
                {
                    return Err(invalid());
                }
                input.molecule.sequence.len()
            };
            if source.length != expected || source.length == 0 {
                return Err(invalid());
            }
            for tail in [&source.prefix, &source.suffix] {
                if !tail.is_empty() {
                    tails.push(tail.clone());
                    tails.push(super::reverse_complement(tail)?);
                }
            }
        }
        let valid_site = |site: &reference::SiteHit| {
            self.sources.get(site.input).is_some_and(|source| {
                site.certain
                    && match settings.reaction {
                        Reaction::BP => {
                            matches!(site.family, reference::Family::B | reference::Family::P)
                        }
                        Reaction::LR => {
                            matches!(site.family, reference::Family::L | reference::Family::R)
                        }
                    }
                    && matches!(site.subtype, 1 | 2)
                    && !site.variant_id.is_empty()
                    && site.variant_id.len() <= 256
                    && site.start < source.length
                    && site.length > 0
                    && site.length <= source.length
                    && site.start.checked_add(site.length).is_some_and(|end| {
                        source.topology == collagene_model::Topology::Circular
                            || end <= source.length
                    })
                    && site.switch_boundary <= source.length * 2
                    && site.overlap_positions.len() == 7
                    && site
                        .overlap_positions
                        .iter()
                        .all(|position| *position < source.length)
            })
        };
        let mut candidate_ids = BTreeSet::new();
        for candidate in &self.candidates {
            if candidate.id >= 64
                || !candidate_ids.insert(candidate.id)
                || candidate.name.is_empty()
                || candidate.name.len() > 4096
                || candidate.products.is_empty()
                || candidate.products.len() > 4
                || candidate.sites.iter().any(|site| !valid_site(site))
            {
                return Err(invalid());
            }
            let mut product_ids = BTreeSet::new();
            for product in &candidate.products {
                if product.component_id >= 4
                    || !product_ids.insert(product.component_id)
                    || product.name.is_empty()
                    || product.name.len() > 4096
                    || product.length == 0
                    || product.length
                        > self
                            .sources
                            .iter()
                            .map(|source| source.length)
                            .sum::<usize>()
                    || product.segments.len() > 1024
                    || product.junctions.len() > 4
                    || product.proposed.is_empty()
                    || product.proposed.len() > 64
                {
                    return Err(invalid());
                }
                let mut cursor = 0;
                for segment in &product.segments {
                    if segment.output_start != cursor
                        || segment.output_start >= segment.output_end
                        || segment.output_end > product.length
                        || segment.source_start >= segment.source_end
                        || segment.output_end - segment.output_start
                            != segment.source_end - segment.source_start
                        || self
                            .sources
                            .get(segment.input)
                            .is_none_or(|source| segment.source_end > source.length)
                    {
                        return Err(invalid());
                    }
                    cursor = segment.output_end;
                }
                if cursor != product.length
                    || product.junctions.iter().any(|junction| {
                        junction.output_boundary > product.length
                            || !matches!(junction.subtype, 1 | 2)
                            || junction.product_overlap_positions.len() != 7
                            || junction
                                .product_overlap_positions
                                .iter()
                                .any(|position| *position >= product.length)
                            || junction
                                .parents
                                .iter()
                                .any(|site| !valid_site(site) || !candidate.sites.contains(site))
                            || junction.matched_output_variants.len() > 64
                            || junction
                                .matched_output_variants
                                .iter()
                                .any(|variant| variant.len() > 256)
                    })
                {
                    return Err(invalid());
                }
                let mut length = 0usize;
                for piece in &product.proposed {
                    let n = match piece {
                        ProposedPiece::Source {
                            input_id,
                            start,
                            end,
                            ..
                        } => {
                            if !settings.sources.contains(input_id) {
                                return Err(invalid());
                            }
                            let source = workflow
                                .plan
                                .inputs
                                .iter()
                                .find(|input| input.id == *input_id)
                                .ok_or_else(invalid)?;
                            let n = end
                                .checked_sub(*start)
                                .filter(|length| {
                                    *length > 0 && *length <= source.molecule.sequence.len()
                                })
                                .ok_or_else(invalid)?;
                            if *start >= source.molecule.sequence.len()
                                || *end > source.molecule.sequence.len()
                                    && source.molecule.topology
                                        != collagene_model::Topology::Circular
                            {
                                return Err(invalid());
                            }
                            n
                        }
                        ProposedPiece::Spacer { bases } => {
                            if bases.is_empty()
                                || bases.len() > 1000
                                || !bases.bytes().all(|base| b"ACGT".contains(&base))
                                || !tails.iter().any(|tail| tail.contains(bases))
                            {
                                return Err(invalid());
                            }
                            bases.len()
                        }
                    };
                    length = length.checked_add(n).ok_or_else(invalid)?;
                }
                if length != product.length {
                    return Err(invalid());
                }
            }
        }
        Ok(())
    }

    /// Explicitly adopt the selected source/site path as the new declaration.
    /// Original source documents and method operands remain immutable.
    pub fn apply_product(
        &self,
        workflow: &mut Workflow,
        settings: &Settings,
        candidate_id: usize,
        component_id: usize,
    ) -> Result<(), String> {
        self.validate_receipt(workflow, settings)?;
        let product = self
            .candidates
            .iter()
            .find(|candidate| candidate.id == candidate_id)
            .and_then(|candidate| {
                candidate
                    .products
                    .iter()
                    .find(|product| product.component_id == component_id)
            })
            .ok_or("Choose a Gateway product first.")?;
        let mut next = workflow.clone();
        let mut arrangement = Vec::new();
        for piece in &product.proposed {
            match piece {
                ProposedPiece::Spacer { bases } => arrangement.push(Placement::Spacer {
                    bases: bases.clone(),
                }),
                ProposedPiece::Source {
                    input_id,
                    start,
                    end,
                    reverse,
                } => {
                    let original = workflow.component(input_id)?.clone();
                    let input = workflow
                        .plan
                        .inputs
                        .iter()
                        .find(|input| input.id == *input_id)
                        .ok_or("Gateway source is unavailable.")?;
                    let existing = next
                        .components
                        .iter()
                        .find(|component| {
                            component.parent_input.as_deref() == Some(input_id.as_str())
                                && component.start == *start
                                && component.end == *end
                                && component.reverse == *reverse
                        })
                        .map(|component| component.id.clone());
                    let id = if let Some(id) = existing {
                        id
                    } else {
                        next.capture(
                            &input.molecule,
                            original.document.clone(),
                            original.event.clone(),
                            Some((*start, *end)),
                            *reverse,
                        )?;
                        let component = next
                            .components
                            .last_mut()
                            .ok_or("Gateway source fragment was not captured.")?;
                        component.parent_input = Some(input_id.clone());
                        component.material_origin = original.material_origin.clone();
                        component.digest_capture = original.digest_capture.clone();
                        component.id.clone()
                    };
                    arrangement.push(Placement::Component {
                        component: id,
                        reverse: *reverse,
                    });
                }
            }
        }
        let builder = next
            .builder
            .as_mut()
            .ok_or("Add a workflow builder first.")?;
        builder.arrangement = arrangement;
        builder.circular = product.topology == collagene_model::Topology::Circular;
        if let Some(super::BuilderMethod::Recombination(current)) = &mut builder.method {
            current.candidate_id = Some(candidate_id);
            current.component_id = Some(component_id);
        }
        next.plan.steps.clear();
        next.validate_structure()?;
        *workflow = next;
        Ok(())
    }
}

#[cfg(not(target_arch = "wasm32"))]
struct Context {
    prefix: String,
    suffix: String,
    steps: Vec<crate::planning::plan::Operation>,
    sources: Vec<crate::planning::plan::TopoSource>,
    inputs: Vec<reference::Input>,
    exchange: crate::cloning::recombination::physical::Exchange,
    geometry: crate::cloning::recombination::physical::ReferenceReport,
}
#[cfg(not(target_arch = "wasm32"))]
impl Context {
    fn new(
        settings: &Settings,
        workflow: &Workflow,
        native_sources: &NativeSources<'_>,
    ) -> Result<Self, String> {
        use crate::{
            cloning::recombination::{self, physical},
            planning::plan::{Source, TopoSource},
        };
        settings.validate()?;
        workflow.validate_structure()?;
        let mut inputs = Vec::with_capacity(2);
        let mut sources = Vec::with_capacity(2);
        let mut steps = Vec::new();
        for id in &settings.sources {
            workflow
                .component(id)
                .map_err(|_| "Choose both Gateway sources.".to_string())?;
            let input = workflow
                .plan
                .inputs
                .iter()
                .find(|input| input.id == *id)
                .ok_or("Choose both Gateway sources.")?;
            inputs.push(reference::Input {
                role: id.clone(),
                molecule: input.molecule.clone(),
            });
            sources.push(TopoSource {
                role: id.clone(),
                source: if id == &settings.sources[0] && settings.bp_pcr_annealing.is_some() {
                    Source::Input(id.clone())
                } else {
                    native_sources.template(id, &mut steps)?
                },
            });
        }
        let profile = recombination::ProfileSnapshot::manufacturer_context()
            .map_err(|error| error.to_string())?;
        if let Some(length) = settings.bp_pcr_annealing {
            let (mut preparation, product) = Self::bp_pcr(
                workflow,
                native_sources,
                &settings.sources[0],
                length,
                settings.bp_pcr_reverse,
                &profile.profile,
            )?;
            let offset = steps.len();
            for operation in &mut preparation {
                for source in operation.sources_mut() {
                    if let Source::Step(index) = source {
                        *index += offset;
                    }
                }
            }
            steps.extend(preparation);
            inputs[0].molecule = product;
            sources[0].source = Source::Step(steps.len() - 1);
        }
        let exchange =
            physical::Exchange::TwoParent(recombination::Request::new(profile, settings.reaction));
        let geometry = physical::discover(&inputs, &exchange)
            .map_err(|error| format!("Gateway site discovery: {error}"))?;
        if !geometry.complete() {
            return Err(
                "Gateway site discovery is incomplete or contains unsupported site combinations."
                    .into(),
            );
        }
        let (prefix, suffix) = match steps.last() {
            Some(crate::planning::plan::Operation::Pcr {
                forward, reverse, ..
            }) => (
                forward.tail.clone(),
                super::reverse_complement(&reverse.tail)?,
            ),
            _ => (String::new(), String::new()),
        };
        Ok(Self {
            prefix,
            suffix,
            steps,
            sources,
            inputs,
            exchange,
            geometry,
        })
    }
    /// Project the selected graph's source intervals into a new declaration.
    /// No bases are read from a recombined product or from the intended target.
    fn propose(
        &self,
        workflow: &Workflow,
        settings: &Settings,
        segments: &[reference::SegmentMap],
    ) -> Result<Vec<ProposedPiece>, String> {
        let mut proposed = Vec::new();
        for segment in segments {
            let id = settings
                .sources
                .get(segment.input)
                .ok_or("Gateway source mapping is unavailable.")?;
            if segment.input == 0 && !self.prefix.is_empty() {
                let component = workflow.component(id)?;
                let source = workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|input| input.id == *id)
                    .ok_or("Gateway source is unavailable.")?;
                let gene_start = self.prefix.len();
                let gene_end = gene_start
                    .checked_add(component.end - component.start)
                    .ok_or("Gateway source interval is too large.")?;
                let suffix_end = gene_end
                    .checked_add(self.suffix.len())
                    .ok_or("Gateway source interval is too large.")?;
                let mut pieces = Vec::new();
                for (start, end, literal) in [
                    (0, gene_start, Some(self.prefix.as_str())),
                    (gene_start, gene_end, None),
                    (gene_end, suffix_end, Some(self.suffix.as_str())),
                ] {
                    let a = segment.source_start.max(start);
                    let b = segment.source_end.min(end);
                    if a >= b {
                        continue;
                    }
                    if let Some(literal) = literal {
                        pieces.push(ProposedPiece::Spacer {
                            bases: literal
                                .get(a - start..b - start)
                                .ok_or("Gateway tail projection is out of bounds.")?
                                .into(),
                        });
                    } else {
                        // The prepared amplicon's middle frame can be the
                        // original bottom strand. Map its interval back to the
                        // immutable original top-reference coordinates.
                        let start = if settings.bp_pcr_reverse {
                            component.end.checked_sub(b - gene_start)
                        } else {
                            component.start.checked_add(a - gene_start)
                        }
                        .ok_or("Gateway source interval is too large.")?
                            % source.molecule.sequence.len();
                        pieces.push(ProposedPiece::Source {
                            input_id: id.clone(),
                            start,
                            end: start + b - a,
                            reverse: settings.bp_pcr_reverse,
                        });
                    }
                }
                if segment.reverse {
                    pieces.reverse();
                    for piece in &mut pieces {
                        match piece {
                            ProposedPiece::Source { reverse, .. } => *reverse = !*reverse,
                            ProposedPiece::Spacer { bases } => {
                                *bases = super::reverse_complement(bases)?
                            }
                        }
                    }
                }
                proposed.extend(pieces);
            } else {
                proposed.push(ProposedPiece::Source {
                    input_id: id.clone(),
                    start: segment.source_start,
                    end: segment.source_end,
                    reverse: segment.reverse,
                });
            }
        }
        if proposed.len() > 64 {
            return Err("Gateway source proposal has too many fragments.".into());
        }
        Ok(proposed)
    }
    fn bp_pcr(
        workflow: &Workflow,
        sources: &NativeSources<'_>,
        id: &str,
        length: usize,
        reverse: bool,
        profile: &reference::Profile,
    ) -> Result<
        (
            Vec<crate::planning::plan::Operation>,
            collagene_model::Molecule,
        ),
        String,
    > {
        use crate::{
            chemistry::Strand,
            planning::plan::Operation,
            sequence::analysis::{self, Primer},
        };
        use collagene_model::{Molecule, Topology};
        let site = |subtype| {
            let mut matching = profile.variants.iter().filter(|variant| {
                variant.family == reference::Family::B && variant.subtype == subtype
            });
            let first = matching
                .next()
                .ok_or("Supported attB primer site is unavailable.")?;
            if matching.next().is_some() {
                return Err("Choose an unambiguous supported attB primer profile.");
            }
            Ok(first.sequence.as_str())
        };
        let b1 = site(1)?;
        let b2 = site(2)?;
        let selected = workflow.piece(id, false)?;
        if selected.len()
            < length
                .checked_mul(2)
                .ok_or("PCR annealing length is too large.")?
        {
            return Err(
                "Select a longer insert or reduce the Gateway PCR annealing length.".into(),
            );
        }
        let [forward_name, reverse_name] = workflow.generated_primer_names(id)?;
        let mut forward = Primer::new(
            forward_name.clone(),
            &selected[..length],
            if reverse { b2 } else { b1 },
        )
        .map_err(|error| error.to_string())?;
        let mut reverse_primer = Primer::new(
            reverse_name.clone(),
            &super::reverse_complement(&selected[selected.len() - length..])?,
            if reverse { b1 } else { b2 },
        )
        .map_err(|error| error.to_string())?;
        let input = workflow
            .plan
            .inputs
            .iter()
            .find(|input| input.id == id)
            .ok_or("Gateway PCR source is unavailable.")?;
        let mut preparation = Vec::new();
        let template_strand = if reverse { Strand::Bottom } else { Strand::Top };
        let template;
        let products = if reverse {
            let (native_template, tracked) =
                sources.prepare(id, Some(&Default::default()), None, &mut preparation)?;
            template = native_template;
            std::mem::swap(&mut forward, &mut reverse_primer);
            forward.name = forward_name;
            reverse_primer.name = reverse_name;
            crate::cloning::pcr::source::Template::fresh(&input.molecule, &tracked, Strand::Bottom)
                .and_then(|frame| frame.geometries_with_usage(&forward, &reverse_primer))
                .map_err(|error| error.to_string())?
                .0
        } else {
            template = sources.template(id, &mut preparation)?;
            analysis::simulate_pcr_geometry(&input.molecule, &forward, &reverse_primer)
                .map_err(|error| error.to_string())?
        };
        let [product] = products.as_slice() else {
            return Err("Gateway PCR primers must amplify one source interval. Change the annealing length.".into());
        };
        let expected = format!(
            "{}{}{}",
            forward.tail,
            if reverse {
                super::reverse_complement(&selected)?
            } else {
                selected
            },
            super::reverse_complement(&reverse_primer.tail)?
        );
        if product.product.sequence.as_str() != expected
            || product.product.template_strand != template_strand
        {
            return Err("Gateway PCR does not reconstruct the selected source interval.".into());
        }
        let molecule = Molecule::dna(
            format!("{} attB PCR", input.molecule.name),
            product.product.sequence.as_str(),
            Topology::Linear,
        )
        .map_err(|error| error.to_string())?;
        preparation.push(Operation::Pcr {
            binding: None,
            template,
            forward,
            reverse: reverse_primer,
            template_strand,
            parental_template_treatment: None,
        });
        Ok((preparation, molecule))
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
pub(super) mod tests {
    use super::*;
    use crate::{
        planning::plan::{DesignPlan, Operation},
        verification::{
            engine::{plan_target_matches, verify},
            evidence::Status,
        },
    };
    use collagene_model::{Molecule, Topology};
    const INSERT: &str = "ACAAGTTTGTACAAAAAAGCAGGCTATGCCGTAAACCCAGCTTTCTTGTACAAAGTGGT";
    fn donor() -> Molecule {
        let bases = include_str!("../../../../recombination/tests/fixtures/pdonr221_seq.txt")
            .split_whitespace()
            .collect::<String>();
        Molecule::dna("Donor", &bases, Topology::Circular).unwrap()
    }
    pub(in crate::planning::workflow) fn bp() -> (Workflow, Settings) {
        let mut workflow = Workflow::new("BP entry clone".into());
        let insert = Molecule::dna("Insert", INSERT, Topology::Linear).unwrap();
        let binding = crate::documents::history::DocumentHistory::new("insert", insert.clone())
            .unwrap()
            .binding();
        workflow
            .capture(
                &insert,
                binding.document_id,
                binding.event_id,
                Some((8, 51)),
                false,
            )
            .unwrap();
        let donor = donor();
        let binding = crate::documents::history::DocumentHistory::new("donor", donor.clone())
            .unwrap()
            .binding();
        workflow
            .capture(
                &donor,
                binding.document_id,
                binding.event_id,
                Some((2902, donor.sequence.len() + 651)),
                false,
            )
            .unwrap();
        workflow.builder.as_mut().unwrap().arrangement = vec![
            Placement::Component {
                component: "component-2".into(),
                reverse: false,
            },
            Placement::Component {
                component: "component-1".into(),
                reverse: false,
            },
        ];
        let settings = Settings {
            sources: ["component-1".into(), "component-2".into()],
            ..Settings::default()
        };
        (workflow, settings)
    }
    fn verify_generated(
        workflow: &Workflow,
        settings: &Settings,
    ) -> (
        DesignPlan,
        crate::verification::evidence::VerificationReport,
    ) {
        let target = workflow.target().unwrap();
        let mut plan = workflow.plan.clone();
        plan.name = workflow.name.clone();
        plan.target_revision = target.revision();
        plan.steps = settings.compile(workflow).unwrap();
        let report = verify(&plan, &target);
        assert_eq!(
            report.status,
            Status::ConsistentUnderAssumptions,
            "{:?}",
            report.findings
        );
        assert!(plan_target_matches(
            &plan,
            report.final_product().unwrap(),
            &target
        ));
        (plan, report)
    }
    #[test]
    fn bp_builder_keeps_real_attachment_sites_and_all_reciprocal_products() {
        let (workflow, settings) = bp();
        let choices = settings.choices(&workflow).unwrap();
        assert_eq!(choices.candidates.len(), 1);
        assert_eq!(choices.candidates[0].products.len(), 2);
        assert!(choices.candidates[0].sites.iter().all(|site| site.certain));
        let product = choices.candidates[0]
            .products
            .iter()
            .find(|product| product.topology == Topology::Circular)
            .unwrap();
        let mut adopted = workflow.clone();
        choices
            .apply_product(
                &mut adopted,
                &settings,
                choices.candidates[0].id,
                product.component_id,
            )
            .unwrap();
        let count = adopted.components.len();
        choices
            .apply_product(
                &mut adopted,
                &settings,
                choices.candidates[0].id,
                product.component_id,
            )
            .unwrap();
        assert_eq!(adopted.components.len(), count);
        verify_generated(&adopted, &settings);
        let mut corrupt = choices.clone();
        corrupt.candidates[0].products[0].proposed =
            vec![ProposedPiece::Spacer { bases: "A".into() }];
        assert!(corrupt.validate_receipt(&workflow, &settings).is_err());
        let (plan, report) = verify_generated(&workflow, &settings);
        assert!(matches!(
            plan.steps.as_slice(),
            [Operation::PhysicalRecombine { .. }]
        ));
        let physical = report
            .step_reports
            .iter()
            .find_map(|step| step.physical_recombination())
            .unwrap();
        assert_eq!(physical.components.len(), 2);
        assert!(physical.complete);
    }
    #[test]
    fn lr_requires_the_intended_reciprocal_product_to_be_selected() {
        let entry = include_str!("../../../../recombination/tests/fixtures/pentr_dtopo_seq.txt")
            .split_whitespace()
            .collect::<String>();
        let destination = include_str!("../../../../recombination/tests/fixtures/pdest14_seq.txt")
            .split_whitespace()
            .collect::<String>();
        let mut workflow = Workflow::new("LR expression clone".into());
        workflow
            .capture(
                &Molecule::dna("Entry", &entry, Topology::Circular).unwrap(),
                "entry".into(),
                "event".into(),
                Some((651, 721)),
                false,
            )
            .unwrap();
        workflow
            .capture(
                &Molecule::dna("Destination", &destination, Topology::Circular).unwrap(),
                "destination".into(),
                "event".into(),
                Some((1904, destination.len() + 74)),
                false,
            )
            .unwrap();
        workflow.builder.as_mut().unwrap().arrangement = vec![
            Placement::Component {
                component: "component-1".into(),
                reverse: false,
            },
            Placement::Component {
                component: "component-2".into(),
                reverse: false,
            },
        ];
        let mut settings = Settings {
            reaction: Reaction::LR,
            sources: ["component-1".into(), "component-2".into()],
            ..Settings::default()
        };
        assert!(
            settings
                .compile(&workflow)
                .unwrap_err()
                .contains("Choose the intended")
        );
        let choices = settings.choices(&workflow).unwrap();
        // The declared retained entry interval identifies this source path,
        // without using the target sequence or a target-based candidate search.
        settings.component_id = choices.candidates[0]
            .products
            .iter()
            .find(|product| {
                product.segments.iter().any(|segment| {
                    segment.input == 0 && segment.source_start <= 680 && segment.source_end > 680
                })
            })
            .map(|product| product.component_id);
        assert!(settings.component_id.is_some());
        verify_generated(&workflow, &settings);
    }
    #[test]
    fn optional_bp_pcr_adds_profile_pinned_attb_tails_to_an_original_interval() {
        let mut state = 551u64;
        let bases = (0..120)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize] as char
            })
            .collect::<String>();
        let mut workflow = Workflow::new("PCR + BP entry clone".into());
        workflow
            .capture(
                &Molecule::dna("Gene", &bases, Topology::Linear).unwrap(),
                "gene".into(),
                "event".into(),
                Some((20, 70)),
                false,
            )
            .unwrap();
        let donor = donor();
        workflow
            .capture(
                &donor,
                "donor".into(),
                "event".into(),
                Some((2902, donor.sequence.len() + 651)),
                false,
            )
            .unwrap();
        let profile = reference::manufacturer_context_profile().unwrap();
        let b1 = profile
            .variants
            .iter()
            .find(|variant| variant.family == reference::Family::B && variant.subtype == 1)
            .unwrap();
        let b2 = profile
            .variants
            .iter()
            .find(|variant| variant.family == reference::Family::B && variant.subtype == 2)
            .unwrap();
        let right = super::super::reverse_complement(&b2.sequence).unwrap();
        workflow.builder.as_mut().unwrap().arrangement = vec![
            Placement::Component {
                component: "component-2".into(),
                reverse: false,
            },
            Placement::Spacer {
                bases: b1.sequence[8..].into(),
            },
            Placement::Component {
                component: "component-1".into(),
                reverse: false,
            },
            Placement::Spacer {
                bases: right[..right.len() - 8].into(),
            },
        ];
        let settings = Settings {
            sources: ["component-1".into(), "component-2".into()],
            bp_pcr_annealing: Some(20),
            ..Settings::default()
        };
        for reverse in [false, true] {
            let mut workflow = workflow.clone();
            if let Placement::Component {
                reverse: orientation,
                ..
            } = &mut workflow.builder.as_mut().unwrap().arrangement[2]
            {
                *orientation = reverse;
            }
            let mut settings = settings.clone();
            settings.bp_pcr_reverse = reverse;
            let before = serde_json::to_value(&workflow.plan.inputs).unwrap();
            let available = settings.choices(&workflow).unwrap();
            let product = available.candidates[0]
                .products
                .iter()
                .find(|product| product.topology == Topology::Circular)
                .unwrap();
            let mut adopted = workflow.clone();
            available
                .apply_product(
                    &mut adopted,
                    &settings,
                    available.candidates[0].id,
                    product.component_id,
                )
                .unwrap();
            verify_generated(&adopted, &settings);
            let (plan, report) = verify_generated(&workflow, &settings);
            if reverse {
                assert!(matches!(
                    plan.steps.as_slice(),
                    [
                        Operation::DeclareSourceModifications { .. },
                        Operation::Pcr {
                            template: crate::planning::plan::Source::Step(0),
                            template_strand: crate::chemistry::Strand::Bottom,
                            ..
                        },
                        Operation::PhysicalRecombine { .. },
                    ]
                ));
            } else {
                assert!(matches!(
                    plan.steps.as_slice(),
                    [Operation::Pcr { .. }, Operation::PhysicalRecombine { .. }]
                ));
            }
            assert_eq!(report.reconstructed_count(), if reverse { 3 } else { 2 });
            assert_eq!(serde_json::to_value(&workflow.plan.inputs).unwrap(), before);
        }
    }
}
