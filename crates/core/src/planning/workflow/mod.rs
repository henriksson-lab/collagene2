pub mod annealing;
pub mod authoring;
pub mod authoring_catalog;
pub mod enzyme_selection;
pub mod golden_gate;
pub mod lab_settings;
pub mod ligation;
pub mod method_stage;
pub mod mutagenesis;
#[cfg(not(target_arch = "wasm32"))]
mod native_sources;
pub mod overlap;
pub mod preparation;
pub mod primer_analysis;
pub mod recombination;
pub mod topo;

#[cfg(not(target_arch = "wasm32"))]
use crate::verification::{
    engine::plan_target_matches,
    evidence::{Status, VerificationReport},
};
use crate::{
    chemistry::Strand,
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
use serde::{Deserialize, Serialize};

pub const MAX_FILE_BYTES: usize = 8 * 1024 * 1024;
const MAX_BASES: usize = 500_000;
const MAGIC: &[u8] = b"CG2WORKFLOW\x0e";

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Component {
    pub id: String,
    /// A source-derived view of another frozen input, never a new material source.
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub parent_input: Option<String>,
    pub label: String,
    pub document: String,
    pub event: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub digest_capture: Option<enzyme_selection::DigestCapture>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub material_origin: Option<crate::material::run::MaterialOrigin>,
}
impl Component {
    /// Original-source spans in captured order. Circular ranges may cross zero
    /// once, represented by an unwrapped end coordinate above source length.
    pub fn source_spans(&self, source: &Molecule) -> Result<Vec<(usize, usize)>, String> {
        let length = source.sequence.len();
        if self.start >= self.end
            || self.start >= length
            || self.end - self.start > length
            || (self.end > length && source.topology != Topology::Circular)
        {
            return Err("Captured range is outside its source.".into());
        }
        if self.end <= length {
            Ok(vec![(self.start, self.end)])
        } else {
            Ok(vec![(self.start, length), (0, self.end - length)])
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Placement {
    Component { component: String, reverse: bool },
    Spacer { bases: String },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum BuilderMethod {
    Overlap(overlap::Settings),
    GoldenGate(golden_gate::Settings),
    Mutagenesis(mutagenesis::Settings),
    RestrictionLigation(ligation::Settings),
    BluntLigation(ligation::Settings),
    TaCloning(ligation::Settings),
    Recombination(recombination::Settings),
    Annealing(annealing::Settings),
    Topo(topo::Settings),
}
impl BuilderMethod {
    pub fn preparations(&self) -> Option<&[preparation::ComponentPreparation]> {
        match self {
            Self::Overlap(settings) => Some(&settings.preparations),
            Self::GoldenGate(settings) => Some(&settings.preparations),
            _ => self
                .ligation_settings()
                .map(|settings| settings.preparations.as_slice()),
        }
    }
    pub fn preparations_mut(&mut self) -> Option<&mut Vec<preparation::ComponentPreparation>> {
        match self {
            Self::Overlap(settings) => Some(&mut settings.preparations),
            Self::GoldenGate(settings) => Some(&mut settings.preparations),
            Self::RestrictionLigation(settings)
            | Self::BluntLigation(settings)
            | Self::TaCloning(settings) => Some(&mut settings.preparations),
            _ => None,
        }
    }
    pub fn ligation_settings(&self) -> Option<&ligation::Settings> {
        match self {
            Self::RestrictionLigation(settings)
            | Self::BluntLigation(settings)
            | Self::TaCloning(settings) => Some(settings),
            _ => None,
        }
    }
    pub fn ligation_settings_mut(&mut self) -> Option<&mut ligation::Settings> {
        match self {
            Self::RestrictionLigation(settings)
            | Self::BluntLigation(settings)
            | Self::TaCloning(settings) => Some(settings),
            _ => None,
        }
    }
    /// Withdraw every declaration bound to a removed source before its local ID
    /// can be reused by another captured component.
    pub fn remove_component(&mut self, id: &str) {
        use preparation::Preparation;
        if let Some(preparations) = self.preparations_mut() {
            preparations.retain(|entry| {
                entry.component != id
                    && match &entry.preparation {
                        Preparation::Anneal { bottom, .. } => bottom != id,
                        Preparation::Supplied { input, .. } => input != id,
                        _ => true,
                    }
            });
        }
        match self {
            Self::Overlap(settings) if settings.backbone.as_deref() == Some(id) => {
                settings.backbone = None;
            }
            Self::Mutagenesis(settings) if settings.component == id => {
                settings.component.clear();
                settings.options = Default::default();
            }
            Self::Recombination(settings) => {
                if settings.sources.iter().any(|source| source == id) {
                    for source in &mut settings.sources {
                        if source == id {
                            source.clear();
                        }
                    }
                    settings.candidate_id = None;
                    settings.component_id = None;
                }
            }
            Self::Annealing(settings) if settings.top == id || settings.bottom == id => {
                if settings.top == id {
                    settings.top.clear();
                }
                if settings.bottom == id {
                    settings.bottom.clear();
                }
                settings.candidate_index = None;
            }
            Self::Topo(settings) => {
                let before = settings.sources.len();
                settings.sources.retain(
                    |binding| !matches!(&binding.source, Source::Input(source) if source == id),
                );
                if settings.sources.len() != before {
                    settings.preparation = None;
                    settings.orientation = None;
                    settings.component = None;
                    settings.seed = None;
                }
            }
            _ => (),
        }
    }
    /// Seed conventional preparations without inventing a restriction-site choice.
    /// Existing recipes and their explicit primer/treatment settings are retained.
    pub fn prepare_components(&mut self, components: &[String]) {
        use crate::cloning::ligation::tailing::TailingBase;
        if matches!(self, Self::Overlap(_) | Self::GoldenGate(_)) {
            let preparations = self.preparations_mut().unwrap();
            for component in components {
                if !preparations
                    .iter()
                    .any(|entry| entry.component == *component)
                {
                    preparations.push(preparation::ComponentPreparation {
                        component: component.clone(),
                        preparation: preparation::Preparation::Pcr {
                            tail: None,
                            phosphorylate: false,
                            primers: None,
                        },
                    });
                }
            }
            return;
        }
        let kind = match self {
            Self::RestrictionLigation(_) => 0,
            Self::BluntLigation(_) => 1,
            Self::TaCloning(_) => 2,
            _ => return,
        };
        let settings = self.ligation_settings_mut().unwrap();
        for (index, component) in components.iter().enumerate() {
            if settings
                .preparations
                .iter()
                .any(|entry| &entry.component == component)
            {
                continue;
            }
            let preparation = if kind == 0 {
                preparation::Preparation::Digest {
                    generation: None,
                    enzymes: Vec::new(),
                    fragment_index: 0,
                    conditions: None,
                    pcr: None,
                    product_flanks: None,
                    repair: None,
                    tail: None,
                    end_treatment: None,
                }
            } else {
                preparation::Preparation::Pcr {
                    tail: if kind == 2 {
                        Some(if index == 0 {
                            TailingBase::T
                        } else {
                            TailingBase::A
                        })
                    } else {
                        None
                    },
                    phosphorylate: true,
                    primers: None,
                }
            };
            settings
                .preparations
                .push(preparation::ComponentPreparation {
                    component: component.clone(),
                    preparation,
                });
        }
    }
    pub fn uses_supporting_component(&self, id: &str) -> bool {
        match self {
            Self::Annealing(settings)=>settings.bottom==id,
            Self::Topo(settings)=>settings.sources.iter().any(|binding|matches!(&binding.source, Source::Input(source) if source==id)),
            Self::Recombination(settings)=>settings.sources.iter().any(|source|source==id),
            _=>self.ligation_settings().is_some_and(|settings|settings.preparations.iter().any(|entry|matches!(&entry.preparation,preparation::Preparation::Anneal {bottom,..} if bottom==id))),
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        match self {
            Self::Overlap(settings) => settings.validate(),
            Self::GoldenGate(settings) => settings.validate(),
            Self::Mutagenesis(settings) => settings.validate(),
            Self::RestrictionLigation(settings)
            | Self::BluntLigation(settings)
            | Self::TaCloning(settings) => settings.validate(),
            Self::Recombination(settings) => settings.validate(),
            Self::Annealing(settings) => settings.validate(),
            Self::Topo(settings) => settings.validate(),
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Builder {
    pub enabled: bool,
    pub method: Option<BuilderMethod>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Placement, 64>")]
    pub arrangement: Vec<Placement>,
    pub circular: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Workflow {
    pub name: String,
    pub lab_settings: lab_settings::LabSettings,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub source_context: Option<crate::documents::workspace::Workspace>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, topo::PreparationDeclaration, 256>"
    )]
    pub topo_preparations: Vec<topo::PreparationDeclaration>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Component, 32>")]
    pub components: Vec<Component>,
    pub builder: Option<Builder>,
    pub plan: DesignPlan,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Assessment {
    pub status: AssessmentStatus,
    pub detail: String,
    pub product: Option<Molecule>,
    pub protocol_target: Option<Molecule>,
}
/// Machine-readable scientific state. Presentation wording never controls eligibility.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum AssessmentStatus {
    CannotCheck,
    ProductCalculated,
    MatchesBuilder,
    SequenceMatches,
    BuilderMismatch,
}
impl AssessmentStatus {
    pub fn label(self) -> &'static str {
        match self {
            Self::CannotCheck => "Cannot yet check",
            Self::ProductCalculated => "Product calculated",
            Self::MatchesBuilder => "Matches builder",
            Self::SequenceMatches => "Sequence matches",
            Self::BuilderMismatch => "Does not match builder",
        }
    }
    pub fn builder_matches(self) -> bool {
        matches!(self, Self::MatchesBuilder | Self::SequenceMatches)
    }
}
impl Assessment {
    pub fn label(&self) -> &'static str {
        self.status.label()
    }
    pub fn ready(&self, builder_enabled: bool) -> bool {
        (if builder_enabled {
            self.status.builder_matches()
        } else {
            self.status == AssessmentStatus::ProductCalculated
        }) && self.product.is_some()
            && self.protocol_target.is_some()
    }
}
impl Workflow {
    pub fn new(name: String) -> Self {
        Self {
            plan: DesignPlan {
                standard: None,
                name: name.clone(),
                target_revision: String::new(),
                inputs: vec![],
                steps: vec![],
            },
            name,
            lab_settings: lab_settings::LabSettings::default(),
            source_context: None,
            topo_preparations: Vec::new(),
            components: vec![],
            builder: Some(Builder {
                enabled: true,
                method: None,
                arrangement: vec![],
                circular: true,
            }),
        }
    }
    /// Rebuild derived steps; incomplete builder drafts retain no stale workflow.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn refresh_builder(&mut self) -> Result<(), String> {
        let compiled = {
            let sources = native_sources::NativeSources::frozen(self);
            sources.admit_captures()?;
            self.compile_builder(&sources)
        };
        self.adopt_builder(compiled)
    }
    /// Compile against one immutable source frame before changing derived steps.
    #[cfg(not(target_arch = "wasm32"))]
    fn compile_builder(
        &self,
        sources: &native_sources::NativeSources<'_>,
    ) -> Option<Result<Vec<Operation>, String>> {
        let builder = self.builder.as_ref().filter(|builder| builder.enabled)?;
        Some(if builder.method.is_none() {
            Ok(Vec::new())
        } else {
            self.generate_with_sources(sources)
        })
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn adopt_builder(
        &mut self,
        compiled: Option<Result<Vec<Operation>, String>>,
    ) -> Result<(), String> {
        let Some(compiled) = compiled else {
            return Ok(());
        };
        match compiled {
            Ok(steps) => {
                self.plan.steps = steps;
                self.prune_topo_preparations()?;
                Ok(())
            }
            Err(error) => {
                self.plan.steps.clear();
                self.prune_topo_preparations()?;
                Err(error)
            }
        }
    }
    /// A successful manual edit takes ownership from the builder atomically.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn edit_steps(
        &mut self,
        change: impl FnOnce(&mut Self) -> Result<(), String>,
    ) -> Result<(), String> {
        let mut next = self.clone();
        change(&mut next)?;
        if let Some(builder) = &mut next.builder {
            builder.enabled = false;
        }
        next.prune_topo_preparations()?;
        next.validate()?;
        *self = next;
        Ok(())
    }
    pub fn builder_enabled(&self) -> bool {
        self.builder.as_ref().is_some_and(|b| b.enabled)
    }
    pub fn capture(
        &mut self,
        source: &Molecule,
        document: String,
        event: String,
        range: Option<(usize, usize)>,
        reverse: bool,
    ) -> Result<(), String> {
        let (start, end) = range.unwrap_or((0, source.sequence.len()));
        if source.sequence.alphabet() != Alphabet::Dna
            || start >= end
            || start >= source.sequence.len()
            || end - start > source.sequence.len()
            || (end > source.sequence.len() && source.topology != Topology::Circular)
        {
            return Err("Choose a nonempty DNA range or a DNA document.".into());
        }
        if self.components.len() >= 32 || self.plan.inputs.len() >= 32 {
            return Err("A workflow supports up to 32 captured components.".into());
        }
        if source.sequence.len()
            + self
                .plan
                .inputs
                .iter()
                .map(|p| p.molecule.sequence.len())
                .sum::<usize>()
            > MAX_BASES
        {
            return Err("Captured templates exceed 500,000 bases.".into());
        }
        source.validate().map_err(|e| e.to_string())?;
        let id = (1..=64)
            .map(|i| format!("component-{i}"))
            .find(|id| self.plan.inputs.iter().all(|p| p.id != *id))
            .ok_or("Component limit reached")?;
        let label = format!("{} · {}–{}", source.name, start + 1, end);
        self.components.push(Component {
            id: id.clone(),
            parent_input: None,
            label,
            document,
            event,
            start,
            end,
            reverse,
            digest_capture: None,
            material_origin: None,
        });
        self.plan.inputs.push(PlanInput {
            id,
            revision: source.revision(),
            molecule: source.clone(),
        });
        Ok(())
    }
    pub fn component(&self, id: &str) -> Result<&Component, String> {
        self.components
            .iter()
            .find(|c| c.id == id)
            .ok_or_else(|| "Component is unavailable.".into())
    }
    /// Follow explicit source edges. Model equality checks the claimed edge;
    /// equality never discovers ancestry or establishes physical material.
    pub fn source_input(&self, input: &str) -> Result<&str, String> {
        let mut current = self
            .plan
            .inputs
            .iter()
            .find(|source| source.id == input)
            .ok_or("Captured input is unavailable.")?;
        let mut seen = std::collections::BTreeSet::new();
        loop {
            if !seen.insert(current.id.as_str()) {
                return Err("Source-derived component edges must be acyclic.".into());
            }
            let Some(parent) = self
                .components
                .iter()
                .find(|component| component.id == current.id)
                .and_then(|component| component.parent_input.as_ref())
            else {
                return Ok(&current.id);
            };
            let original = self
                .plan
                .inputs
                .iter()
                .find(|source| source.id == *parent)
                .ok_or("The component's parent source is unavailable.")?;
            if original.revision != current.revision {
                return Err("A source-derived component changed its frozen source model.".into());
            }
            current = original;
        }
    }
    pub fn piece(&self, id: &str, reverse: bool) -> Result<String, String> {
        let c = self.component(id)?;
        let source = self
            .plan
            .inputs
            .iter()
            .find(|p| p.id == id)
            .ok_or("Captured template is unavailable.")?;
        let mut bases = String::new();
        for (start, end) in c.source_spans(&source.molecule)? {
            bases.push_str(&source.molecule.sequence.as_str()[start..end]);
        }
        if reverse {
            reverse_complement(&bases)
        } else {
            Ok(bases)
        }
    }

    pub fn intended_flanks(&self, component: &str) -> Option<&preparation::PrimerTails> {
        let settings = self
            .builder
            .as_ref()?
            .method
            .as_ref()?
            .ligation_settings()?;
        match &settings
            .preparations
            .iter()
            .find(|entry| entry.component == component)?
            .preparation
        {
            preparation::Preparation::Digest { product_flanks, .. } => product_flanks.as_ref(),
            _ => None,
        }
    }
    pub fn added_tail(
        &self,
        component: &str,
    ) -> Option<crate::cloning::ligation::tailing::TailingBase> {
        let settings = self
            .builder
            .as_ref()?
            .method
            .as_ref()?
            .ligation_settings()?;
        match &settings
            .preparations
            .iter()
            .find(|entry| entry.component == component)?
            .preparation
        {
            preparation::Preparation::Digest { tail, .. }
            | preparation::Preparation::Pcr { tail, .. } => *tail,
            preparation::Preparation::Anneal { .. } | preparation::Preparation::Supplied { .. } => {
                None
            }
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn target(&self) -> Result<Molecule, String> {
        self.validate_structure()?;
        let builder = self.builder.as_ref().ok_or("No builder attached.")?;
        if let Some(BuilderMethod::Mutagenesis(settings)) = &builder.method {
            return settings.target(self);
        }
        if builder.arrangement.is_empty() {
            return Err("Arrange components to define the intended product.".into());
        }
        let mut bases = String::new();
        for p in &builder.arrangement {
            match p {
                Placement::Component { component, reverse } => {
                    let flanks = self.intended_flanks(component);
                    if let Some(flanks) = flanks {
                        bases.push_str(&flanks.prefix);
                    }
                    bases.push_str(&self.piece(component, *reverse)?);
                    if let Some(flanks) = flanks {
                        bases.push_str(&flanks.suffix);
                    }
                    if let Some(tail) = self.added_tail(component) {
                        bases.push_str(tail.as_str());
                    }
                }
                Placement::Spacer { bases: spacer } => bases.push_str(spacer),
            }
            if bases.len() > MAX_BASES {
                return Err("Intended product exceeds 500,000 bases.".into());
            }
        }
        Molecule::dna(
            &self.name,
            &bases,
            if builder.circular {
                Topology::Circular
            } else {
                Topology::Linear
            },
        )
        .map_err(|e| e.to_string())
    }
    pub fn generated_primer_names(&self, id: &str) -> Result<[String; 2], String> {
        use crate::cloning::pcr::primer_names::generated_name;
        let label = |component: &Component| -> Result<(String, usize, usize), String> {
            let source = self.source_input(&component.id)?;
            let input = self
                .plan
                .inputs
                .iter()
                .find(|input| input.id == source)
                .ok_or("PCR template is unavailable.")?;
            component.source_spans(&input.molecule)?;
            let end = (component.end - 1) % input.molecule.sequence.len() + 1;
            Ok((input.molecule.name.clone(), component.start, end))
        };
        let component = self.component(id)?;
        let (source, start, end) = label(component)?;
        let base = generated_name(&source, start, end, false);
        let mut ordinal = 1;
        for earlier in &self.components {
            if earlier.id == id {
                break;
            }
            let (name, a, b) = label(earlier)?;
            if generated_name(&name, a, b, false) == base {
                ordinal += 1;
            }
        }
        let source = if ordinal == 1 {
            source
        } else {
            format!("{source}_{ordinal}")
        };
        Ok([
            generated_name(&source, start, end, false),
            generated_name(&source, start, end, true),
        ])
    }
    pub fn default_pcr(
        &self,
        id: &str,
        reverse: bool,
        prefix: &str,
        suffix: &str,
    ) -> Result<Operation, String> {
        // Amplify the captured reference orientation. For a reversed placement,
        // the reverse primer carries the incoming arm; its copied reference-strand
        // suffix is the reverse complement of that arm.
        // assembly then orients the actual PCR fragment, without inventing a
        // Bottom source or an extra experimental PCR step.
        let bases = self.piece(id, false)?;
        if bases.len() < 24 {
            return Err("PCR preparation needs at least 24 selected bases.".into());
        }
        let n = 20.min(bases.len() / 2);
        let forward_tail = if reverse {
            reverse_complement(suffix)?
        } else {
            prefix.into()
        };
        let reverse_tail = if reverse {
            prefix.to_owned()
        } else {
            reverse_complement(suffix)?
        };
        if forward_tail.len() > 100 || reverse_tail.len() > 100 {
            return Err("Spacer and overlap require a primer tail longer than 100 bases.".into());
        }
        let [forward_name, reverse_name] = self.generated_primer_names(id)?;
        Ok(Operation::Pcr {
            binding: Some(crate::planning::plan::PcrBinding {
                component: Some(id.into()),
                start: self.component(id)?.start,
                end: self.component(id)?.end,
            }),
            template: Source::Input(id.into()),
            forward: Primer::new(forward_name, &bases[..n], &forward_tail)
                .map_err(|e| e.to_string())?,
            reverse: Primer::new(
                reverse_name,
                &reverse_complement(&bases[bases.len() - n..])?,
                &reverse_tail,
            )
            .map_err(|e| e.to_string())?,
            template_strand: Strand::Top,
            parental_template_treatment: None,
        })
    }

    pub fn available_components(&self) -> Vec<&Component> {
        self.components
            .iter()
            .filter(|c| {
                !self.builder.as_ref().is_some_and(|builder| {
                    builder.arrangement.iter().any(
                        |p| matches!(p,Placement::Component {component,..} if component == &c.id),
                    ) || builder
                        .method
                        .as_ref()
                        .is_some_and(|method| method.uses_supporting_component(&c.id))
                })
            })
            .collect()
    }
    pub fn place_component(&mut self, id: &str) -> Result<(), String> {
        let component = self.component(id)?.clone();
        let builder = self.builder.as_mut().ok_or("Add builder first.")?;
        if builder.arrangement.len() >= 64 {
            return Err("At most 64 construct entries.".into());
        }
        if builder
            .arrangement
            .iter()
            .any(|p| matches!(p,Placement::Component {component,..} if component == id))
        {
            return Err("This component is already in the construct.".into());
        }
        builder.arrangement.push(Placement::Component {
            component: component.id,
            reverse: component.reverse,
        });
        self.ensure_preparations();
        Ok(())
    }
    /// Preserve frozen digest captures and complete reconstructed linear material
    /// before applying method defaults. Existing recipes remain explicit state.
    pub fn ensure_preparations(&mut self) {
        let Some(builder) = self.builder.as_mut() else {
            return;
        };
        let components = builder
            .arrangement
            .iter()
            .filter_map(|placement| match placement {
                Placement::Component { component, .. } => Some(component.clone()),
                Placement::Spacer { .. } => None,
            })
            .collect::<Vec<_>>();
        let Some(method) = builder.method.as_mut() else {
            return;
        };
        if let Some(preparations) = method.preparations_mut() {
            for id in &components {
                if preparations.iter().any(|entry| entry.component == *id) {
                    continue;
                }
                let Some(component) = self.components.iter().find(|component| component.id == *id)
                else {
                    continue;
                };
                let preparation = if let Some(capture) = &component.digest_capture {
                    preparation::Preparation::Digest {
                        generation: None,
                        enzymes: capture
                            .recipe
                            .selection
                            .enzymes
                            .iter()
                            .map(|enzyme| enzyme.id.clone())
                            .collect(),
                        fragment_index: capture.fragment_index,
                        conditions: capture.recipe.conditions.clone(),
                        pcr: None,
                        product_flanks: None,
                        repair: None,
                        tail: None,
                        end_treatment: None,
                    }
                } else if component.material_origin.is_some()
                    && self.plan.inputs.iter().any(|input| {
                        input.id == *id
                            && input.molecule.topology == Topology::Linear
                            && component.start == 0
                            && component.end == input.molecule.sequence.len()
                    })
                {
                    // Full reconstructed products remain supplied material.
                    // Unknown declarations preserve their native terminal state.
                    preparation::Preparation::Supplied {
                        input: id.clone(),
                        generation: None,
                        acquisition: preparation::Acquisition::Supplied,
                        left: crate::chemistry::Terminus::UNKNOWN,
                        right: crate::chemistry::Terminus::UNKNOWN,
                    }
                } else {
                    continue;
                };
                preparations.push(preparation::ComponentPreparation {
                    component: id.clone(),
                    preparation,
                });
            }
        }
        method.prepare_components(&components);
    }

    pub fn add_spacer(&mut self, bases: &str) -> Result<(), String> {
        let bases = Sequence::dna(bases).map_err(|e| e.to_string())?;
        if bases.is_empty() || bases.len() > 1000 {
            return Err("Enter 1–1,000 spacer bases.".into());
        }
        let builder = self.builder.as_mut().ok_or("Add builder first.")?;
        if builder.arrangement.len() >= 64 {
            return Err("At most 64 construct entries.".into());
        }
        builder.arrangement.push(Placement::Spacer {
            bases: bases.as_str().into(),
        });
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn generate(&self) -> Result<Vec<Operation>, String> {
        let sources = native_sources::NativeSources::frozen(self);
        self.generate_with_sources(&sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn generate_with_sources(
        &self,
        sources: &native_sources::NativeSources<'_>,
    ) -> Result<Vec<Operation>, String> {
        sources.admit_captures()?;
        self.target()?;
        let builder = self.builder.as_ref().ok_or("No builder attached.")?;
        let mut steps = match builder.method.as_ref().ok_or("Choose a cloning method.")? {
            BuilderMethod::Overlap(settings) => settings.compile_with_sources(self, sources),
            BuilderMethod::GoldenGate(settings) => settings.compile_with_sources(self, sources),
            BuilderMethod::Mutagenesis(settings) => settings.compile_with_sources(self, sources),
            BuilderMethod::RestrictionLigation(settings)
            | BuilderMethod::BluntLigation(settings)
            | BuilderMethod::TaCloning(settings) => settings.compile_with_sources(self, sources),
            BuilderMethod::Recombination(settings) => settings.compile_with_sources(self, sources),
            BuilderMethod::Annealing(settings) => settings.compile_with_sources(self, sources),
            BuilderMethod::Topo(settings) => settings.compile_with_sources(self, sources),
        }?;
        self.apply_pcr_cleanup(&mut steps)?;
        self.lab_settings.validate_for_steps(&steps)?;
        Ok(steps)
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn apply_pcr_cleanup(&self, steps: &mut [Operation]) -> Result<(), String> {
        use crate::cloning::pcr::template_carryover::Treatment;
        use crate::cloning::restriction::catalog::ProfileRef;
        use lab_settings::PcrCleanup;
        for (index, operation) in steps.iter_mut().enumerate() {
            match operation {
                Operation::Pcr {
                    parental_template_treatment,
                    ..
                } => {
                    if self.lab_settings.pcr_cleanup == PcrCleanup::GelExtraction
                        && parental_template_treatment.is_some()
                    {
                        return Err(format!(
                            "PCR step {} already specifies DpnI treatment; choose DpnI cleanup or remove that treatment.",
                            index + 1
                        ));
                    }
                    if self.lab_settings.pcr_cleanup == PcrCleanup::DpnI {
                        if self.lab_settings.pcr_polymerase.adds_a_overhang() {
                            return Err("DpnI cleanup cannot interrupt the selected polymerase’s A-tailing step.".into());
                        }
                        if parental_template_treatment.is_none() {
                            *parental_template_treatment = Some(Treatment {
                                profile: ProfileRef::dpni_current()
                                    .map_err(|error| error.to_string())?,
                                conditions: None,
                            });
                        }
                    }
                }
                Operation::PcrWithMismatches { .. }
                    if self.lab_settings.pcr_cleanup == PcrCleanup::DpnI =>
                {
                    return Err("DpnI cleanup is not supported for mismatch-PCR steps.".into());
                }
                _ => (),
            }
        }
        Ok(())
    }

    pub fn remove_component(&mut self, id: &str) -> Result<(), String> {
        if self
            .components
            .iter()
            .any(|component| component.parent_input.as_deref() == Some(id))
        {
            return Err("Remove the source-derived pieces before removing their source.".into());
        }
        if !self.builder_enabled()
            && self.plan.steps.iter().any(|op| {
                op.sources()
                    .iter()
                    .any(|s| matches!(s,Source::Input(input) if input == id))
                    || op
                        .pcr_binding()
                        .and_then(|binding| binding.component.as_deref())
                        == Some(id)
            })
        {
            return Err(
                "This component is used by a step. Change or remove that step first.".into(),
            );
        }
        if self.builder_enabled() {
            self.plan.steps.clear();
            self.topo_preparations.clear();
        }
        self.components.retain(|c| c.id != id);
        self.plan.inputs.retain(|p| p.id != id);
        if let Some(builder) = &mut self.builder {
            builder
                .arrangement
                .retain(|p| !matches!(p,Placement::Component {component,..} if component == id));
            if let Some(method) = builder.method.as_mut() {
                method.remove_component(id);
            }
        }
        Ok(())
    }
    /// Checked TOPO acceptance consumes an independently declared target. A
    /// workflow-only calculation cannot supply an independent target.
    pub fn validate_manual_target(&self) -> Result<(), String> {
        if !self.builder_enabled()
            && self
                .plan
                .steps
                .iter()
                .any(|operation| matches!(operation, Operation::CheckedTopo { .. }))
        {
            return Err("Convert checked TOPO to a TOPO projection before editing stages.".into());
        }
        Ok(())
    }
    /// Explicitly withdraw target acceptance while retaining the exact physical
    /// preparation, selected component and seed. Projection grants no downstream
    /// duplex authority; native processing remains a separate operation.
    pub fn convert_topo_projection(&mut self, index: usize) -> Result<(), String> {
        let preparation = if self.builder_enabled() {
            self.builder
                .as_ref()
                .and_then(|b| b.method.as_ref())
                .and_then(|method| match method {
                    BuilderMethod::Topo(settings) => settings.preparation.clone(),
                    _ => None,
                })
        } else {
            None
        };
        let operation = match self
            .plan
            .steps
            .get(index)
            .cloned()
            .ok_or("Step unavailable.")?
        {
            Operation::CheckedTopo {
                sources,
                request,
                selection,
                ..
            } => Operation::Topo {
                sources,
                request,
                selection,
            },
            _ => return Err("Choose a checked TOPO step.".into()),
        };
        let mut next = self.clone();
        if let (Some(preparation), Operation::Topo { request, .. }) = (preparation, &operation) {
            next.remember_topo_preparation(preparation, request)?;
        }
        next.plan = next
            .plan
            .replaced(index, operation)
            .map_err(|error| error.to_string())?;
        if let Some(builder) = &mut next.builder {
            builder.enabled = false;
        }
        next.validate_structure()?;
        *self = next;
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn request(&self) -> Result<(DesignPlan, Option<Molecule>), String> {
        self.validate()?;
        self.request_context()
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn request_context(&self) -> Result<(DesignPlan, Option<Molecule>), String> {
        self.validate_manual_target()?;
        self.lab_settings.validate_for_plan(&self.plan)?;
        if self.plan.steps.is_empty() {
            return Err("Add experimental steps first.".into());
        }
        let target = if self.builder_enabled() {
            Some(self.target()?)
        } else {
            None
        };
        let mut plan = self.plan.clone();
        plan.name = self.name.clone();
        plan.target_revision = target.as_ref().map(Molecule::revision).unwrap_or_default();
        Ok((plan, target))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn assess(
        &self,
        plan: &DesignPlan,
        target: Option<&Molecule>,
        report: &VerificationReport,
    ) -> Assessment {
        let product = report.final_product().cloned();
        let reconstructed =
            !plan.steps.is_empty() && report.reconstructed_count() == plan.steps.len();
        use crate::verification::{
            checks::{CheckScope, CheckVerdict},
            evidence::StepState,
        };
        let reconstruction_failure = || {
            let failed = |finding: &&crate::verification::checks::CheckFinding| {
                matches!(
                    finding.verdict,
                    CheckVerdict::Fail | CheckVerdict::Indeterminate
                ) && !finding.message.trim().is_empty()
            };
            report
                .findings
                .iter()
                .filter(failed)
                .find(|finding| match finding.scope {
                    CheckScope::Step { step_index } | CheckScope::Target { step_index } => report
                        .steps
                        .get(step_index)
                        .is_some_and(|step| step.state != StepState::Reconstructed),
                    _ => false,
                })
                .or_else(|| {
                    report.findings.iter().filter(failed).find(|finding| {
                        matches!(finding.scope, CheckScope::Plan | CheckScope::Input { .. })
                    })
                })
                .map(|finding| finding.message.as_str())
                .unwrap_or("One or more steps could not be reconstructed.")
        };
        let (status, detail) = if !reconstructed || product.is_none() {
            (AssessmentStatus::CannotCheck, reconstruction_failure())
        } else if !self.builder_enabled() {
            (AssessmentStatus::ProductCalculated, "No builder attached.")
        } else if target.is_none() {
            (
                AssessmentStatus::CannotCheck,
                "The builder target is unavailable.",
            )
        } else if !plan_target_matches(plan, product.as_ref().unwrap(), target.unwrap()) {
            (
                AssessmentStatus::BuilderMismatch,
                "The final sequence or topology differs from the intended product.",
            )
        } else if report.status == Status::ConsistentUnderAssumptions {
            (
                AssessmentStatus::MatchesBuilder,
                "The reconstructed product matches the intended sequence and topology.",
            )
        } else {
            (
                AssessmentStatus::SequenceMatches,
                "Some preparation or product checks remain unresolved.",
            )
        };
        let mut detail_end = detail.len().min(4096);
        while !detail.is_char_boundary(detail_end) {
            detail_end -= 1;
        }
        let detail = &detail[..detail_end];
        Assessment {
            status,
            detail: detail.into(),
            protocol_target: if product.is_some() {
                if self.builder_enabled() {
                    target.cloned()
                } else {
                    product.clone()
                }
            } else {
                None
            },
            product,
        }
    }
    pub fn validate_structure(&self) -> Result<(), String> {
        self.lab_settings.validate()?;
        self.validate_topo_preparations()?;
        if let Some(context) = &self.source_context {
            crate::material::workflow_sources::validate_context(context)
                .map_err(|error| error.to_string())?;
        }
        if self.name.trim().is_empty()
            || self.name.len() > 256
            || self.components.len() > 32
            || self.plan.inputs.len() > 32
            || self.plan.steps.len() > 256
            || self.plan.standard.is_some()
        {
            return Err("Workflow exceeds the supported workflow limits.".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        let mut total = 0usize;
        for input in &self.plan.inputs {
            input.molecule.validate().map_err(|e| e.to_string())?;
            total = total
                .checked_add(input.molecule.sequence.len())
                .ok_or("Templates too large")?;
            if input.id.len() > 256
                || !ids.insert(&input.id)
                || input.revision != input.molecule.revision()
                || input.molecule.sequence.alphabet() != Alphabet::Dna
                || total > MAX_BASES
            {
                return Err("Invalid captured template.".into());
            }
        }
        ids.clear();
        for c in &self.components {
            if c.label.len() > 512
                || c.document.len() > 512
                || c.event.len() > 512
                || !ids.insert(&c.id)
                || c.parent_input
                    .as_ref()
                    .is_some_and(|id| id.is_empty() || id.len() > 256)
                || c.start >= c.end
            {
                return Err("Invalid captured component.".into());
            }
            self.piece(&c.id, c.reverse)?;
            if c.parent_input.is_some() {
                let root = self.source_input(&c.id)?;
                if let Some(claimed) = &c.material_origin {
                    let actual = self
                        .source_material_origin(root)
                        .ok_or("A source-derived piece cannot introduce a material origin.")?;
                    if crate::encoding::bounded_json::hash(claimed).map_err(|e| e.to_string())?
                        != crate::encoding::bounded_json::hash(actual).map_err(|e| e.to_string())?
                    {
                        return Err("A source-derived piece changed its material origin.".into());
                    }
                }

                if let Some(claimed) = &c.digest_capture {
                    let actual = self
                        .components
                        .iter()
                        .find(|component| component.id == root)
                        .and_then(|component| component.digest_capture.as_ref())
                        .ok_or("A source-derived piece cannot introduce a digest origin.")?;
                    if crate::encoding::bounded_json::hash(claimed).map_err(|e| e.to_string())?
                        != crate::encoding::bounded_json::hash(actual).map_err(|e| e.to_string())?
                    {
                        return Err("A source-derived piece changed its digest origin.".into());
                    }
                }
                let parent = self
                    .components
                    .iter()
                    .find(|parent| Some(&parent.id) == c.parent_input.as_ref());
                if parent
                    .is_some_and(|parent| parent.document != c.document || parent.event != c.event)
                    || parent.is_none() && (!c.document.is_empty() || !c.event.is_empty())
                {
                    return Err(
                        "A source-derived component cannot claim another document or event.".into(),
                    );
                }
            }

            if let Some(origin) = &c.material_origin {
                origin
                    .validate_documentary()
                    .map_err(|error| error.to_string())?;
                let source = self
                    .plan
                    .inputs
                    .iter()
                    .find(|input| input.id == c.id)
                    .ok_or("Captured source is unavailable.")?;
                if origin.event().revision != source.revision {
                    return Err("Saved material origin differs from the frozen source.".into());
                }
            }
            if let Some(capture) = &c.digest_capture {
                let source = self
                    .plan
                    .inputs
                    .iter()
                    .find(|input| input.id == c.id)
                    .ok_or("Captured source is unavailable.")?;
                capture.validate_source(&source.molecule)?;
            }
        }
        if let Some(builder) = &self.builder {
            if let Some(method) = &builder.method {
                method.validate()?;
            }
            if builder.arrangement.len() > 64 {
                return Err("Too many placements.".into());
            }
            for p in &builder.arrangement {
                match p {
                    Placement::Component { component, .. } => {
                        self.component(component)?;
                    }
                    Placement::Spacer { bases } => {
                        if bases.is_empty()
                            || bases.len() > 1000
                            || Sequence::dna(bases).map_err(|e| e.to_string())?.as_str() != bases
                        {
                            return Err("Invalid spacer sequence.".into());
                        }
                    }
                }
            }
        }
        for operation in &self.plan.steps {
            // Enabled builders may still contain their previous derivation
            // while authoring changes are being refreshed. Native validation
            // compares regenerated operations; a manual workflow has no such
            // generation phase, so its retained component links must be current.
            if !self.builder_enabled() {
                if let Operation::Pcr {
                    template,
                    binding: Some(binding),
                    ..
                } = operation
                {
                    self.validate_pcr_binding(template, binding)?;
                }
            }
            operation
                .validate_backbone()
                .map_err(|error| error.to_string())?;
        }
        crate::planning::editing::validate_steps(
            &self
                .plan
                .inputs
                .iter()
                .map(|input| input.id.clone())
                .collect::<Vec<_>>(),
            &self.plan.steps,
        )
        .map_err(|error| error.to_string())?;
        Ok(())
    }
    /// Bind an explicit PCR occurrence to its immutable captured component.
    pub(crate) fn validate_pcr_binding(
        &self,
        source: &Source,
        binding: &crate::planning::plan::PcrBinding,
    ) -> Result<(), String> {
        binding.validate().map_err(|error| error.to_string())?;
        if let Source::Input(input) = source {
            let template = self
                .plan
                .inputs
                .iter()
                .find(|template| &template.id == input)
                .ok_or("PCR template is unavailable.")?;
            binding
                .validate_source(&template.molecule)
                .map_err(|error| error.to_string())?;
        }
        let Some(component_id) = &binding.component else {
            return Ok(());
        };
        let component = self.component(component_id)?;
        if (binding.start, binding.end) != (component.start, component.end) {
            return Err("PCR interval differs from its captured component.".into());
        }
        if let Source::Input(input) = source {
            if self.source_input(input)? != self.source_input(component_id)? {
                return Err("PCR component names another source template.".into());
            }
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn validate_draft(&self) -> Result<(), String> {
        // An authored builder may await native compilation. No implementation
        // exists in this state; a nonempty route must still implement the builder.
        let sources = native_sources::NativeSources::frozen(self);
        sources.admit_captures()?;
        if self.builder_enabled() && self.plan.steps.is_empty() {
            self.validate_structure()
        } else {
            self.validate_with_sources(&sources)
        }
    }
    /// Native entrypoints admit captured digest evidence independently of shape
    /// validation. No caller-supplied receipt can grant this phase's admission.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn validate_captures_native(&self) -> Result<(), String> {
        native_sources::NativeSources::frozen(self).admit_captures()
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate(&self) -> Result<(), String> {
        let sources = native_sources::NativeSources::frozen(self);
        self.validate_with_sources(&sources)
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn validate_with_sources(
        &self,
        sources: &native_sources::NativeSources<'_>,
    ) -> Result<(), String> {
        sources.admit_captures()?;
        if let Some(builder) = self.builder.as_ref().filter(|b| b.enabled) {
            match &builder.method {
                None if !self.plan.steps.is_empty() => {
                    return Err("Choose a builder method before adding workflow steps.".into());
                }
                Some(_) => match self.generate_with_sources(sources) {
                    Ok(expected) => {
                        if postcard::to_allocvec(&expected).map_err(|e| e.to_string())?
                            != postcard::to_allocvec(&self.plan.steps).map_err(|e| e.to_string())?
                        {
                            return Err("Workflow steps do not match the workflow builder.".into());
                        }
                    }
                    Err(_) if !self.plan.steps.is_empty() => {
                        return Err("Incomplete builder has workflow steps.".into());
                    }
                    Err(_) => (),
                },
                None => (),
            }
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn encode(&self) -> Result<Vec<u8>, String> {
        self.validate_draft()?;
        self.encoded()
    }
    /// Save a refreshed builder using the same immutable capture admission as
    /// compilation; installing derived steps does not change captured sources.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn refresh_and_encode(&mut self) -> Result<Vec<u8>, String> {
        let compiled = {
            let sources = native_sources::NativeSources::frozen(self);
            sources.admit_captures()?;
            self.compile_builder(&sources)
        };
        // Incomplete builders are valid saved drafts and retain no stale steps.
        let _ = self.adopt_builder(compiled);
        self.validate_structure()?;
        self.encoded()
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn encoded(&self) -> Result<Vec<u8>, String> {
        let body = postcard::to_allocvec(self).map_err(|e| e.to_string())?;
        if body.len() > MAX_FILE_BYTES - MAGIC.len() {
            return Err("Workflow file exceeds 8 MiB.".into());
        }
        let mut bytes = MAGIC.to_vec();
        bytes.extend(body);
        Ok(bytes)
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn decode(bytes: &[u8]) -> Result<Self, String> {
        if bytes.len() > MAX_FILE_BYTES || !bytes.starts_with(MAGIC) {
            return Err("Unsupported cloning workflow file.".into());
        }
        let (value, remaining): (Self, &[u8]) =
            postcard::take_from_bytes(&bytes[MAGIC.len()..]).map_err(|e| e.to_string())?;
        if !remaining.is_empty() {
            return Err("Unexpected trailing workflow data.".into());
        }
        value.validate_draft()?;
        Ok(value)
    }
    pub fn fingerprint(&self) -> Result<String, String> {
        self.validate_structure()?;
        crate::encoding::bounded_hash::postcard(self, MAGIC, MAX_FILE_BYTES - MAGIC.len())
            .map_err(|error| error.to_string())
    }
}
pub fn reverse_complement(s: &str) -> Result<String, String> {
    if s.is_empty() {
        return Ok(String::new());
    }
    Sequence::dna(s)
        .and_then(|s| s.reverse_complement())
        .map(|s| s.as_str().to_owned())
        .map_err(|e| e.to_string())
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum BuilderChoices {
    Preparations(
        #[serde(
            deserialize_with = "collagene_model::decode::bounded_vec::<_, ligation::ComponentChoices, 32>"
        )]
        Vec<ligation::ComponentChoices>,
    ),
    Recombination {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        choices: Option<recombination::Choices>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        error: Option<String>,
    },
    Topo {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        choices: Option<topo::Choices>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        error: Option<String>,
    },
    Annealing {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        choices: Option<annealing::PairingChoices>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        error: Option<String>,
    },
}
impl BuilderChoices {
    pub fn validate_receipt(&self, workflow: &Workflow) -> Result<(), String> {
        let method = workflow
            .builder
            .as_ref()
            .filter(|builder| builder.enabled)
            .and_then(|builder| builder.method.as_ref())
            .ok_or("Unexpected preparation choices.")?;
        let error_ok = |error: &Option<String>| {
            error
                .as_ref()
                .is_some_and(|message| !message.is_empty() && message.len() <= 4096)
        };
        match (self, method) {
            (Self::Preparations(rows), method) if method.preparations().is_some() => {
                if rows.len() > 32 {
                    return Err("Too many fragment previews.".into());
                }
                let mut ids = std::collections::BTreeSet::new();
                for row in rows {
                    if !ids.insert(&row.component) {
                        return Err("Repeated fragment preview.".into());
                    }
                    row.validate_receipt(workflow)?;
                }
            }
            (Self::Recombination { choices, error }, BuilderMethod::Recombination(settings)) => {
                match (choices, error) {
                    (Some(choices), None) => choices.validate_receipt(workflow, settings)?,
                    (None, _) if error_ok(error) => (),
                    _ => return Err("Invalid Gateway choices.".into()),
                }
            }
            (Self::Annealing { choices, error }, BuilderMethod::Annealing(settings)) => {
                match (choices, error) {
                    (Some(choices), None) => choices.validate_receipt(workflow, settings)?,
                    (None, _) if error_ok(error) => (),
                    _ => return Err("Invalid annealing choices.".into()),
                }
            }
            (Self::Topo { choices, error }, BuilderMethod::Topo(settings)) => {
                match (choices, error) {
                    (Some(choices), None) => choices.validate_receipt(workflow, settings)?,
                    (None, _) if error_ok(error) => (),
                    _ => return Err("Invalid TOPO choices.".into()),
                }
            }
            _ => return Err("Preparation choices belong to another method.".into()),
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn calculate_with_sources(
        workflow: &Workflow,
        sources: &native_sources::NativeSources<'_>,
    ) -> Option<Self> {
        let method = workflow
            .builder
            .as_ref()
            .filter(|builder| builder.enabled)?
            .method
            .as_ref()?;
        if let Some(preparations) = method.preparations() {
            let settings = ligation::Settings {
                preparations: preparations.to_vec(),
                ..Default::default()
            };
            return Some(Self::Preparations(
                settings.choices_with_sources(workflow, sources),
            ));
        }
        match method {
            BuilderMethod::Topo(settings) => {
                Some(match settings.choices_with_sources(workflow, sources) {
                    Ok(choices) => Self::Topo {
                        choices: Some(choices),
                        error: None,
                    },
                    Err(error) => Self::Topo {
                        choices: None,
                        error: Some(error),
                    },
                })
            }
            BuilderMethod::Recombination(settings) => {
                Some(match settings.choices_with_sources(workflow, sources) {
                    Ok(choices) => Self::Recombination {
                        choices: Some(choices),
                        error: None,
                    },
                    Err(error) => Self::Recombination {
                        choices: None,
                        error: Some(error),
                    },
                })
            }
            BuilderMethod::Annealing(settings) => {
                Some(match settings.choices_with_sources(workflow, sources) {
                    Ok(choices) => Self::Annealing {
                        choices: Some(choices),
                        error: None,
                    },
                    Err(error) => Self::Annealing {
                        choices: None,
                        error: Some(error),
                    },
                })
            }
            _ => None,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResolvedWorkflow {
    pub request_fingerprint: String,
    pub workflow: Workflow,
    pub assessment: Assessment,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub choices: Option<BuilderChoices>,
}
impl ResolvedWorkflow {
    pub fn validate_receipt(&self) -> Result<(), String> {
        self.workflow.validate_structure()?;
        if let Some(choices) = &self.choices {
            choices.validate_receipt(&self.workflow)?;
        }
        let needs_choices = self
            .workflow
            .builder
            .as_ref()
            .filter(|builder| builder.enabled)
            .and_then(|builder| builder.method.as_ref())
            .is_some_and(|method| {
                method.preparations().is_some()
                    || matches!(
                        method,
                        BuilderMethod::Recombination(_)
                            | BuilderMethod::Annealing(_)
                            | BuilderMethod::Topo(_)
                    )
            });
        if needs_choices != self.choices.is_some() {
            return Err("Workflow preparation choices are missing or unexpected.".into());
        }
        if self.request_fingerprint.len() != 64
            || !self
                .request_fingerprint
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
            || self.assessment.detail.len() > 4096
        {
            return Err("Invalid workflow result binding.".into());
        }
        match self.assessment.status {
            crate::planning::workflow::AssessmentStatus::CannotCheck
                if self.assessment.product.is_none() =>
            {
                ()
            }
            crate::planning::workflow::AssessmentStatus::ProductCalculated
                if !self.workflow.builder_enabled() && self.assessment.product.is_some() =>
            {
                ()
            }
            crate::planning::workflow::AssessmentStatus::MatchesBuilder
            | crate::planning::workflow::AssessmentStatus::SequenceMatches
            | crate::planning::workflow::AssessmentStatus::BuilderMismatch
                if self.workflow.builder_enabled() && self.assessment.product.is_some() =>
            {
                ()
            }
            // Some unresolved native checks retain a reconstructed partial product.
            crate::planning::workflow::AssessmentStatus::CannotCheck => (),
            _ => return Err("Invalid workflow result status.".into()),
        }
        if self.assessment.product.is_some() != self.assessment.protocol_target.is_some() {
            return Err("Workflow protocol target is missing or stale.".into());
        }
        for molecule in [&self.assessment.product, &self.assessment.protocol_target]
            .into_iter()
            .flatten()
        {
            molecule.validate().map_err(|e| e.to_string())?;
            if molecule.sequence.len() > MAX_BASES {
                return Err("Workflow product is too large.".into());
            }
        }
        if !self.workflow.builder_enabled()
            && self.assessment.product.as_ref().map(Molecule::revision)
                != self
                    .assessment
                    .protocol_target
                    .as_ref()
                    .map(Molecule::revision)
        {
            return Err(
                "Workflow-only protocol target differs from the calculated product.".into(),
            );
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_native(&self) -> Result<(), String> {
        self.validate_receipt()?;
        self.workflow.validate()?;
        if self.workflow.builder_enabled() {
            if let Some(target) = &self.assessment.protocol_target {
                if target.revision() != self.workflow.target()?.revision() {
                    return Err("Protocol target differs from the builder declaration.".into());
                }
            }
        }
        Ok(())
    }
    pub fn validate_for(&self, original: &Workflow) -> Result<(), String> {
        self.validate_receipt()?;
        if self.request_fingerprint != original.fingerprint()? {
            return Err("Workflow result belongs to another request.".into());
        }
        let mut expected = original.clone();
        let mut result = self.workflow.clone();
        if original.builder_enabled() {
            expected.plan.steps.clear();
            result.plan.steps.clear();
        }
        if expected.fingerprint()? != result.fingerprint()? {
            return Err("Workflow declaration changed during calculation.".into());
        }
        Ok(())
    }
}
/// The same native reconstruction/verification is used by every execution host.
#[cfg(not(target_arch = "wasm32"))]
pub fn resolve(workflow: Workflow) -> Result<ResolvedWorkflow, collagene_model::Error> {
    resolve_for_protocol(workflow).map(|(resolved, _)| resolved)
}
/// Fresh native evaluation retained only for consumers in this process.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn resolve_for_protocol(
    mut workflow: Workflow,
) -> Result<
    (
        ResolvedWorkflow,
        Option<crate::verification::engine::Evaluation>,
    ),
    collagene_model::Error,
> {
    use collagene_model::Error;
    workflow.validate_structure().map_err(Error::Format)?;
    let request_fingerprint = workflow.fingerprint().map_err(Error::Format)?;
    // Compilation and its source choices inspect the same immutable originals
    // and retained-origin recipes. Share only this phase's native source cache;
    // the emitted plan is still independently executed below.
    let (compiled, choices) = {
        let sources = native_sources::NativeSources::frozen(&workflow);
        sources.admit_captures().map_err(Error::Format)?;
        (
            workflow.compile_builder(&sources),
            BuilderChoices::calculate_with_sources(&workflow, &sources),
        )
    };
    let draft_error = workflow.adopt_builder(compiled).err();
    let mut evaluation = None;
    let assessment = if let Some(error) = draft_error {
        Assessment {
            status: crate::planning::workflow::AssessmentStatus::CannotCheck,
            detail: error,
            product: None,
            protocol_target: None,
        }
    } else {
        workflow.validate_structure().map_err(Error::Format)?;
        match workflow.request_context() {
            Ok((plan, target)) => {
                let checked = match target.as_ref() {
                    Some(target) => crate::verification::engine::verify_with_tracked(&plan, target),
                    None => crate::verification::engine::reconstruct_with_tracked(&plan),
                };
                checked.report.validate_for_plan(&plan)?;
                let assessment = workflow.assess(&plan, target.as_ref(), &checked.report);
                evaluation = Some(checked);
                assessment
            }
            Err(error) => Assessment {
                status: crate::planning::workflow::AssessmentStatus::CannotCheck,
                detail: error,
                product: None,
                protocol_target: None,
            },
        }
    };
    let result = ResolvedWorkflow {
        request_fingerprint,
        workflow,
        assessment,
        choices,
    };
    // Steps were compiled from this declaration above and independently run.
    // Transport/persistence admission can recompile an externally supplied plan.
    result.validate_receipt().map_err(Error::Format)?;
    Ok((result, evaluation))
}

#[cfg(test)]
mod tests;
