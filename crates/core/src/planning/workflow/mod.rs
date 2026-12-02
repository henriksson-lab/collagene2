pub mod annealing;
pub mod golden_gate;
pub mod ligation;
pub mod mutagenesis;
mod overlap;
pub mod recombination;

use crate::cloning::overlap::profiles::OverlapMethod;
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
const MAGIC: &[u8] = b"CG2WORKFLOW\x04";

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Component {
    pub id: String,
    pub label: String,
    pub document: String,
    pub event: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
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
#[serde(deny_unknown_fields)]
pub enum Placement {
    Component { component: String, reverse: bool },
    Spacer { bases: String },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum BuilderMethod {
    PcrOverlap {
        method: OverlapMethod,
        overlap: usize,
    },
    GoldenGate(golden_gate::Settings),
    Mutagenesis(mutagenesis::Settings),
    RestrictionLigation(ligation::Settings),
    BluntLigation(ligation::Settings),
    TaCloning(ligation::Settings),
    Recombination(recombination::Settings),
    Annealing(annealing::Settings),
}
impl BuilderMethod {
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
    /// A chosen method supplies explicit initial recipes for newly placed parts.
    /// The recipes remain ordinary editable declaration data after insertion.
    pub fn prepare_components(&mut self, components: &[String]) {
        use crate::cloning::ligation::tailing::TailingBase;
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
                ligation::Preparation::Digest {
                    enzymes: vec!["ecori".into()],
                    fragment_index: 0,
                    conditions: None,
                    pcr: None,
                    product_flanks: None,
                    repair: None,
                    tail: None,
                    end_treatment: None,
                }
            } else {
                ligation::Preparation::Pcr {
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
                }
            };
            settings.preparations.push(ligation::ComponentPreparation {
                component: component.clone(),
                preparation,
            });
        }
    }
    pub fn uses_supporting_component(&self, id: &str) -> bool {
        match self {
            Self::Annealing(settings)=>settings.bottom==id,
            Self::Recombination(settings)=>settings.sources.iter().any(|source|source==id),
            _=>self.ligation_settings().is_some_and(|settings|settings.preparations.iter().any(|entry|matches!(&entry.preparation,ligation::Preparation::Anneal {bottom,..} if bottom==id))),
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        match self {
            Self::PcrOverlap { overlap, .. } => overlap::validate(*overlap),
            Self::GoldenGate(settings) => settings.validate(),
            Self::Mutagenesis(settings) => settings.validate(),
            Self::RestrictionLigation(settings)
            | Self::BluntLigation(settings)
            | Self::TaCloning(settings) => settings.validate(),
            Self::Recombination(settings) => settings.validate(),
            Self::Annealing(settings) => settings.validate(),
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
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
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Component, 32>")]
    pub components: Vec<Component>,
    pub builder: Option<Builder>,
    pub plan: DesignPlan,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Assessment {
    pub label: String,
    pub detail: String,
    pub product: Option<Molecule>,
    pub protocol_target: Option<Molecule>,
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
        let Some(builder) = &self.builder else {
            return Ok(());
        };
        if !builder.enabled {
            return Ok(());
        }
        if builder.method.is_none() {
            self.plan.steps.clear();
            return Ok(());
        }
        match self.generate() {
            Ok(steps) => {
                self.plan.steps = steps;
                Ok(())
            }
            Err(error) => {
                self.plan.steps.clear();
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
            label,
            document,
            event,
            start,
            end,
            reverse,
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

    pub fn intended_flanks(&self, component: &str) -> Option<&ligation::PrimerTails> {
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
            ligation::Preparation::Digest { product_flanks, .. } => product_flanks.as_ref(),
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
            ligation::Preparation::Digest { tail, .. }
            | ligation::Preparation::Pcr { tail, .. } => *tail,
            ligation::Preparation::Anneal { .. } => None,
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
        Ok(Operation::Pcr {
            template: Source::Input(id.into()),
            forward: Primer::new("Forward", &bases[..n], &forward_tail)
                .map_err(|e| e.to_string())?,
            reverse: Primer::new(
                "Reverse",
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
        let components = builder
            .arrangement
            .iter()
            .filter_map(|placement| match placement {
                Placement::Component { component, .. } => Some(component.clone()),
                _ => None,
            })
            .collect::<Vec<_>>();
        if let Some(method) = &mut builder.method {
            method.prepare_components(&components);
        }
        Ok(())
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
        self.target()?;
        let builder = self.builder.as_ref().ok_or("No builder attached.")?;
        match builder.method.as_ref().ok_or("Choose a cloning method.")? {
            BuilderMethod::PcrOverlap { method, overlap } => {
                overlap::compile(self, *method, *overlap)
            }
            BuilderMethod::GoldenGate(settings) => settings.compile(self),
            BuilderMethod::Mutagenesis(settings) => settings.compile(self),
            BuilderMethod::RestrictionLigation(settings)
            | BuilderMethod::BluntLigation(settings)
            | BuilderMethod::TaCloning(settings) => settings.compile(self),
            BuilderMethod::Recombination(settings) => settings.compile(self),
            BuilderMethod::Annealing(settings) => settings.compile(self),
        }
    }

    pub fn remove_component(&mut self, id: &str) -> Result<(), String> {
        if !self.builder_enabled()
            && self.plan.steps.iter().any(|op| {
                op.sources()
                    .iter()
                    .any(|s| matches!(s,Source::Input(input) if input == id))
            })
        {
            return Err(
                "This component is used by a step. Change or remove that step first.".into(),
            );
        }
        if self.builder_enabled() {
            self.plan.steps.clear();
        }
        self.components.retain(|c| c.id != id);
        self.plan.inputs.retain(|p| p.id != id);
        if let Some(builder) = &mut self.builder {
            builder
                .arrangement
                .retain(|p| !matches!(p,Placement::Component {component,..} if component == id));
            if let Some(settings) = builder
                .method
                .as_mut()
                .and_then(BuilderMethod::ligation_settings_mut)
            {
                settings.preparations.retain(|entry| entry.component != id);
            }
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn request(&self) -> Result<(DesignPlan, Molecule), String> {
        self.validate()?;
        self.request_context()
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn request_context(&self) -> Result<(DesignPlan, Molecule), String> {
        if self.plan.steps.is_empty() {
            return Err("Add experimental steps first.".into());
        }
        let target = if self.builder_enabled() {
            self.target()?
        } else {
            // A valid comparison placeholder lets the same executor reconstruct a
            // workflow without builder. Its comparison status is never presented.
            Molecule::dna("Calculation", "A", Topology::Linear).map_err(|e| e.to_string())?
        };
        let mut plan = self.plan.clone();
        plan.name = self.name.clone();
        plan.target_revision = target.revision();
        Ok((plan, target))
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn assess(
        &self,
        plan: &DesignPlan,
        target: &Molecule,
        report: &VerificationReport,
    ) -> Assessment {
        let product = report.final_product().cloned();
        let reconstructed =
            !plan.steps.is_empty() && report.reconstructed_count() == plan.steps.len();
        let (label, detail) = if !reconstructed || product.is_none() {
            (
                "Cannot yet check",
                "One or more steps could not be reconstructed.",
            )
        } else if !self.builder_enabled() {
            ("Product calculated", "No builder attached.")
        } else if !plan_target_matches(plan, product.as_ref().unwrap(), target) {
            (
                "Does not match builder",
                "The final sequence or topology differs from the intended product.",
            )
        } else if report.status == Status::ConsistentUnderAssumptions {
            (
                "Matches builder",
                "The reconstructed product matches the intended sequence and topology.",
            )
        } else {
            (
                "Sequence matches",
                "Some preparation or product checks remain unresolved.",
            )
        };
        Assessment {
            label: label.into(),
            detail: detail.into(),
            protocol_target: if product.is_some() {
                if self.builder_enabled() {
                    Some(target.clone())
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
                || c.start >= c.end
            {
                return Err("Invalid captured component.".into());
            }
            self.piece(&c.id, c.reverse)?;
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
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate(&self) -> Result<(), String> {
        self.validate_structure()?;
        if let Some(builder) = self.builder.as_ref().filter(|b| b.enabled) {
            match &builder.method {
                None if !self.plan.steps.is_empty() => {
                    return Err("Choose a builder method before adding workflow steps.".into());
                }
                Some(_) => match self.generate() {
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
        self.validate()?;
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
        value.validate()?;
        Ok(value)
    }
    pub fn fingerprint(&self) -> Result<String, String> {
        self.validate_structure()?;
        let body = postcard::to_allocvec(self).map_err(|e| e.to_string())?;
        if body.len() > MAX_FILE_BYTES - MAGIC.len() {
            return Err("Workflow file exceeds 8 MiB.".into());
        }
        let mut hash = blake3::Hasher::new();
        hash.update(MAGIC);
        hash.update(&body);
        Ok(hash.finalize().to_hex().to_string())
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
    Ligation(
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
            (Self::Ligation(rows), method) if method.ligation_settings().is_some() => {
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
            _ => return Err("Preparation choices belong to another method.".into()),
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn calculate(workflow: &Workflow) -> Option<Self> {
        let method = workflow
            .builder
            .as_ref()
            .filter(|builder| builder.enabled)?
            .method
            .as_ref()?;
        if let Some(settings) = method.ligation_settings() {
            return Some(Self::Ligation(settings.choices(workflow)));
        }
        match method {
            BuilderMethod::Recombination(settings) => Some(match settings.choices(workflow) {
                Ok(choices) => Self::Recombination {
                    choices: Some(choices),
                    error: None,
                },
                Err(error) => Self::Recombination {
                    choices: None,
                    error: Some(error),
                },
            }),
            BuilderMethod::Annealing(settings) => Some(match settings.choices(workflow) {
                Ok(choices) => Self::Annealing {
                    choices: Some(choices),
                    error: None,
                },
                Err(error) => Self::Annealing {
                    choices: None,
                    error: Some(error),
                },
            }),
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
                method.ligation_settings().is_some()
                    || matches!(
                        method,
                        BuilderMethod::Recombination(_) | BuilderMethod::Annealing(_)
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
        match self.assessment.label.as_str() {
            "Cannot yet check" if self.assessment.product.is_none() => (),
            "Product calculated"
                if !self.workflow.builder_enabled() && self.assessment.product.is_some() =>
            {
                ()
            }
            "Matches builder" | "Sequence matches" | "Does not match builder"
                if self.workflow.builder_enabled() && self.assessment.product.is_some() =>
            {
                ()
            }
            // Some unresolved native checks retain a reconstructed partial product.
            "Cannot yet check" => (),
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
pub fn resolve(mut workflow: Workflow) -> Result<ResolvedWorkflow, collagene_model::Error> {
    use collagene_model::Error;
    workflow.validate_structure().map_err(Error::Format)?;
    let request_fingerprint = workflow.fingerprint().map_err(Error::Format)?;
    let draft_error = workflow.refresh_builder().err();
    let assessment = if let Some(error) = draft_error {
        Assessment {
            label: "Cannot yet check".into(),
            detail: error,
            product: None,
            protocol_target: None,
        }
    } else {
        workflow.validate_structure().map_err(Error::Format)?;
        match workflow.request_context() {
            Ok((plan, target)) => {
                let report = crate::verification::engine::verify(&plan, &target);
                report.validate_for_plan(&plan)?;
                workflow.assess(&plan, &target, &report)
            }
            Err(error) => Assessment {
                label: "Cannot yet check".into(),
                detail: error,
                product: None,
                protocol_target: None,
            },
        }
    };
    let choices = BuilderChoices::calculate(&workflow);
    let result = ResolvedWorkflow {
        request_fingerprint,
        workflow,
        assessment,
        choices,
    };
    // Steps were compiled from this declaration above and independently run.
    // Transport/persistence admission can recompile an externally supplied plan.
    result.validate_receipt().map_err(Error::Format)?;
    Ok(result)
}

#[cfg(test)]
mod tests;
