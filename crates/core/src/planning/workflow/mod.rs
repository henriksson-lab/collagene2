#[cfg(not(target_arch = "wasm32"))]
use crate::verification::{
    engine::plan_target_matches,
    evidence::{Status, VerificationReport},
};
use crate::{
    chemistry::Strand,
    planning::plan::{DesignPlan, Operation, OrientedSource, PlanInput, Source},
    sequence::analysis::Primer,
};
use collagene_model::{Alphabet, Molecule, Sequence, Topology};
use serde::{Deserialize, Serialize};

pub const MAX_FILE_BYTES: usize = 8 * 1024 * 1024;
const MAX_BASES: usize = 500_000;
const MAGIC: &[u8] = b"CG2WORKFLOW\x03";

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
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum Placement {
    Component { component: String, reverse: bool },
    Spacer { bases: String },
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub enum BuilderMethod {
    PcrHifi,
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
            || end > source.sequence.len()
        {
            return Err("Choose a nonempty DNA range or a DNA document.".into());
        }
        if self.components.len() >= 32 || self.plan.inputs.len() >= 32 {
            return Err("This prototype supports up to 32 captured components.".into());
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
            return Err("Captured templates exceed the prototype's 500,000-base limit.".into());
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
        let bases = source
            .molecule
            .sequence
            .as_str()
            .get(c.start..c.end)
            .ok_or("Captured range is invalid.")?;
        if reverse {
            reverse_complement(bases)
        } else {
            Ok(bases.into())
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn target(&self) -> Result<Molecule, String> {
        let builder = self.builder.as_ref().ok_or("No builder attached.")?;
        if builder.arrangement.is_empty() {
            return Err("Arrange components to define the intended product.".into());
        }
        let mut bases = String::new();
        for p in &builder.arrangement {
            match p {
                Placement::Component { component, reverse } => {
                    bases.push_str(&self.piece(component, *reverse)?)
                }
                Placement::Spacer { bases: spacer } => bases.push_str(spacer),
            }
            if bases.len() > MAX_BASES {
                return Err("Intended product exceeds the prototype limit.".into());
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
            return Err(
                "PCR preparation needs at least 24 selected bases in this prototype.".into(),
            );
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
            return Err(
                "This spacer needs a primer tail longer than the prototype's 100-base limit."
                    .into(),
            );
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
                    )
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
        let builder = self.builder.as_ref().ok_or("Add builder first.")?;
        // A spacer has no invented template: synthesize its bases in the
        // neighboring PCR primer tails, preserving their actual orientation.
        let mut components = Vec::new();
        let mut prefixes = Vec::new();
        let mut pending = String::new();
        for placement in &builder.arrangement {
            match placement {
                Placement::Spacer { bases } => pending.push_str(bases),
                Placement::Component { component, reverse } => {
                    components.push((component, *reverse, self.piece(component, *reverse)?));
                    prefixes.push(std::mem::take(&mut pending));
                }
            }
        }
        if components.is_empty() || components.len() > 32 {
            return Err("Arrange 1–32 captured components before generating steps.".into());
        }
        if components.iter().any(|(_, _, bases)| bases.len() <= 40) {
            return Err(
                "Automatic overlap preparation needs components longer than 40 bases.".into(),
            );
        }
        if builder.circular {
            prefixes[0] = format!("{}{}", pending, prefixes[0]);
            pending.clear();
        }
        let mut steps = Vec::new();
        for (i, (component, reverse, _)) in components.iter().enumerate() {
            let mut prefix = String::new();
            if i > 0 || builder.circular {
                let prev = &components[if i > 0 { i - 1 } else { components.len() - 1 }].2;
                prefix.push_str(&prev[prev.len() - 20..]);
            }
            prefix.push_str(&prefixes[i]);
            let suffix = if i + 1 == components.len() {
                pending.as_str()
            } else {
                ""
            };
            steps.push(self.default_pcr(component, *reverse, &prefix, suffix)?);
        }
        steps.push(Operation::ProfiledOverlap {
            fragments: components
                .iter()
                .enumerate()
                .map(|(i, (_, reverse, _))| OrientedSource {
                    source: Source::Step(i),
                    reverse: *reverse,
                })
                .collect(),
            options: Default::default(),
            overlaps: vec![20; components.len() - 1 + usize::from(builder.circular)],
            circular: builder.circular,
        });
        Ok(steps)
    }
    pub fn remove_component(&mut self, id: &str) -> Result<(), String> {
        if self.plan.steps.iter().any(|op| {
            op.sources()
                .iter()
                .any(|s| matches!(s,Source::Input(input) if input == id))
        }) {
            return Err(
                "This component is used by a step. Change or remove that step first.".into(),
            );
        }
        self.components.retain(|c| c.id != id);
        self.plan.inputs.retain(|p| p.id != id);
        if let Some(builder) = &mut self.builder {
            builder
                .arrangement
                .retain(|p| !matches!(p,Placement::Component {component,..} if component == id));
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn request(&self) -> Result<(DesignPlan, Molecule), String> {
        self.validate()?;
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
                "Cannot yet check",
                "The product comparison alone does not resolve all step checks.",
            )
        };
        Assessment {
            label: label.into(),
            detail: detail.into(),
            product,
        }
    }
    pub fn validate_structure(&self) -> Result<(), String> {
        if self.name.trim().is_empty()
            || self.name.len() > 256
            || self.components.len() > 32
            || self.plan.inputs.len() > 32
            || self.plan.steps.len() > 64
            || self.plan.standard.is_some()
        {
            return Err("Workflow exceeds the prototype's supported scope.".into());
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
        for (index, op) in self.plan.steps.iter().enumerate() {
            match op {
                Operation::Pcr {
                    forward,
                    reverse,
                    parental_template_treatment: None,
                    ..
                } => {
                    for p in [forward, reverse] {
                        if p.name.len() > 256 || p.annealing.len() > 100 || p.tail.len() > 100 {
                            return Err("Primer exceeds the prototype limit.".into());
                        }
                        Primer::new(&p.name, p.annealing.as_str(), &p.tail)
                            .map_err(|e| e.to_string())?;
                    }
                }
                Operation::ProfiledOverlap {
                    fragments,
                    overlaps,
                    options,
                    ..
                } if *options == Default::default()
                    && !fragments.is_empty()
                    && fragments.len() <= 32
                    && overlaps.len() <= 32
                    && overlaps.iter().all(|n| *n <= 100) => {}
                _ => {
                    return Err(
                        "This prototype supports PCR and ordered overlap assembly steps.".into(),
                    );
                }
            }
            for source in op.sources() {
                match source {
                    Source::Input(id) if self.plan.inputs.iter().any(|i| i.id == *id) => {}
                    Source::Step(i) if *i < index => {}
                    _ => return Err("A step refers to a missing input or a later step.".into()),
                }
            }
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate(&self) -> Result<(), String> {
        self.validate_structure()?;
        if let Some(builder) = self.builder.as_ref().filter(|b| b.enabled) {
            match builder.method {
                None if !self.plan.steps.is_empty() => {
                    return Err("Choose a builder method before adding workflow steps.".into());
                }
                Some(BuilderMethod::PcrHifi) => match self.generate() {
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
pub struct ResolvedWorkflow {
    pub request_fingerprint: String,
    pub workflow: Workflow,
    pub assessment: Assessment,
}
impl ResolvedWorkflow {
    pub fn validate_receipt(&self) -> Result<(), String> {
        self.workflow.validate_structure()?;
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
            "Matches builder" | "Does not match builder"
                if self.workflow.builder_enabled() && self.assessment.product.is_some() =>
            {
                ()
            }
            // Some unresolved native checks retain a reconstructed partial product.
            "Cannot yet check" => (),
            _ => return Err("Invalid workflow result status.".into()),
        }
        if let Some(product) = &self.assessment.product {
            product.validate().map_err(|e| e.to_string())?;
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_native(&self) -> Result<(), String> {
        self.validate_receipt()?;
        self.workflow.validate()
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
        }
    } else {
        workflow.validate().map_err(Error::Format)?;
        match workflow.request() {
            Ok((plan, target)) => {
                let report = crate::verification::engine::verify(&plan, &target);
                report.validate_for_plan(&plan)?;
                workflow.assess(&plan, &target, &report)
            }
            Err(error) => Assessment {
                label: "Cannot yet check".into(),
                detail: error,
                product: None,
            },
        }
    };
    let result = ResolvedWorkflow {
        request_fingerprint,
        workflow,
        assessment,
    };
    result.validate_native().map_err(Error::Format)?;
    Ok(result)
}

#[cfg(test)]
mod tests;
