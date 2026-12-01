//! A staged full-DNA-pool restriction operation in the existing native executor.
//! Assay observations and declared enzyme-removal actions never establish yield,
//! isolation, experimental completion or authority from a decoded report.
#[cfg(not(target_arch = "wasm32"))]
mod execution;
#[cfg(test)]
mod tests;
mod transitions;

use super::{
    catalog::{self, CatalogSelection},
    conditions::{self, ReactionConditions},
};
use crate::chemistry::{DuplexSummary, tracked_duplex::ModificationSummary};
use collagene_model::Error;
use serde::{Deserialize, Serialize};
use std::io::Write;

pub const ENGINE_VERSION: &str = "staged-restriction-digest-1";
pub const MAX_STAGES: usize = 8;
pub const MAX_FRAGMENTS: usize = 128;
pub const MAX_REPORT_BYTES: usize = 8 << 20;
pub const MAX_REQUEST_BYTES: usize = 1 << 20;
#[cfg(not(target_arch = "wasm32"))]
pub(crate) use execution::simulate;
pub(crate) use transitions::prepare;
macro_rules! dto {
    ($($item:tt)*) => {
        #[derive(Debug, Clone, Serialize, Deserialize)]
        #[cfg_attr(feature="json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)] $($item)*
    };
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub enum Mode {
        AssumedComplete,
        PositionalChecked,
    }
}
impl Mode {
    pub fn label(self) -> &'static str {
        match self {
            Self::AssumedComplete => "Assume complete cleavage",
            Self::PositionalChecked => "Check inherited modifications",
        }
    }
}
dto! {
    #[derive(PartialEq, Eq)]
    pub struct Limits {
        pub max_fragments: usize,
        pub max_materialized_bytes: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_fragments: 64,
            max_materialized_bytes: 32 << 20,
            max_report_bytes: 4 << 20,
        }
    }
}
dto! {
    #[derive(PartialEq, Eq)]
    pub enum Action {
        HeatInactivate {
            enzyme_id: String,
            instruction_index: usize,
            temperature_milli_c: i32,
            minutes: u32,
        },
        CleanupAndRebuffer {
            guidance_index: usize,
            buffer: String,
            assumption: String,
        },
    }
}
dto! {
    #[derive(PartialEq, Eq)]
    pub struct Stage {
        pub selection: CatalogSelection,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(schema_with="crate::encoding::schema::required_nullable::<ReactionConditions>"))]
        pub conditions: Option<ReactionConditions>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Action, 16>")]
        pub after: Vec<Action>,
    }
}
dto! {
    #[derive(PartialEq, Eq)]
    pub struct Request {
        pub mode: Mode,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, Stage, MAX_STAGES>")]
        pub stages: Vec<Stage>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, usize, MAX_STAGES>")]
        pub selected_path: Vec<usize>,
        pub limits: Limits,
    }
}
dto! {
    pub struct ActionEvidence {
        pub action: Action,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(schema_with="crate::encoding::schema::required_nullable::<String>"))]
        pub formulation_id: Option<String>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(schema_with="crate::encoding::schema::required_nullable::<catalog::catalog::setup::HeatInactivation>"))]
        pub heat_instruction: Option<catalog::catalog::setup::HeatInactivation>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(schema_with="crate::encoding::schema::required_nullable::<catalog::catalog::setup::SequentialGuidance>"))]
        pub cleanup_guidance: Option<catalog::catalog::setup::SequentialGuidance>,
    }
}
dto! {
    pub struct Fragment {
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_, usize, MAX_STAGES>")]
        pub path: Vec<usize>,
        /// Actual unchanged top-source correspondence, never a DNA match.
        pub source_top_start: usize,
        pub duplex: DuplexSummary,
        pub modifications: ModificationSummary,
    }
}
dto! {
    pub struct Parent {
        pub path: Vec<usize>,
        pub state_revision: String,
        pub complete: bool,
        pub products_determined: bool,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(schema_with="crate::encoding::schema::required_nullable::<crate::chemistry::tracked_duplex::CheckedCleavageEvidence>"))]
        pub checked: Option<crate::chemistry::tracked_duplex::CheckedCleavageEvidence>,
        pub products: Vec<Fragment>,
    }
}
dto! {
    pub struct StageReport {
        pub stage_index: usize,
        pub carried_enzyme_ids: Vec<String>,
        pub added_enzyme_ids: Vec<String>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(schema_with="crate::encoding::schema::required_nullable::<conditions::ConditionsReport>"))]
        pub conditions: Option<conditions::ConditionsReport>,
        pub actions: Vec<ActionEvidence>,
        pub parents: Vec<Parent>,
    }
}
dto! {
    pub struct Product {
        pub fragment: Fragment,
        /// Self-contained documentary evidence; a decoded state is never an
        /// executor operand or a material capability.
        pub state: crate::chemistry::tracked_duplex::TrackedDuplex,
    }
}
impl Product {
    fn validate_documentary(&self) -> Result<(), Error> {
        self.state.validate()?;
        if crate::encoding::bounded_json::hash(&self.state.duplex.summary()?)?
            != crate::encoding::bounded_json::hash(&self.fragment.duplex)?
            || crate::encoding::bounded_json::hash(&self.state.summary()?)?
                != crate::encoding::bounded_json::hash(&self.fragment.modifications)?
        {
            return Err(bad(
                "final literal duplex/positional state differs from its native summaries",
            ));
        }
        Ok(())
    }
}
dto! {
    pub struct Report {
        pub engine_version: String,
        pub context_revision: String,
        pub source_revision: String,
        pub source_state_revision: String,
        pub source_duplex: DuplexSummary,
        pub sources: Vec<catalog::catalog::Source>,
        pub request: Request,
        pub stages: Vec<StageReport>,
        pub products: Vec<Product>,
        pub complete: bool,
        pub conditions_resolved: bool,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema",schemars(schema_with="crate::encoding::schema::required_nullable::<usize>"))]
        pub selected: Option<usize>,
        /// Conservative cumulative admission, charged before native copies.
        pub materialized_bytes: usize,
        pub cleavage_work: usize,
        pub warnings: Vec<String>,
    }
}

fn bad(message: &str) -> Error {
    Error::Unsupported(format!("staged digest: {message}"))
}
fn text(value: &str, max: usize) -> bool {
    !value.trim().is_empty() && value.len() <= max && !value.chars().any(char::is_control)
}
pub(crate) fn bytes(value: &impl Serialize, max: usize) -> Result<usize, Error> {
    struct Count {
        used: usize,
        max: usize,
    }
    impl Write for Count {
        fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
            self.used = self
                .used
                .checked_add(data.len())
                .filter(|n| *n <= self.max)
                .ok_or_else(|| std::io::Error::other("staged digest bound"))?;
            Ok(data.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut count = Count { used: 0, max };
    serde_json::to_writer(&mut count, value).map_err(|_| Error::TooLarge)?;
    Ok(count.used)
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        if self.stages.is_empty()
            || self.stages.len() > MAX_STAGES
            || (!self.selected_path.is_empty() && self.selected_path.len() != self.stages.len())
            || self.limits.max_fragments == 0
            || self.limits.max_fragments > MAX_FRAGMENTS
            || self
                .selected_path
                .iter()
                .any(|i| *i >= self.limits.max_fragments)
            || self.limits.max_materialized_bytes == 0
            || self.limits.max_materialized_bytes > 64 << 20
            || !(4096..=MAX_REPORT_BYTES).contains(&self.limits.max_report_bytes)
        {
            return Err(bad(
                "invalid finite stage, selection or aggregate resource bounds",
            ));
        }
        bytes(self, MAX_REQUEST_BYTES)?;
        for stage in &self.stages {
            stage.selection.validate()?;
            if stage.selection.enzymes.len() > 12 || stage.after.len() > 16 {
                return Err(Error::TooLarge);
            }
            if let Some(conditions) = &stage.conditions {
                conditions.validate(&stage.selection)?;
            }
            for action in &stage.after {
                match action {
                    Action::HeatInactivate {
                        enzyme_id,
                        instruction_index,
                        temperature_milli_c,
                        minutes,
                    } if text(enzyme_id, 128)
                        && *instruction_index < 8
                        && (0..=100_000).contains(temperature_milli_c)
                        && (1..=100_800).contains(minutes) =>
                    {
                        ()
                    }
                    Action::CleanupAndRebuffer {
                        guidance_index,
                        buffer,
                        assumption,
                    } if *guidance_index < 16 && text(buffer, 128) && text(assumption, 512) => (),
                    _ => return Err(bad("invalid heat/cleanup declaration")),
                }
            }
        }
        Ok(())
    }
    pub fn validate_for(&self, catalogue: &catalog::catalog::Catalog) -> Result<(), Error> {
        self.validate()?;
        for stage in &self.stages {
            stage.selection.validate_for(catalogue)?;
            if let Some(conditions) = &stage.conditions {
                conditions.validate_for(catalogue, &stage.selection)?;
            }
        }
        transitions::prepare(catalogue, self)?;
        Ok(())
    }
}
pub(crate) fn context(source: &str, state: &str, request: &Request) -> Result<String, Error> {
    crate::encoding::bounded_json::hash(&(ENGINE_VERSION, source, state, request))
}
impl Report {
    pub fn validate_documentary(&self) -> Result<(), Error> {
        self.request.validate()?;
        bytes(self, self.request.limits.max_report_bytes)?;
        let hex = |value: &str| {
            value.len() == 64
                && value
                    .bytes()
                    .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
        };
        if self.engine_version != ENGINE_VERSION
            || !hex(&self.source_revision)
            || !hex(&self.source_state_revision)
            || self.context_revision
                != context(
                    &self.source_revision,
                    &self.source_state_revision,
                    &self.request,
                )?
            || self.source_duplex.top_length == 0
            || self.source_duplex.top_length > 1_000_000
            || self.source_duplex.bottom_length == 0
            || self.source_duplex.bottom_length > 1_000_000
            || self.cleavage_work > 100_000_000
            || self.sources.len() > 128
            || self.warnings.len() > 128
            || self.warnings.iter().any(|warning| warning.len() > 4096)
            || self.stages.len() > self.request.stages.len()
            || self.products.len() > self.request.limits.max_fragments
            || self.materialized_bytes > self.request.limits.max_materialized_bytes
            || (self.complete && self.stages.len() != self.request.stages.len())
            || (!self.complete && (!self.products.is_empty() || self.selected.is_some()))
        {
            return Err(bad("report scope, source or completion binding changed"));
        }
        let mut expected = std::collections::BTreeMap::from([(
            Vec::<usize>::new(),
            (
                self.source_state_revision.clone(),
                self.source_duplex.top_length,
                self.source_duplex.bottom_length,
            ),
        )]);
        let mut active = std::collections::BTreeSet::<String>::new();
        for (index, stage) in self.stages.iter().enumerate() {
            if stage.stage_index != index
                || stage.parents.len() > self.request.limits.max_fragments
                || stage.actions.len() != self.request.stages[index].after.len()
            {
                return Err(bad("stage roster changed"));
            }
            let paths = stage
                .parents
                .iter()
                .map(|parent| parent.path.clone())
                .collect::<std::collections::BTreeSet<_>>();
            if paths.len() != stage.parents.len() || paths != expected.keys().cloned().collect() {
                return Err(bad("incoming pool roster changed"));
            }
            let declaration = &self.request.stages[index];
            let ids = declaration
                .selection
                .enzymes
                .iter()
                .map(|e| e.id.clone())
                .collect::<std::collections::BTreeSet<_>>();
            let added = declaration
                .selection
                .enzymes
                .iter()
                .filter(|e| !active.contains(&e.id))
                .map(|e| e.id.clone())
                .collect::<Vec<_>>();
            if !active.is_subset(&ids)
                || stage.carried_enzyme_ids != active.iter().cloned().collect::<Vec<_>>()
                || stage.added_enzyme_ids != added
            {
                return Err(bad("active enzyme carryover changed"));
            }
            active = ids;

            for (actual, requested) in stage.actions.iter().zip(&declaration.after) {
                if crate::encoding::bounded_json::hash(&actual.action)?
                    != crate::encoding::bounded_json::hash(requested)?
                {
                    return Err(bad("transition declaration changed"));
                }
                match requested {
                    Action::HeatInactivate {
                        enzyme_id,
                        temperature_milli_c,
                        minutes,
                        ..
                    } => {
                        let heat = actual
                            .heat_instruction
                            .as_ref()
                            .ok_or_else(|| bad("heat evidence missing"))?;
                        let product = declaration
                            .conditions
                            .as_ref()
                            .and_then(|c| c.formulations.iter().find(|f| &f.enzyme_id == enzyme_id))
                            .and_then(|f| f.formulation_id.as_ref());
                        if actual.formulation_id.as_ref() != product
                            || product.is_none()
                            || actual.cleanup_guidance.is_some()
                            || heat.temperature_milli_c != *temperature_milli_c
                            || heat.minutes != *minutes
                        {
                            return Err(bad(
                                "heat evidence differs from declared product/instruction",
                            ));
                        }
                        if !active.remove(enzyme_id) {
                            return Err(bad("heat enzyme already absent"));
                        }
                        let source_instruction = stage
                            .conditions
                            .as_ref()
                            .and_then(|report| {
                                report
                                    .formulations
                                    .iter()
                                    .find(|f| &f.enzyme_id == enzyme_id)
                            })
                            .and_then(|f| f.formulation.as_ref())
                            .and_then(|f| f.setup.as_ref())
                            .and_then(|setup| match requested {
                                Action::HeatInactivate {
                                    instruction_index, ..
                                } => setup.heat_inactivation.get(*instruction_index),
                                _ => None,
                            });
                        if source_instruction != Some(heat) {
                            return Err(bad(
                                "heat instruction differs from retained exact product evidence",
                            ));
                        }
                        heat.validate().map_err(|e| bad(&e.to_string()))?;
                        if heat
                            .citations
                            .iter()
                            .any(|c| !self.sources.iter().any(|s| s.id == c.source))
                        {
                            return Err(bad("heat citation source missing"));
                        }
                    }
                    Action::CleanupAndRebuffer { .. } => {
                        let guidance = actual
                            .cleanup_guidance
                            .as_ref()
                            .ok_or_else(|| bad("cleanup evidence missing"))?;
                        if actual.formulation_id.is_some()
                            || actual.heat_instruction.is_some()
                            || guidance
                                .citations
                                .iter()
                                .any(|c| !self.sources.iter().any(|s| s.id == c.source))
                        {
                            return Err(bad("cleanup evidence/source changed"));
                        }
                        active.clear();
                        guidance.validate().map_err(|e| bad(&e.to_string()))?;
                    }
                }
            }
            if let Some(conditions) = &stage.conditions {
                conditions.validate()?;
                if crate::encoding::bounded_json::hash(&conditions.options)?
                    != crate::encoding::bounded_json::hash(
                        &self.request.stages[index]
                            .conditions
                            .as_ref()
                            .ok_or_else(|| bad("unexpected assay"))?,
                    )?
                    || conditions.selection != self.request.stages[index].selection
                {
                    return Err(bad("stage assay changed"));
                }
            } else if self.request.stages[index].conditions.is_some() {
                return Err(bad("stage assay missing"));
            }
            let mut outgoing = std::collections::BTreeMap::new();
            for parent in &stage.parents {
                if parent.path.len() != index
                    || !hex(&parent.state_revision)
                    || parent.products.len() > self.request.limits.max_fragments
                {
                    return Err(bad("invalid parent path/material"));
                }
                let (state, top, bottom) = expected
                    .get(&parent.path)
                    .ok_or_else(|| bad("unknown parent path"))?;
                if state != &parent.state_revision || parent.products_determined && !parent.complete
                {
                    return Err(bad("parent state/completion changed"));
                }
                if let Some(checked) = &parent.checked {
                    checked.validate()?;
                    if self.request.mode != Mode::PositionalChecked
                        || checked.source_revision != parent.state_revision
                        || checked.options.selection != declaration.selection
                        || checked.complete != parent.complete
                        || checked.products_determined != parent.products_determined
                    {
                        return Err(bad("checked cleavage binding changed"));
                    }
                } else if self.request.mode == Mode::PositionalChecked && parent.complete {
                    return Err(bad("checked evidence missing"));
                }
                let sum = parent
                    .products
                    .iter()
                    .try_fold((0usize, 0usize), |(t, b), p| {
                        Ok::<_, Error>((
                            t.checked_add(p.duplex.top_length).ok_or(Error::TooLarge)?,
                            b.checked_add(p.duplex.bottom_length)
                                .ok_or(Error::TooLarge)?,
                        ))
                    })?;
                if parent.complete && parent.products_determined && sum != (*top, *bottom)
                    || !parent.products_determined && !parent.products.is_empty()
                {
                    return Err(bad("DNA pool conservation/completion changed"));
                }
                if self.complete && (!parent.complete || !parent.products_determined) {
                    return Err(bad("complete pool contains unresolved parent"));
                }
                for (fragment_index, fragment) in parent.products.iter().enumerate() {
                    let mut expected = parent.path.clone();
                    expected.push(fragment_index);
                    if fragment.path != expected {
                        return Err(bad("cut-order path changed"));
                    }
                    if fragment.source_top_start >= self.source_duplex.top_length
                        || fragment.duplex.top_length > self.source_duplex.top_length
                        || fragment.duplex.bottom_length > self.source_duplex.bottom_length
                        || !hex(&fragment.modifications.state_revision)
                    {
                        return Err(bad("fragment source extent/state changed"));
                    }
                    if outgoing
                        .insert(
                            fragment.path.clone(),
                            (
                                fragment.modifications.state_revision.clone(),
                                fragment.duplex.top_length,
                                fragment.duplex.bottom_length,
                            ),
                        )
                        .is_some()
                    {
                        return Err(bad("duplicate outgoing path"));
                    }
                }
            }
            if outgoing.len() > self.request.limits.max_fragments {
                return Err(Error::TooLarge);
            }
            expected = outgoing;
        }
        if self.conditions_resolved
            != (self.stages.len() == self.request.stages.len()
                && self.stages.iter().all(|stage| {
                    stage
                        .conditions
                        .as_ref()
                        .is_some_and(|c| c.documentary_status == conditions::EvidenceStatus::Known)
                }))
        {
            return Err(bad("assay assessment completeness changed"));
        }
        if self.complete && self.products.len() != expected.len() {
            return Err(bad("final pool size changed"));
        }
        if self.complete
            && self
                .products
                .iter()
                .map(|p| p.fragment.path.clone())
                .collect::<std::collections::BTreeSet<_>>()
                != expected.keys().cloned().collect()
        {
            return Err(bad("final whole pool roster changed"));
        }
        for product in &self.products {
            product.validate_documentary()?;
            let recorded = self
                .stages
                .last()
                .and_then(|stage| {
                    stage
                        .parents
                        .iter()
                        .flat_map(|p| p.products.iter())
                        .find(|fragment| fragment.path == product.fragment.path)
                })
                .ok_or_else(|| bad("final fragment has no retained native cut"))?;
            if crate::encoding::bounded_json::hash(recorded)?
                != crate::encoding::bounded_json::hash(&product.fragment)?
            {
                return Err(bad("final fragment differs from stage output"));
            }
            if product.state.duplex.top.alphabet() != collagene_model::Alphabet::Dna
                || product.state.duplex.bottom.alphabet() != collagene_model::Alphabet::Dna
                || product.fragment.path.len() != self.request.stages.len()
                || product.state.duplex.top.len() != product.fragment.duplex.top_length
                || product.state.duplex.bottom.len() != product.fragment.duplex.bottom_length
                || product.fragment.source_top_start >= self.source_duplex.top_length
                || product.fragment.modifications.top_length != product.state.duplex.top.len()
                || product.fragment.modifications.bottom_length != product.state.duplex.bottom.len()
                || product
                    .fragment
                    .modifications
                    .known_modified
                    .checked_add(product.fragment.modifications.unknown_eligible)
                    .and_then(|n| n.checked_add(product.fragment.modifications.known_unmodified))
                    != Some(
                        product
                            .state
                            .duplex
                            .top
                            .as_str()
                            .bytes()
                            .chain(product.state.duplex.bottom.as_str().bytes())
                            .filter(|base| matches!(base, b'A' | b'C'))
                            .count(),
                    )
            {
                return Err(bad("final physical product shape changed"));
            }
        }
        let selected = self
            .products
            .iter()
            .position(|p| p.fragment.path == self.request.selected_path);
        if self.selected != selected {
            return Err(bad("selected native path changed or is unavailable"));
        }
        Ok(())
    }
    pub fn validate_request(&self, source_revision: &str, request: &Request) -> Result<(), Error> {
        self.validate_documentary()?;
        if self.source_revision != source_revision
            || crate::encoding::bounded_json::hash(&self.request)?
                != crate::encoding::bounded_json::hash(request)?
        {
            return Err(bad("source/request changed"));
        }
        Ok(())
    }
    pub fn protocol_lines(&self) -> Result<Vec<String>, Error> {
        self.validate_documentary()?;
        let mut lines = vec![format!(
            "{}-stage full-pool digest. Mode: {}. Every surviving DNA fragment enters the next stage; no intermediate isolation is inferred. Complete product enumeration: {}.",
            self.request.stages.len(),
            self.request.mode.label(),
            self.complete
        )];
        for stage in &self.stages {
            let declaration = &self.request.stages[stage.stage_index];
            lines.push(format!(
                "Stage {}: {}. {} incoming DNA fragments; {} enzymes carried over, {} added.",
                stage.stage_index + 1,
                declaration
                    .selection
                    .enzymes
                    .iter()
                    .map(|e| e.enzyme.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", "),
                stage.parents.len(),
                stage.carried_enzyme_ids.len(),
                stage.added_enzyme_ids.len()
            ));
            if let Some(conditions) = &stage.conditions {
                lines.push(format!(
                    "Declared assay: {} at {} °C for {} minutes; documentary status {}.",
                    conditions.options.buffer,
                    conditions.options.temperature_milli_c as f64 / 1000.0,
                    conditions.options.incubation_minutes,
                    conditions.documentary_status.label()
                ));
            } else {
                lines.push("Assay conditions were not declared; compatibility and completion remain unassessed.".into());
            }
            for action in &stage.actions {
                lines.push(match &action.action {
                    Action::HeatInactivate { enzyme_id, temperature_milli_c, minutes, .. } => {
                        let name = declaration.selection.enzymes.iter().find(|e| &e.id == enzyme_id).map(|e|e.enzyme.name.as_str()).unwrap_or("declared enzyme");
                        format!("After stage {}: follow the exact selected-product heat instruction for {} at {} °C for {} minutes.",stage.stage_index+1,name,*temperature_milli_c as f64/1000.0,minutes)
                    },
                    Action::CleanupAndRebuffer { buffer, assumption, .. } => format!("After stage {}: cleanup and rebuffer into {} under the explicit operator assumption: {}.",stage.stage_index+1,buffer,assumption),
                });
            }
        }
        for (index, product) in self.products.iter().enumerate() {
            lines.push(format!(
                "{}: path {}; {:?}; {} top / {} bottom bases; {} retained nicks.",
                if self.selected == Some(index) {
                    "Selected path"
                } else {
                    "Alternative fragment"
                },
                product
                    .fragment
                    .path
                    .iter()
                    .map(|i| (i + 1).to_string())
                    .collect::<Vec<_>>()
                    .join(" → "),
                product.fragment.duplex.topology,
                product.state.duplex.top.len(),
                product.state.duplex.bottom.len(),
                product.fragment.duplex.nicks.len()
            ));
        }
        lines.extend(self.warnings.iter().cloned());
        Ok(lines)
    }
    pub fn fasta(&self) -> Result<String, Error> {
        self.validate_documentary()?;
        let mut output = String::new();
        for (index, product) in self.products.iter().enumerate() {
            let path = product
                .fragment
                .path
                .iter()
                .map(|i| (i + 1).to_string())
                .collect::<Vec<_>>()
                .join("-");
            for (strand, sequence) in [
                ("top", &product.state.duplex.top),
                ("bottom", &product.state.duplex.bottom),
            ] {
                output.push_str(&format!(
                    ">digest_fragment_{}_{}_5to3 {} path={} topology={:?}\n{}\n",
                    index + 1,
                    strand,
                    if self.selected == Some(index) {
                        "selected"
                    } else {
                        "alternative"
                    },
                    path,
                    product.fragment.duplex.topology,
                    sequence.as_str()
                ));
            }
        }
        Ok(output)
    }
}
