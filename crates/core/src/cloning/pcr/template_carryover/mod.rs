//! Documentary parental-template eligibility from the caller's same native PCR
//! execution. Fragmentation never establishes purification or parental absence.
use crate::{
    chemistry::tracked_duplex::{
        self as tracked, CheckedCleavageEvidence, CheckedDigestOptions, CleavageBudget,
        TrackedDuplex,
    },
    cloning::restriction::{
        catalog::{self, ProfileRef},
        conditions::{self, ConditionsReport, ReactionConditions},
    },
    encoding::bounded_json,
    planning::plan::Source,
};
use collagene_model::Error;
use serde::{Deserialize, Serialize};

pub const ENGINE_VERSION: &str = "parental-template-review-1";
pub const MAX_REVIEW_BYTES: usize = 1024 * 1024;
pub const MAX_TREATMENT_BYTES: usize = 128 * 1024;
pub const MAX_SITES: usize = 128;
const MAX_COMPARISONS: usize = 4_000_000;
const SCOPE: &str = "Conditional NEB DpnI R0176 canonical GATC eligibility from actual supplied parental and newly synthesized PCR strand states. Fully paired N6-adenine methylation permits nominal blunt cleavage only within the admitted known-unmodified C5C context. Hemi, unknown, conflicting modifications, nicks, incomplete scans and unsupported states remain unresolved. Site eligibility and nominal fragmentation do not establish complete consumption, template removal, purification, transformation, absence of parental colonies or experimental success. The native caller binds the actual PCR/template occurrence; equal DNA or source labels do not establish this relationship. PCR products and molecular verification are unchanged by this advice.";
macro_rules! dto {
    ($item:item) => {
        #[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
dto! {
    pub struct Treatment {
        pub profile: ProfileRef,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub conditions: Option<ReactionConditions>,
    }
}
dto! {
    pub struct Binding {
        pub plan_revision: String,
        pub pcr_step: usize,
        pub parent: Source,
    }
}
dto! {
    pub enum TemplateAbsence { NotEstablished }
}
dto! {
    pub struct Citation { pub url: String, pub locator: String }
}
dto! {
    pub enum ReviewState {
        Assessed {
            parent: CheckedCleavageEvidence,
            product: CheckedCleavageEvidence,
            #[serde(deserialize_with = "crate::encoding::required_option")]
            #[cfg_attr(feature = "json-schema", schemars(required))]
            conditions: Option<ConditionsReport>,
        },
        Unavailable { reason: String },
    }
}
dto! {
    pub struct Review {
        pub engine_version: String,
        pub binding: Binding,
        pub treatment: Treatment,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub parent_state_revision: Option<String>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub product_state_revision: Option<String>,
        pub state: ReviewState,
        pub template_absence: TemplateAbsence,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Citation, 4>")]
        pub citations: Vec<Citation>,
        pub context_revision: String,
        pub report_revision: String,
        pub scope: String,
    }
}
fn bad(message: &str) -> Error {
    Error::Unsupported(format!("parental-template treatment: {message}"))
}
fn hash(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'a'..=b'f'))
}
fn citations() -> Vec<Citation> {
    [
        ("https://www.neb.com/en/products/r0176-dpni", "Canonical GATC blunt cleavage and positive methylated-substrate requirement; overlapping CpG context is outside the initial rule."),
        ("https://www.neb.com/en/faqs/will-dpni-cleave-hemimethylated-dna", "Hemimethylated cleavage is slower; no duration multiplier or completion model is inferred."),
        ("https://doi.org/10.1093/nar/gku546", "Paired N6-methyladenine recognition; structural/biochemical evidence, not a reaction-success model."),
    ].into_iter().map(|(url,locator)|Citation{url:url.into(),locator:locator.into()}).collect()
}
impl Treatment {
    pub fn validate(&self) -> Result<(), Error> {
        self.profile.validate()?;
        if let Some(options) = &self.conditions {
            options.validate(&self.profile.selection)?;
            if options.formulations.iter().any(|choice| {
                choice
                    .formulation_id
                    .as_ref()
                    .is_some_and(|id| id != &self.profile.formulation_id)
            }) {
                return Err(bad(
                    "condition formulation differs from the exact treatment profile",
                ));
            }
        }
        bounded_json::preflight(self, MAX_TREATMENT_BYTES)
    }
}
impl Binding {
    fn validate(&self) -> Result<(), Error> {
        if !hash(&self.plan_revision) || self.pcr_step >= 1000 {
            return Err(bad("plan/step binding is invalid"));
        }
        match &self.parent {
            Source::Input(id)
                if !id.trim().is_empty()
                    && id.len() <= 128
                    && !id.chars().any(char::is_control) => {}
            Source::Step(step) if *step < self.pcr_step => {}
            _ => {
                return Err(bad(
                    "parent is not an actual earlier step or bounded input handle",
                ));
            }
        }
        Ok(())
    }
}
impl Review {
    fn context(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            ENGINE_VERSION,
            &self.binding,
            &self.treatment,
            &self.parent_state_revision,
            &self.product_state_revision,
        ))
    }
    fn content(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine_version,
            &self.binding,
            &self.treatment,
            &self.parent_state_revision,
            &self.product_state_revision,
            &self.state,
            &self.template_absence,
            &self.citations,
            &self.context_revision,
            &self.scope,
        ))
    }
    fn finish(mut self) -> Result<Self, Error> {
        bounded_json::preflight(&self, MAX_REVIEW_BYTES)?;
        self.context_revision = self.context()?;
        self.report_revision = self.content()?;
        self.validate_binding(&self.context_revision)?;
        Ok(self)
    }
    /// Current documentary integrity; a retained receipt is not native authority.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        bounded_json::preflight(self, MAX_REVIEW_BYTES)?;
        self.binding.validate()?;
        self.treatment.validate()?;
        if self.engine_version != ENGINE_VERSION
            || self.scope != SCOPE
            || self.citations != citations()
            || self.context_revision != expected
            || !hash(expected)
            || self.context()? != expected
            || self.report_revision != self.content()?
        {
            return Err(bad("review identity or context differs"));
        }
        for revision in [&self.parent_state_revision, &self.product_state_revision]
            .into_iter()
            .flatten()
        {
            if !hash(revision) {
                return Err(bad("invalid actual-state revision"));
            }
        }
        match &self.state {
            ReviewState::Assessed {
                parent,
                product,
                conditions,
            } => {
                for (evidence, revision) in [
                    (parent, &self.parent_state_revision),
                    (product, &self.product_state_revision),
                ] {
                    evidence.validate()?;
                    if evidence.engine_version != tracked::ENGINE_VERSION
                        || evidence.profile_version != tracked::PROFILE_VERSION
                        || evidence.profile_revision != tracked::profile_revision()
                        || Some(&evidence.source_revision) != revision.as_ref()
                        || evidence.options.selection != self.treatment.profile.selection
                        || evidence.options.max_sites != MAX_SITES
                        || evidence.options.max_comparisons != MAX_COMPARISONS
                    {
                        return Err(bad("checked eligibility source/profile/options differ"));
                    }
                }
                match (conditions, &self.treatment.conditions) {
                    (Some(report), Some(options)) => {
                        report.validate_binding(&conditions::documentary_revision(
                            &self.treatment.profile.selection,
                            options,
                        )?)?;
                    }
                    (None, None) => {}
                    _ => return Err(bad("documentary conditions are unpaired")),
                }
            }
            ReviewState::Unavailable { reason } => {
                if reason.trim().is_empty()
                    || reason.len() > 512
                    || reason.chars().any(char::is_control)
                {
                    return Err(bad("unavailable reason must be bounded plain text"));
                }
            }
        }
        Ok(())
    }
    pub fn validate_for_operation(
        &self,
        plan_revision: &str,
        pcr_step: usize,
        parent: &Source,
        treatment: &Treatment,
    ) -> Result<(), Error> {
        self.validate_binding(&self.context_revision)?;
        if self.binding.plan_revision != plan_revision
            || self.binding.pcr_step != pcr_step
            || &self.binding.parent != parent
            || &self.treatment != treatment
        {
            return Err(bad("review differs from the actual PCR operation"));
        }
        Ok(())
    }
    pub fn protocol_lines(&self) -> Result<Vec<String>, Error> {
        self.validate_binding(&self.context_revision)?;
        let mut lines = vec![
            format!(
                "Parental-template treatment advice · PCR step{} · plan{}",
                self.binding.pcr_step + 1,
                self.binding.plan_revision
            ),
            SCOPE.into(),
        ];
        match &self.state {
            ReviewState::Unavailable { reason } => {
                lines.push(format!("Eligibility unavailable: {reason}"))
            }
            ReviewState::Assessed {
                parent,
                product,
                conditions,
            } => {
                for (role, evidence) in [("Parent", parent), ("New PCR product", product)] {
                    lines.push(format!("{role}: actual state {}; recognition scan complete={}; eligibility fully determined={}; {} retained sites; {} charged comparisons.",evidence.source_revision,evidence.complete,evidence.products_determined,evidence.sites.len(),evidence.comparisons));
                    for site in &evidence.sites {
                        lines.push(format!(
                            "{role} GATC at{}; nominal top/bottom boundaries {:?}/{:?}; {:?}: {}",
                            site.recognition_start,
                            site.top_cut,
                            site.bottom_cut,
                            site.outcome,
                            site.reason
                        ));
                    }
                    lines.extend(evidence.limits.iter().cloned());
                }
                if let Some(report) = conditions {
                    lines.push(format!("Documentary conditions {:?}; request {}; buffer {}; temperature {} mC; incubation {} minutes. Activity evidence is not cleavage completion.",report.documentary_status,report.request_revision,report.options.buffer,report.options.temperature_milli_c,report.options.incubation_minutes));
                    for formulation in &report.formulations {
                        lines.push(format!(
                            "Exact formulation evidence: {}",
                            serde_json::to_string(formulation)
                                .map_err(|error| Error::Format(error.to_string()))?
                        ));
                    }
                    if let Some(setup) = &report.setup {
                        lines.extend(setup.protocol_lines()?);
                    }
                    for source in &report.sources {
                        lines.push(format!(
                            "Condition source: {} · {}",
                            source.url, source.edition
                        ));
                    }
                }
            }
        }
        lines.push("Template absence: NotEstablished. No purification, isolation or colony-background claim.".into());
        for citation in &self.citations {
            lines.push(format!("Source: {} · {}", citation.url, citation.locator));
        }
        Ok(lines)
    }
}
pub fn unavailable(
    binding: &Binding,
    treatment: &Treatment,
    reason: &str,
) -> Result<Review, Error> {
    binding.validate()?;
    treatment.validate()?;
    Review {
        engine_version: ENGINE_VERSION.into(),
        binding: binding.clone(),
        treatment: treatment.clone(),
        parent_state_revision: None,
        product_state_revision: None,
        state: ReviewState::Unavailable {
            reason: reason.into(),
        },
        template_absence: TemplateAbsence::NotEstablished,
        citations: citations(),
        context_revision: String::new(),
        report_revision: String::new(),
        scope: SCOPE.into(),
    }
    .finish()
}
/// Caller binds actual parent/template and PCR product from the same execution.
/// This function inspects those states once and never reconstructs PCR or stocks.
pub fn assess(
    binding: &Binding,
    parent: &TrackedDuplex,
    product: &TrackedDuplex,
    treatment: &Treatment,
    budget: &mut CleavageBudget,
) -> Result<Review, Error> {
    binding.validate()?;
    treatment.validate()?;
    let catalogue = catalog::builtin_catalog()?;
    treatment.profile.validate_for(&catalogue)?;
    let options = CheckedDigestOptions {
        selection: treatment.profile.selection.clone(),
        max_comparisons: MAX_COMPARISONS,
        max_sites: MAX_SITES,
    };
    parent.checked_digest_preflight(&options)?;
    product.checked_digest_preflight(&options)?;
    let parent_revision = parent.state_revision()?;
    let product_revision = product.state_revision()?;
    let inspected = (|| {
        let parent = tracked::checked_cleavage_with_budget(parent, &options, budget)?;
        let product = tracked::checked_cleavage_with_budget(product, &options, budget)?;
        let conditions = treatment
            .conditions
            .as_ref()
            .map(|options| conditions::assess(&catalogue, &treatment.profile.selection, options))
            .transpose()?;
        Ok::<_, Error>(ReviewState::Assessed {
            parent,
            product,
            conditions,
        })
    })();
    let state=match inspected {
        Ok(state)=>state,
        Err(Error::TooLarge)=>ReviewState::Unavailable{reason:"Bounded eligibility/conditions evidence could not be retained; no template-clearance conclusion.".into()},
        Err(error)=>return Err(error),
    };
    Review {
        engine_version: ENGINE_VERSION.into(),
        binding: binding.clone(),
        treatment: treatment.clone(),
        parent_state_revision: Some(parent_revision),
        product_state_revision: Some(product_revision),
        state,
        template_absence: TemplateAbsence::NotEstablished,
        citations: citations(),
        context_revision: String::new(),
        report_revision: String::new(),
        scope: SCOPE.into(),
    }
    .finish()
}

#[cfg(test)]
mod tests;
