//! Borrowed JSON admission of the exact retained assessment shape before cloning metadata.
use crate::{
    Result,
    assessment::{Assessment, AxisBinding, InputBinding, Limits, Outcome},
    bounded_json,
    input::{Axis, Input},
    profile::Profile,
};
use serde::{Serialize, Serializer, ser::SerializeSeq};

struct Axes<'a>(&'a [Axis]);
impl Serialize for Axes<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.0.len()))?;
        for axis in self.0 {
            #[derive(Serialize)]
            struct Binding<'a> {
                id: &'a str,
                sequence_blake3: &'a str,
                sequence_length: usize,
                topology: collagene_model::Topology,
            }
            let hash = blake3::hash(axis.sequence.as_str().as_bytes()).to_hex();
            sequence.serialize_element(&Binding {
                id: &axis.id,
                sequence_blake3: hash.as_str(),
                sequence_length: axis.sequence.len(),
                topology: axis.topology,
            })?;
        }
        sequence.end()
    }
}
#[derive(Serialize)]
struct InputView<'a> {
    phase_id: &'a str,
    axes: Axes<'a>,
    items: &'a [crate::input::Item],
    contexts: &'a [crate::input::Context],
}
#[derive(Serialize)]
struct Seed<'a> {
    engine: &'a str,
    profile_identity: &'a str,
    profile_id: &'a str,
    profile_revision: &'a str,
    profile_kind: crate::profile::ProfileKind,
    source_evidence: &'a [crate::profile::Source],
    limitations: &'a [String],
    catalog_edition: &'a str,
    catalog_content_hash: &'a str,
    scope: &'a str,
    authority: &'a str,
    request_revision: &'a str,
    phase_id: &'a str,
    input: InputView<'a>,
    limits: &'a Limits,
    outcome: Outcome,
    complete: bool,
    comparisons: usize,
    violations_observed: usize,
    indeterminate_observed: usize,
    advisories_observed: usize,
    findings: &'a [crate::assessment::Finding],
    budgets_hit: &'a [crate::assessment::BudgetHit],
}
pub(crate) const AUTHORITY: &str = "Source-bound local phase format only; no native prior-product, stock, activity or experimental authority";

pub(crate) fn create(
    profile: &Profile,
    input: &Input,
    limits: &Limits,
) -> Result<(Assessment, usize)> {
    let phase = profile.phase(&input.phase_id)?;
    let input_view = || InputView {
        phase_id: &input.phase_id,
        axes: Axes(&input.axes),
        items: &input.items,
        contexts: &input.contexts,
    };
    let request = bounded_json(
        &(
            crate::ENGINE_VERSION,
            profile.identity(),
            input_view(),
            limits,
        ),
        128 * 1024,
    )?;
    let revision = blake3::hash(&request).to_hex().to_string();
    let seed = Seed {
        engine: crate::ENGINE_VERSION,
        profile_identity: profile.identity(),
        profile_id: &profile.definition().id,
        profile_revision: &profile.definition().revision,
        profile_kind: profile.kind(),
        source_evidence: &profile.definition().sources,
        limitations: &profile.definition().limitations,
        catalog_edition: &profile.catalog_pin().edition,
        catalog_content_hash: &profile.catalog_pin().content_hash,
        scope: &phase.scope,
        authority: AUTHORITY,
        request_revision: &revision,
        phase_id: &phase.id,
        input: input_view(),
        limits,
        outcome: Outcome::Indeterminate,
        complete: true,
        comparisons: 0,
        violations_observed: 0,
        indeterminate_observed: 0,
        advisories_observed: 0,
        findings: &[],
        budgets_hit: &[],
    };
    let retained = bounded_json(&seed, limits.max_report_bytes)?.len();
    let report = Assessment {
        engine: seed.engine.into(),
        profile_identity: seed.profile_identity.into(),
        profile_id: seed.profile_id.into(),
        profile_revision: seed.profile_revision.into(),
        profile_kind: seed.profile_kind,
        source_evidence: seed.source_evidence.to_vec(),
        limitations: seed.limitations.to_vec(),
        catalog_edition: seed.catalog_edition.into(),
        catalog_content_hash: seed.catalog_content_hash.into(),
        scope: seed.scope.into(),
        authority: seed.authority.into(),
        request_revision: seed.request_revision.into(),
        phase_id: seed.phase_id.into(),
        input: InputBinding {
            phase_id: input.phase_id.clone(),
            axes: input
                .axes
                .iter()
                .map(|axis| AxisBinding {
                    id: axis.id.clone(),
                    sequence_blake3: blake3::hash(axis.sequence.as_str().as_bytes())
                        .to_hex()
                        .to_string(),
                    sequence_length: axis.sequence.len(),
                    topology: axis.topology,
                })
                .collect(),
            items: input.items.clone(),
            contexts: input.contexts.clone(),
        },
        limits: limits.clone(),
        outcome: seed.outcome,
        complete: seed.complete,
        comparisons: 0,
        violations_observed: 0,
        indeterminate_observed: 0,
        advisories_observed: 0,
        findings: Vec::new(),
        budgets_hit: Vec::new(),
    };
    Ok((report, retained))
}
