//! Native full-catalog digest choices for an exact point in the cloning graph.
//! Previews propose the current Operation; no fragment summary supplies material.
use super::Workflow;
use crate::{
    cloning::restriction::{
        catalog,
        conditions::{ReactionConditions, source::SourceReport},
        inspection::FragmentSummary,
    },
    planning::plan::{Operation, Source},
};
use serde::{Deserialize, Serialize};

const MAX_FRAGMENTS: usize = 10_000;
const MAX_REPORT_BYTES: usize = 4 << 20;
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub workflow: Workflow,
    /// Existing prefix to evaluate. An inserted/replaced operation goes here;
    /// only inputs and earlier producer steps may supply its substrate.
    pub index: usize,
    pub source: Source,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 64>")]
    pub enzyme_ids: Vec<String>,
    pub fragment_index: usize,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub conditions: Option<ReactionConditions>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub request_fingerprint: String,
    pub source_revision: String,
    pub state_revision: String,
    pub operation: Operation,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, FragmentSummary, MAX_FRAGMENTS>"
    )]
    pub fragments: Vec<FragmentSummary>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub conditions_report: Option<SourceReport>,
}
impl Request {
    pub fn revision(&self) -> Result<String, String> {
        self.workflow.validate_structure()?;
        if self.index > self.workflow.plan.steps.len()
            || self.index >= crate::planning::editing::MAX_STEPS
            || self.enzyme_ids.is_empty()
            || self.enzyme_ids.len() > 64
            || self.fragment_index >= MAX_FRAGMENTS
            || self
                .enzyme_ids
                .iter()
                .any(|id| id.is_empty() || id.len() > 96 || id.chars().any(char::is_control))
            || self
                .enzyme_ids
                .iter()
                .collect::<std::collections::BTreeSet<_>>()
                .len()
                != self.enzyme_ids.len()
        {
            return Err("Choose a graph position, distinct enzymes and a digest fragment.".into());
        }
        match &self.source {
            Source::Input(id)
                if self
                    .workflow
                    .plan
                    .inputs
                    .iter()
                    .any(|input| &input.id == id) =>
            {
                ()
            }
            Source::Step(index) if *index < self.index => (),
            _ => return Err("Choose an input or a step before the digest.".into()),
        }
        crate::encoding::bounded_json::preflight(self, 16 << 20)
            .and_then(|()| {
                crate::encoding::bounded_json::hash(&("workflow-catalog-digest-1", self))
            })
            .map_err(|error| error.to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Report, String> {
        use crate::chemistry::{
            Duplex,
            tracked_duplex::{self, TrackedDuplex},
        };
        let request_fingerprint = self.revision()?;
        let sources = super::native_sources::NativeSources::frozen(&self.workflow);
        sources.admit_captures()?;
        let catalog = catalog::builtin_catalog().map_err(|error| error.to_string())?;
        let selection =
            catalog::select(&catalog, &self.enzyme_ids).map_err(|error| error.to_string())?;
        // Exactly the operation owner's assumed-complete profile. Checked
        // methylation-dependent permission is a separate typed operation.
        let enzymes = selection
            .assumed_cleavage_enzymes(&catalog)
            .map_err(|error| error.to_string())?;
        let (source, tracked) = match &self.source {
            Source::Input(id) => {
                let source = self
                    .workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|input| &input.id == id)
                    .ok_or("The digest input is unavailable.")?
                    .molecule
                    .clone();
                let duplex = Duplex::from_molecule(&source).map_err(|error| error.to_string())?;
                let tracked = TrackedDuplex::from_unknown_duplex(&duplex)
                    .map_err(|error| error.to_string())?;
                (source, tracked)
            }
            Source::Step(index) => {
                let prefix = super::native_sources::PrefixReplay::with_sources(
                    &self.workflow,
                    self.index,
                    &sources,
                )?;
                let reference = Source::Step(*index);
                let source = prefix.reference(&reference)?.clone();
                let tracked = prefix
                    .material(&reference)
                    .ok_or("The selected step has no reconstructed strand material.")?
                    .clone();
                (source, tracked)
            }
        };
        let source_revision = source.revision();
        let state_revision = tracked
            .summary()
            .map_err(|error| error.to_string())?
            .state_revision;
        let conditions_report = self
            .conditions
            .as_ref()
            .map(|options| {
                SourceReport::assess(&catalog, &source, &tracked, &selection, options)
                    .map_err(|error| error.to_string())
            })
            .transpose()?;
        let mut budget =
            tracked_duplex::CleavageBudget::new(100_000_000).map_err(|error| error.to_string())?;
        let mut admission =
            tracked_duplex::DigestAdmission::new(32 << 20).map_err(|error| error.to_string())?;
        let fragments = tracked_duplex::digest_pool_with_budget(
            &tracked,
            &enzymes,
            &mut budget,
            &mut admission,
            MAX_FRAGMENTS,
        )
        .map_err(|error| error.to_string())?;
        if self.fragment_index >= fragments.len() {
            return Err(format!(
                "Choose one of the {} digest fragments.",
                fragments.len()
            ));
        }
        let fragments = fragments
            .into_iter()
            .enumerate()
            .map(|(index, fragment)| {
                Ok(FragmentSummary {
                    index,
                    top_start: fragment.top_start,
                    bottom_start: fragment.bottom_start,
                    duplex: fragment
                        .duplex
                        .duplex
                        .summary()
                        .map_err(|error| error.to_string())?,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let report = Report {
            request_fingerprint,
            source_revision,
            state_revision,
            operation: Operation::CatalogDigest {
                template: self.source.clone(),
                selection,
                conditions: self.conditions.clone(),
                fragment_index: self.fragment_index,
            },
            fragments,
            conditions_report,
        };
        report.validate_for(self)?;
        Ok(report)
    }
}
impl Report {
    /// Current source/choice receipt only; the native operation replays the
    /// graph and cleavage when it is committed or used by downstream steps.
    pub fn validate_for(&self, request: &Request) -> Result<(), String> {
        let hash =
            |value: &str| value.len() == 64 && value.bytes().all(|byte| byte.is_ascii_hexdigit());
        if self.request_fingerprint != request.revision()?
            || !hash(&self.source_revision)
            || !hash(&self.state_revision)
            || self.fragments.is_empty()
            || self.fragments.len() > MAX_FRAGMENTS
            || request.fragment_index >= self.fragments.len()
        {
            return Err("The workflow changed while preparing its digest.".into());
        }
        let Operation::CatalogDigest {
            template,
            selection,
            conditions,
            fragment_index,
        } = &self.operation
        else {
            return Err("Expected a catalog restriction digest.".into());
        };
        selection.validate().map_err(|error| error.to_string())?;
        if template != &request.source
            || *fragment_index != request.fragment_index
            || selection
                .enzymes
                .iter()
                .map(|enzyme| &enzyme.id)
                .ne(request.enzyme_ids.iter())
            || crate::encoding::bounded_json::hash(conditions).map_err(|error| error.to_string())?
                != crate::encoding::bounded_json::hash(&request.conditions)
                    .map_err(|error| error.to_string())?
        {
            return Err("The digest differs from its selected source or enzymes.".into());
        }
        if let Source::Input(id) = &request.source {
            if request
                .workflow
                .plan
                .inputs
                .iter()
                .find(|input| &input.id == id)
                .is_none_or(|input| input.revision != self.source_revision)
            {
                return Err("The digest source changed.".into());
            }
        }
        if self.conditions_report.is_some() != request.conditions.is_some() {
            return Err("The digest conditions changed.".into());
        }
        if let Some(report) = &self.conditions_report {
            report
                .validate_historical()
                .map_err(|error| error.to_string())?;
            if report.source_revision != self.source_revision
                || report.material_revision != self.state_revision
            {
                return Err("The digest condition assessment names another source.".into());
            }
        }
        for (index, fragment) in self.fragments.iter().enumerate() {
            if fragment.index != index
                || fragment.top_start > collagene_model::MAX_SEQUENCE_LEN
                || fragment.duplex.top_length > collagene_model::MAX_SEQUENCE_LEN
                || fragment.duplex.bottom_length > collagene_model::MAX_SEQUENCE_LEN
                || fragment.duplex.nicks.len() > 10_000
                || fragment.bottom_start.unsigned_abs()
                    > collagene_model::MAX_SEQUENCE_LEN as u64 + 2048
                || fragment.duplex.bottom_start.unsigned_abs()
                    > collagene_model::MAX_SEQUENCE_LEN as u64 + 2048
            {
                return Err("Invalid digest fragment geometry.".into());
            }
            if let Some((left, right)) = &fragment.duplex.ends {
                for end in [left, right] {
                    if end.overhang.len() > 2048
                        || end
                            .overhang
                            .bytes()
                            .any(|base| !b"ACGTRYSWKMBDHVN".contains(&base))
                    {
                        return Err("Invalid digest end geometry.".into());
                    }
                }
            }
        }
        crate::encoding::bounded_json::preflight(self, MAX_REPORT_BYTES)
            .map_err(|error| error.to_string())
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use collagene_model::{Molecule, Topology};
    fn request() -> Request {
        let source = Molecule::dna("PmeI template", "AAGTTTAAACCC", Topology::Linear).unwrap();
        let history =
            crate::documents::history::DocumentHistory::new("template", source.clone()).unwrap();
        let binding = history.binding();
        let mut workflow = Workflow::new("Manual digest".into());
        workflow
            .capture(&source, binding.document_id, binding.event_id, None, false)
            .unwrap();
        Request {
            workflow,
            index: 0,
            source: Source::Input("component-1".into()),
            enzyme_ids: vec!["pmei".into()],
            fragment_index: 0,
            conditions: None,
        }
    }
    #[test]
    fn manual_digest_uses_the_full_catalog_and_carries_exact_identity_pins() {
        let request = request();
        let report = request.execute().unwrap();
        assert_eq!(report.fragments.len(), 2);
        assert_eq!(report.fragments[0].duplex.top_length, 6);
        assert!(
            matches!(report.operation,Operation::CatalogDigest{ref selection,..} if selection.enzymes[0].id=="pmei")
        );
        let mut changed = request.clone();
        changed.fragment_index = 1;
        assert!(report.validate_for(&changed).is_err());
    }
    #[test]
    fn digest_of_an_intermediate_preserves_its_actual_terminal_chemistry() {
        let mut request = request();
        request.workflow.plan.steps.push(Operation::TreatEnds {
            template: request.source.clone(),
            treatment: crate::chemistry::EndTreatment::Dephosphorylate,
        });
        request.workflow.builder.as_mut().unwrap().enabled = false;
        request.index = 1;
        request.source = Source::Step(0);
        let report = request.execute().unwrap();
        let ends = report.fragments[0].duplex.ends.as_ref().unwrap();
        assert_eq!(
            ends.0.chemistry.five_prime,
            crate::chemistry::FivePrime::Hydroxyl
        );
        assert_eq!(
            ends.1.chemistry.five_prime,
            crate::chemistry::FivePrime::Phosphate
        );
        let mut forward = request;
        forward.source = Source::Step(1);
        assert!(forward.revision().is_err());
    }
}
