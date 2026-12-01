use crate::{
    cloning::pcr::{
        collection_binding,
        primers::{ComplementarityReport, PrimerAnalysis, ThermoConditions},
    },
    documents::workspace::Workspace,
    encoding::bounded_json,
    material::{lineage::EventBinding, run},
};
use collagene_model::{Alphabet, Error};
use collagene_oligo_binding::{Collection, Options};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
pub const ENGINE: &str = "primer-pool-2";
pub const MAX_OLIGOS: usize = 128;
pub const MAX_REFERENCES: usize = 16;
pub const MAX_INTERACTIONS: usize = 8256;
pub const MAX_SCANS: usize = 32768;
pub const MAX_REPORT_BYTES: usize = 16 * 1024 * 1024;
pub const MAX_WORK: usize = 200_000_000;
pub const SCOPE: &str = "Supplied-reference sequence advice only. Contiguous complementarity runs and optional unmodified-DNA reference energies are distinct measures. Reference energies use fixed 37 °C / 1 M NaCl / pH 7, not the declared PCR/duplex melting conditions; missing parameter coverage and limited searches do not establish absence or an overall physical minimum. Amplicons are exact, nonoverlapping one-turn PCR geometries; mismatches, uncertain source calls, polymerase activity, whole-genome coverage and experimental amplification are not established. Unlisted products mean only not in the declared intended roster, not a biological off-target verdict.";
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("primer pool: {s}"))
}
fn token(s: &str) -> bool {
    !s.trim().is_empty() && s.len() <= 64 && !s.chars().any(char::is_control)
}
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Reference {
    pub id: String,
    pub event: EventBinding,
}
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct IntendedAmplicon {
    pub pair_id: String,
    pub forward_id: String,
    pub reverse_id: String,
    pub reference_id: String,
    /// Selected reference forward-axis start and one-turn template span, excluding tails.
    pub template_start: usize,
    pub template_length: usize,
}
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Limits {
    pub max_work: usize,
    pub max_hits: usize,
    pub max_products: usize,
    pub max_report_bytes: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_work: 40_000_000,
            max_hits: 1000,
            max_products: 256,
            max_report_bytes: 4 * 1024 * 1024,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_work > MAX_WORK
            || self.max_hits > 10_000
            || self.max_products > 4096
            || !(64 * 1024..=MAX_REPORT_BYTES).contains(&self.max_report_bytes)
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub collection: Collection,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_,Reference,MAX_REFERENCES>"
    )]
    pub references: Vec<Reference>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,IntendedAmplicon,128>")]
    pub intended: Vec<IntendedAmplicon>,
    pub conditions: ThermoConditions,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(
        feature = "json-schema",
        schemars(
            schema_with = "crate::encoding::schema::required_nullable::<super::energy::StructureSettings>"
        )
    )]
    pub structures: Option<super::energy::StructureSettings>,
    pub binding_options: Options,
    pub limits: Limits,
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        self.collection.validate()?;
        self.conditions.validate()?;
        if let Some(settings) = &self.structures {
            settings.validate()?;
        }
        self.binding_options.validate()?;
        self.limits.validate()?;
        let n = self.collection.oligos.len();
        if n > MAX_OLIGOS
            || self.references.is_empty()
            || self.references.len() > MAX_REFERENCES
            || self.intended.len() > 128
            || self.references.len() * n * (n + 1) / 2 > MAX_SCANS
        {
            return Err(Error::TooLarge);
        }
        let mut ids = BTreeSet::new();
        for r in &self.references {
            if !token(&r.id) || !ids.insert(&r.id) {
                return Err(bad("reference roles must be unique bounded names"));
            }
            run::event_shape(&r.event)?;
        }
        let mut intents = BTreeSet::new();
        for p in &self.intended {
            if !token(&p.pair_id)
                || !intents.insert(&p.pair_id)
                || !self.references.iter().any(|r| r.id == p.reference_id)
                || !self.collection.oligos.iter().any(|o| o.id == p.forward_id)
                || !self.collection.oligos.iter().any(|o| o.id == p.reverse_id)
                || p.template_length == 0
            {
                return Err(bad("intended pair/target roster differs"));
            }
        }
        bounded_json::preflight(self, 256 * 1024)
    }
    pub fn preflight(&self, workspace: &Workspace) -> Result<(), Error> {
        self.validate()?;
        workspace.validate_receipt()?;
        let mut bases = 0usize;
        let mut model_bytes = 0usize;
        for r in &self.references {
            let m = run::resolve(workspace, &r.event)?;
            model_bytes = model_bytes
                .checked_add(bounded_json::size(m, 16 * 1024 * 1024)?)
                .ok_or(Error::TooLarge)?;
            if model_bytes > 16 * 1024 * 1024 {
                return Err(Error::TooLarge);
            }
            if m.sequence.alphabet() != Alphabet::Dna || m.sequence.is_empty() {
                return Err(bad("selected references must contain DNA"));
            }
            bases = bases.checked_add(m.sequence.len()).ok_or(Error::TooLarge)?;
            if bases > 8 * 1024 * 1024 {
                return Err(Error::TooLarge);
            }
            for p in self.intended.iter().filter(|p| p.reference_id == r.id) {
                let f = self
                    .collection
                    .oligos
                    .iter()
                    .find(|o| o.id == p.forward_id)
                    .unwrap();
                let rev = self
                    .collection
                    .oligos
                    .iter()
                    .find(|o| o.id == p.reverse_id)
                    .unwrap();
                if p.template_start >= m.sequence.len()
                    || p.template_length > m.sequence.len()
                    || p.template_length
                        < f.ordered.len() - f.declared_tail_length + rev.ordered.len()
                            - rev.declared_tail_length
                    || p.template_start.checked_add(p.template_length).is_none()
                    || (m.topology == collagene_model::Topology::Linear
                        && p.template_start + p.template_length > m.sequence.len())
                {
                    return Err(bad(
                        "intended target must be an actual nonoverlapping one-turn interval",
                    ));
                }
            }
        }
        Ok(())
    }
}
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub enum State {
    Unsearched,
    Complete,
    LimitedWork,
    LimitedOutput,
    Unsupported(String),
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Single {
    pub oligo_index: usize,
    pub state: State,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub analysis: Option<PrimerAnalysis>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Interaction {
    pub a: usize,
    pub b: usize,
    pub state: State,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub screen: Option<ComplementarityReport>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReferenceReview {
    pub reference_index: usize,
    pub name: String,
    pub name_complete: bool,
    pub state: State,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub binding: Option<collection_binding::Report>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Scan {
    pub reference_index: usize,
    pub a: usize,
    pub b: usize,
    pub state: State,
    pub found: usize,
    pub retained: usize,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AmpliconRole {
    pub scan_index: usize,
    pub forward_index: usize,
    pub reverse_index: usize,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,usize,128>")]
    pub intended_indices: Vec<usize>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Amplicon {
    /// Complete occurrence-role witnesses for this single deduplicated native product.
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,AmpliconRole,16384>")]
    pub roles: Vec<AmpliconRole>,
    pub reference_index: usize,
    pub forward_start: usize,
    pub reverse_start: usize,
    pub template_length: usize,
    pub crosses_origin: bool,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,usize,128>")]
    pub intended_indices: Vec<usize>,
    pub sequence: collagene_model::Sequence,
}
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Usage {
    /// Conservative reservations for run screens and thermodynamic overlays, not measured MFE work.
    pub advisory_reserved_work: usize,
    pub matching_actual: u64,
    /// Native PCR charge; a failed reservation consumes its remaining grant.
    pub exact_pcr_work_charge: usize,
    pub reference_energy_work_charge: usize,
    pub total_work_charge: usize,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub engine: String,
    pub context_revision: String,
    pub workspace_fingerprint: String,
    pub request: Request,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Single,MAX_OLIGOS>")]
    pub singles: Vec<Single>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_,Interaction,MAX_INTERACTIONS>"
    )]
    pub interactions: Vec<Interaction>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_,ReferenceReview,MAX_REFERENCES>"
    )]
    pub references: Vec<ReferenceReview>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Scan,MAX_SCANS>")]
    pub scans: Vec<Scan>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Amplicon,4096>")]
    pub amplicons: Vec<Amplicon>,
    pub usage: Usage,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub structures: Option<super::energy::StructureReview>,
    pub complete: bool,
    pub scope: String,
    pub report_revision: String,
}
impl Report {
    pub(super) fn content_revision(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine,
            &self.context_revision,
            &self.workspace_fingerprint,
            &self.request,
            &self.singles,
            &self.interactions,
            &self.references,
            &self.scans,
            &self.amplicons,
            &self.usage,
            &self.structures,
            self.complete,
            &self.scope,
        ))
    }
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.request.validate()?;
        bounded_json::preflight(self, self.request.limits.max_report_bytes)?;
        let n = self.request.collection.oligos.len();
        if self.scope != SCOPE
            || self.engine != ENGINE
            || self.context_revision != expected
            || expected.len() != 64
            || self.workspace_fingerprint.len() != 64
            || self.report_revision != self.content_revision()?
            || self.singles.len() != n
            || self.interactions.len() != n * (n + 1) / 2
            || self.references.len() != self.request.references.len()
            || self.scans.len() != self.references.len() * self.interactions.len()
            || self.amplicons.len() > self.request.limits.max_products
            || Some(self.usage.total_work_charge)
                != usize::try_from(self.usage.matching_actual)
                    .ok()
                    .and_then(|v| v.checked_add(self.usage.advisory_reserved_work))
                    .and_then(|v| v.checked_add(self.usage.exact_pcr_work_charge))
                    .and_then(|v| v.checked_add(self.usage.reference_energy_work_charge))
            || self.usage.total_work_charge > self.request.limits.max_work
        {
            return Err(bad("report context, roster, work or checksum differs"));
        }
        match (&self.request.structures, &self.structures) {
            (None, None) if self.usage.reference_energy_work_charge == 0 => {}
            (Some(_), Some(review)) => {
                review.validate(&self.request)?;
                let work =
                    usize::try_from(review.usage.work_charge).map_err(|_| Error::TooLarge)?;
                if work != self.usage.reference_energy_work_charge
                    || review.effective_limits.max_work
                        > (self.request.limits.max_work - (self.usage.total_work_charge - work))
                            as u64
                {
                    return Err(bad("reference energy work differs"));
                }
            }
            _ => return Err(bad("reference energy opt-in/presence differs")),
        }
        for state in self
            .singles
            .iter()
            .map(|r| &r.state)
            .chain(self.interactions.iter().map(|r| &r.state))
            .chain(self.references.iter().map(|r| &r.state))
            .chain(self.scans.iter().map(|r| &r.state))
        {
            if let State::Unsupported(reason) = state {
                if reason.len() > 800 {
                    return Err(bad("status exceeds display bound"));
                }
            }
        }
        for (i, s) in self.singles.iter().enumerate() {
            if i != s.oligo_index || (s.state == State::Complete) != s.analysis.is_some() {
                return Err(bad("single assessment status differs"));
            }
        }
        for (index, row) in self.interactions.iter().enumerate() {
            let expected_a = (0..n)
                .find(|a| index < (a + 1) * (2 * n - a) / 2)
                .ok_or_else(|| bad("interaction order differs"))?;
            let offset = expected_a * (2 * n - expected_a + 1) / 2;
            if row.a != expected_a
                || row.b != expected_a + index - offset
                || row.a > row.b
                || row.b >= n
                || (row.state == State::Complete) != row.screen.is_some()
            {
                return Err(bad("interaction roster/status differs"));
            }
        }
        for (i, r) in self.references.iter().enumerate() {
            if r.reference_index != i || r.name.len() > 1024 {
                return Err(bad("reference roster differs"));
            }
            if r.state == State::Complete && r.binding.is_none() {
                return Err(bad("complete reference lacks binding assessment"));
            }
            if let Some(b) = &r.binding {
                b.validate_binding(&b.context_revision)?;
                let complete = b
                    .search
                    .oligos
                    .iter()
                    .all(|o| o.status == collagene_oligo_binding::Status::Complete);
                if (r.state == State::Complete) != complete {
                    return Err(bad("reference completion differs"));
                }
            }
        }
        let mut retained = vec![0usize; self.scans.len()];
        for amplicon in &self.amplicons {
            let indices: BTreeSet<_> = amplicon.roles.iter().map(|role| role.scan_index).collect();
            for index in indices {
                let count = retained
                    .get_mut(index)
                    .ok_or_else(|| bad("product scan missing"))?;
                *count += 1;
            }
        }
        for (index, s) in self.scans.iter().enumerate() {
            let interaction = &self.interactions[index % self.interactions.len()];
            if s.reference_index != index / self.interactions.len()
                || s.a != interaction.a
                || s.b != interaction.b
                || s.reference_index >= self.references.len()
                || s.a > s.b
                || s.b >= n
                || s.retained > s.found
                || s.retained != retained[index]
                || (matches!(
                    s.state,
                    State::Unsearched | State::LimitedWork | State::Unsupported(_)
                ) && s.found != 0)
                || (s.state == State::Complete && s.found != s.retained)
            {
                return Err(bad("amplicon scan status differs"));
            }
        }
        for a in &self.amplicons {
            if a.roles.is_empty() || a.roles.len() > 16384 {
                return Err(bad("product role witness differs"));
            }
            if a.reference_index >= self.references.len() {
                return Err(bad("product reference missing"));
            }
            if a.roles.iter().any(|r| {
                let Some(scan) = self.scans.get(r.scan_index) else {
                    return true;
                };
                scan.reference_index != a.reference_index
                    || r.forward_index >= n
                    || r.reverse_index >= n
                    || ![scan.a, scan.b].contains(&r.forward_index)
                    || ![scan.a, scan.b].contains(&r.reverse_index)
            }) || a.template_length == 0
                || a.sequence.len() > collagene_model::MAX_SEQUENCE_LEN
                || !a
                    .sequence
                    .as_str()
                    .bytes()
                    .all(|b| b"ACGTRYSWKMBDHVN".contains(&b))
                || a.intended_indices
                    .iter()
                    .any(|i| *i >= self.request.intended.len())
            {
                return Err(bad("product roster/sequence differs"));
            }
        }
        let complete = self.singles.iter().all(|r| r.state == State::Complete)
            && self.interactions.iter().all(|r| r.state == State::Complete)
            && self.references.iter().all(|r| r.state == State::Complete)
            && self.scans.iter().all(|r| r.state == State::Complete)
            && self.structures.as_ref().is_none_or(|s| s.search_complete());
        if self.complete != complete {
            return Err(bad("completeness differs"));
        }
        Ok(())
    }
    pub fn validate_request(&self, workspace: &Workspace, request: &Request) -> Result<(), Error> {
        self.validate_binding(&super::revision(workspace, request)?)?;
        if bounded_json::hash(&self.request)? != bounded_json::hash(request)? {
            return Err(bad("request differs"));
        }
        for row in &self.references {
            let source = run::resolve(workspace, &request.references[row.reference_index].event)?;
            if let Some(binding) = &row.binding {
                if binding.source_revision != source.revision()
                    || binding.conditions != request.conditions
                {
                    return Err(bad("binding source or conditions differ"));
                }
                binding.search.validate_binding(
                    &source.sequence,
                    source.topology,
                    &request.collection,
                    &request.binding_options,
                )?;
            }
        }
        for a in &self.amplicons {
            let reference_index = a.reference_index;
            let source = run::resolve(workspace, &request.references[reference_index].event)?;
            let n = source.sequence.len();
            let f = &request.collection.oligos[a.roles[0].forward_index];
            let r = &request.collection.oligos[a.roles[0].reverse_index];
            let mut role_ids = BTreeSet::new();
            let mut intended_union = BTreeSet::new();
            for role in &a.roles {
                let scan = &self.scans[role.scan_index];
                if ![scan.a, scan.b].contains(&role.forward_index)
                    || ![scan.a, scan.b].contains(&role.reverse_index)
                    || !role_ids.insert((role.forward_index, role.reverse_index))
                {
                    return Err(bad("role occurrence differs"));
                }
                let rf = &request.collection.oligos[role.forward_index];
                let rr = &request.collection.oligos[role.reverse_index];
                if rf.declared_tail_length != f.declared_tail_length
                    || rr.declared_tail_length != r.declared_tail_length
                    || rf.ordered.as_str().as_bytes()[..rf.declared_tail_length]
                        != f.ordered.as_str().as_bytes()[..f.declared_tail_length]
                    || rr.ordered.as_str().as_bytes()[..rr.declared_tail_length]
                        != r.ordered.as_str().as_bytes()[..r.declared_tail_length]
                {
                    return Err(bad("deduplicated role tails differ"));
                }
                let fl = rf.ordered.len() - rf.declared_tail_length;
                let rl = rr.ordered.len() - rr.declared_tail_length;
                if a.forward_start >= n
                    || a.reverse_start >= n
                    || a.template_length < fl + rl
                    || a.template_length > n
                {
                    return Err(bad("role binding extent differs"));
                }
                for offset in 0..fl {
                    if rf.ordered.as_str().as_bytes()[rf.declared_tail_length + offset]
                        != source.sequence.as_str().as_bytes()[(a.forward_start + offset) % n]
                    {
                        return Err(bad("role forward binding differs"));
                    }
                }
                for offset in 0..rl {
                    if collagene_model::complement(
                        rr.ordered.as_str().as_bytes()[rr.ordered.len() - 1 - offset],
                        Alphabet::Dna,
                    ) != source.sequence.as_str().as_bytes()[(a.reverse_start + offset) % n]
                    {
                        return Err(bad("role reverse binding differs"));
                    }
                }
                let expected: Vec<_> = request
                    .intended
                    .iter()
                    .enumerate()
                    .filter_map(|(i, t)| {
                        (t.reference_id == request.references[reference_index].id
                            && t.forward_id == rf.id
                            && t.reverse_id == rr.id
                            && t.template_start == a.forward_start
                            && t.template_length == a.template_length)
                            .then_some(i)
                    })
                    .collect();
                if role.intended_indices != expected {
                    return Err(bad("role intent differs"));
                }
                intended_union.extend(expected);
            }
            if a.intended_indices != intended_union.into_iter().collect::<Vec<_>>() {
                return Err(bad("product intent union differs"));
            }
            let forward_len = f.ordered.len() - f.declared_tail_length;
            let reverse_len = r.ordered.len() - r.declared_tail_length;
            let end = a
                .forward_start
                .checked_add(a.template_length)
                .ok_or(Error::TooLarge)?;
            if a.forward_start >= n
                || a.reverse_start >= n
                || a.template_length > n
                || a.template_length < forward_len + reverse_len
                || (source.topology == collagene_model::Topology::Linear && end > n)
                || a.reverse_start != (end - reverse_len) % n
                || a.crosses_origin != (end > n)
                || a.sequence.len()
                    != f.declared_tail_length + a.template_length + r.declared_tail_length
            {
                return Err(bad("amplicon geometry differs"));
            }
            let bytes = a.sequence.as_str().as_bytes();
            let source_bytes = source.sequence.as_str().as_bytes();
            if bytes[..f.declared_tail_length]
                != f.ordered.as_str().as_bytes()[..f.declared_tail_length]
            {
                return Err(bad("forward tail differs"));
            }
            for offset in 0..a.template_length {
                if bytes[f.declared_tail_length + offset]
                    != source_bytes[(a.forward_start + offset) % n]
                {
                    return Err(bad("amplicon source calls differ"));
                }
            }
            for offset in 0..r.declared_tail_length {
                let original = r.ordered.as_str().as_bytes()[r.declared_tail_length - 1 - offset];
                let complement = collagene_model::complement(original, Alphabet::Dna);
                if bytes[f.declared_tail_length + a.template_length + offset] != complement {
                    return Err(bad("reverse tail differs"));
                }
            }
        }
        Ok(())
    }
    /// Documentary sequence export only; never physical material or PCR success.
    pub fn amplicon_fasta(&self, index: usize) -> Result<String, Error> {
        self.validate_binding(&self.context_revision)?;
        let a = self
            .amplicons
            .get(index)
            .ok_or_else(|| bad("amplicon unavailable"))?;
        Ok(format!(
            ">pool-prediction-{} {}\n{}\n",
            index + 1,
            if a.intended_indices.is_empty() {
                "not in declared intended roster"
            } else {
                "matches declared intended interval"
            },
            a.sequence.as_str()
        ))
    }
}
