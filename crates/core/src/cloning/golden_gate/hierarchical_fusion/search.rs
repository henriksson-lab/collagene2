//! Joint domain traversal. The callback is the current source-bound placement
//! compiler plus existing native verifier; only verified candidates may enter
//! retention. This owner never executes molecular operations itself.
use super::{Candidate, Limits, MAX_VARIABLES};
use collagene_model::Error;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Stop {
    StateLimit,
    GeometryWork,
    ScoringWork,
    NativeWork,
    EvaluationLimit,
    CaptureWork,
    ReportBytes,
}
#[derive(Default, Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Counters {
    pub states: usize,
    pub geometry_work: usize,
    pub scoring_work: usize,
    pub feasible: usize,
    pub verified: usize,
    pub rejected: usize,
    pub unresolved: usize,
}
/// Work is admitted monotonically before the native callback does each action.
/// The native PCR/cleavage ledgers remain separate actual-work owners.
pub(crate) struct Work {
    limits: Limits,
    pub counters: Counters,
    pub stop: Option<Stop>,
}
impl Work {
    pub fn new(limits: &Limits) -> Result<Self, Error> {
        limits.validate()?;
        Ok(Self {
            limits: limits.clone(),
            counters: Counters::default(),
            stop: None,
        })
    }
    pub fn geometry_remaining(&self) -> usize {
        self.limits.max_search_work - self.counters.geometry_work
    }
    pub fn geometry(&mut self, amount: usize) -> bool {
        let remaining = self.limits.max_search_work - self.counters.geometry_work;
        if amount > remaining {
            self.stop = Some(Stop::GeometryWork);
            return false;
        }
        self.counters.geometry_work += amount;
        true
    }
    pub fn scoring(&mut self, amount: usize) -> bool {
        let remaining = self.limits.max_scoring_work - self.counters.scoring_work;
        if amount > remaining {
            self.stop = Some(Stop::ScoringWork);
            return false;
        }
        self.counters.scoring_work += amount;
        true
    }
}
pub(crate) enum Assessed {
    /// Invalid placement geometry is not a failed native experiment.
    Infeasible,
    NativeRejected,
    Unresolved,
    /// Constructed only after the canonical edited plan's fresh verification.
    Eligible(Candidate),
}
pub(crate) struct ResultSet {
    pub retained: Vec<Candidate>,
    pub counters: Counters,
    pub stop: Option<Stop>,
    pub domain_complete: bool,
    pub eligibility_complete: bool,
    pub known_objective_complete: bool,
}
fn advance(indices: &mut [usize], domains: &[Vec<i32>]) -> bool {
    for index in (0..indices.len()).rev() {
        if indices[index] + 1 < domains[index].len() {
            indices[index] += 1;
            return true;
        }
        indices[index] = 0;
    }
    false
}
pub(crate) fn search(
    domains: &[Vec<i32>],
    limits: &Limits,
    initial_geometry_work: usize,
    mut assess: impl FnMut(&[i32], &mut Work) -> Result<Assessed, Error>,
) -> Result<ResultSet, Error> {
    limits.validate()?;
    if domains.len() > MAX_VARIABLES
        || domains
            .iter()
            .any(|d| d.len() > 257 || d.iter().any(|v| v.unsigned_abs() > 128))
    {
        return Err(Error::TooLarge);
    }
    let mut work = Work::new(limits)?;
    if !work.geometry(initial_geometry_work) {
        return Err(Error::TooLarge);
    }
    let mut retained: Vec<Candidate> = Vec::new();
    let mut indices = vec![0; domains.len()];
    let mut complete = domains.iter().any(Vec::is_empty);
    while !complete {
        if work.counters.states == limits.max_states {
            work.stop = Some(Stop::StateLimit);
            break;
        }
        if !work.geometry(domains.len().max(1)) {
            break;
        }
        work.counters.states += 1;
        let assignment: Vec<_> = domains.iter().zip(&indices).map(|(d, i)| d[*i]).collect();
        match assess(&assignment, &mut work)? {
            Assessed::Infeasible => {}
            Assessed::NativeRejected => {
                work.counters.feasible += 1;
                work.counters.rejected += 1;
            }
            Assessed::Unresolved => {
                work.counters.feasible += 1;
                work.counters.unresolved += 1;
            }
            Assessed::Eligible(candidate) => {
                work.counters.feasible += 1;
                work.counters.verified += 1;
                if !candidate.objective.fully_known {
                    work.counters.unresolved += 1;
                }
                let allowance = limits.max_report_bytes.saturating_sub(4096);
                if crate::encoding::bounded_json::preflight(&candidate, allowance).is_err() {
                    work.stop = Some(Stop::ReportBytes);
                    break;
                }
                retained.push(candidate);
                retained.sort_by(|a, b| {
                    a.objective
                        .compare(&b.objective)
                        .then(a.selection.candidate_id.cmp(&b.selection.candidate_id))
                });
                retained.truncate(limits.max_candidates);
                // Retain the best prefix that fits, without truncating search.
                while crate::encoding::bounded_json::preflight(&retained, allowance).is_err() {
                    retained.pop();
                }
            }
        }
        let more = advance(&mut indices, domains);
        if work.stop.is_some() {
            complete = false;
            break;
        }
        if !more {
            complete = true;
        }
    }
    let eligibility_complete = complete && work.stop.is_none() && work.counters.unresolved == 0;
    Ok(ResultSet {
        known_objective_complete: eligibility_complete,
        eligibility_complete,
        domain_complete: complete,
        retained,
        counters: work.counters,
        stop: work.stop,
    })
}
