//! Bounded, nonrecursive enumeration of the unbranched pair-path recurrence.
//! Every completed state is energy-evaluated, including its actual symmetry;
//! no single labeled minimum is post-corrected as a substitute for this search.
use super::{
    Budget, EndState, Evaluation, Missing, MissingKind, Pair, Request, Structure, Usage,
    evaluation::{self},
    model::{ENGINE, SCOPE, bad},
};
use crate::encoding::bounded_json;
use collagene_model::Error;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Counts {
    pub recurrence_states: usize,
    pub considered_transitions: usize,
    pub evaluated_known: usize,
    pub evaluated_unknown: usize,
    pub filtered_objective: usize,
    pub exchange_duplicates: usize,
    /// Prefixes containing an unsupported GT contact cannot acquire a complete
    /// energy by extension. Their unknown coverage is retained before pruning.
    pub pruned_unknown_prefixes: usize,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub engine: String,
    pub context_revision: String,
    pub parameter_revision: String,
    pub request: Request,
    pub usage_before: Usage,
    pub usage_after: Usage,
    pub counts: Counts,
    /// Exhaustion of evaluable unbranched recurrence; never overall physical MFE.
    pub search_complete: bool,
    pub parameter_coverage_complete: bool,
    pub trace_retention_complete: bool,
    pub best_trace_retained: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub best_evaluated_energy_microkcal_per_mol: Option<i64>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Evaluation,100>")]
    pub retained: Vec<Evaluation>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Missing,32>")]
    pub missing_examples: Vec<Missing>,
    pub scope: String,
    pub report_revision: String,
}
impl Report {
    fn seal(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine,
            &self.context_revision,
            &self.parameter_revision,
            &self.request,
            self.usage_before,
            self.usage_after,
            &self.counts,
            self.search_complete,
            self.parameter_coverage_complete,
            self.trace_retention_complete,
            self.best_trace_retained,
            self.best_evaluated_energy_microkcal_per_mol,
            &self.retained,
            &self.missing_examples,
            &self.scope,
        ))
    }
    /// Bounded documentary integrity only. Fresh search establishes scientific claims.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.request.validate()?;
        bounded_json::preflight(self, 8 * 1024 * 1024)?;
        let limits = self.request.limits;
        if self.engine != ENGINE
            || self.scope != SCOPE
            || self.context_revision != expected
            || expected != self.request.revision()?
            || self.parameter_revision != self.request.profile.revision()?
            || self.report_revision != self.seal()?
            || self.retained.len() > self.request.options.max_retained_structures
            || self.missing_examples.len() > 32
            || self.usage_after.work_charge > limits.max_work
            || self.usage_after.evaluations > limits.max_evaluations
            || self.usage_after.trace_bytes > limits.max_trace_bytes
            || self.usage_after.peak_live_payload_bytes > limits.max_live_payload_bytes
            || self.usage_before.work_charge > self.usage_after.work_charge
            || self.usage_before.evaluations > self.usage_after.evaluations
            || self.usage_before.trace_bytes > self.usage_after.trace_bytes
            || self.usage_before.refusals > self.usage_after.refusals
            || self.usage_before.peak_live_payload_bytes > self.usage_after.peak_live_payload_bytes
            || self.best_evaluated_energy_microkcal_per_mol.is_some()
                != (self.counts.evaluated_known > 0)
            || self.parameter_coverage_complete
                != (self.search_complete
                    && self.counts.evaluated_unknown == 0
                    && self.counts.pruned_unknown_prefixes == 0)
        {
            return Err(bad("report bounds, context or completion differs"));
        }
        if self
            .counts
            .evaluated_known
            .checked_add(self.counts.evaluated_unknown)
            .is_none_or(|n| n > self.usage_after.evaluations - self.usage_before.evaluations)
        {
            return Err(bad("evaluation counters differ"));
        }
        for missing in &self.missing_examples {
            if missing.key.len() > 32
                || missing.outer.a >= self.request.strands[0].ordered.len()
                || missing.outer.b
                    >= self.request.strands[self.request.mode.bottom()]
                        .ordered
                        .len()
                || !self.request.pair_geometry(missing.outer)
            {
                return Err(bad("missing parameter example coordinates differ"));
            }
        }
        for value in &self.retained {
            value.validate(&self.request)?;
            if !value.objective_satisfied || value.energy_microkcal_per_mol.is_none() {
                return Err(bad("retained state is not an evaluated objective"));
            }
            if self
                .best_evaluated_energy_microkcal_per_mol
                .is_none_or(|g| value.energy_microkcal_per_mol.unwrap() < g)
            {
                return Err(bad("best energy contradicts trace"));
            }
        }
        let retained = self
            .retained
            .iter()
            .any(|v| v.energy_microkcal_per_mol == self.best_evaluated_energy_microkcal_per_mol);
        if self.best_trace_retained != retained {
            return Err(bad("best trace retention differs"));
        }
        Ok(())
    }
    pub fn validate_request(&self, request: &Request) -> Result<(), Error> {
        self.validate_binding(&request.revision()?)?;
        if bounded_json::hash(&self.request)? != bounded_json::hash(request)? {
            return Err(bad("request differs"));
        }
        Ok(())
    }
}
struct Frame {
    emitted: bool,
    gap_a: usize,
    gap_b: usize,
}
const ENDS: [EndState; 4] = [
    EndState::Bare,
    EndState::TopDangle,
    EndState::BottomDangle,
    EndState::TerminalMismatch,
];
struct Search<'a> {
    request: &'a Request,
    budget: &'a mut Budget,
    report: Report,
}
impl Search<'_> {
    fn record(&mut self, value: Evaluation) -> Result<(), Error> {
        if value.energy_microkcal_per_mol.is_none() {
            self.report.counts.evaluated_unknown += 1;
            for missing in value.missing {
                if self.report.missing_examples.len() == 32 {
                    self.report.trace_retention_complete = false;
                    break;
                }
                if self
                    .report
                    .missing_examples
                    .iter()
                    .any(|m| m.kind == missing.kind && m.key == missing.key)
                {
                    continue;
                }
                let bytes = bounded_json::size(&missing, 2048)?
                    .max(std::mem::size_of::<Missing>() + missing.key.capacity());
                if self.budget.trace(bytes) {
                    self.report.missing_examples.push(missing)
                } else {
                    self.report.trace_retention_complete = false;
                    break;
                }
            }
            return Ok(());
        }
        self.report.counts.evaluated_known += 1;
        let energy = value
            .energy_microkcal_per_mol
            .ok_or_else(|| bad("known total missing"))?;
        self.report.best_evaluated_energy_microkcal_per_mol = Some(
            self.report
                .best_evaluated_energy_microkcal_per_mol
                .map_or(energy, |g| g.min(energy)),
        );
        let maximum = self.request.options.max_retained_structures;
        // Admit every coordinate comparison and roster shift before retention.
        if !self
            .budget
            .work((self.report.retained.len() + 1) * (value.structure.pairs.len() + 2))
        {
            return Err(Error::TooLarge);
        }
        if maximum == 0 {
            self.report.trace_retention_complete = false;
            return Ok(());
        }
        if self.report.retained.len() == maximum {
            self.report.trace_retention_complete = false;
            let last = self
                .report
                .retained
                .last()
                .ok_or_else(|| bad("retention roster empty"))?;
            if (last.energy_microkcal_per_mol, &last.structure)
                <= (value.energy_microkcal_per_mol, &value.structure)
            {
                return Ok(());
            }
        }
        let bytes = bounded_json::size(&value, 1024 * 1024)?.max(value.payload_bytes());
        if !self.budget.trace(bytes) {
            self.report.trace_retention_complete = false;
            return Ok(());
        }
        let position = self
            .report
            .retained
            .iter()
            .position(|old| {
                (old.energy_microkcal_per_mol, &old.structure)
                    > (value.energy_microkcal_per_mol, &value.structure)
            })
            .unwrap_or(self.report.retained.len());
        self.report.retained.insert(position, value);
        if self.report.retained.len() > maximum {
            self.report.retained.pop();
        }
        Ok(())
    }
    fn emit(&mut self, path: &[Pair]) -> Result<(), Error> {
        let r = self.request;
        if !self.budget.work(path.len() * 6 + 4) {
            return Err(Error::TooLarge);
        }
        if !r.objective(path) {
            self.report.counts.filtered_objective += 1;
            return Ok(());
        }
        let first = path[0];
        let last = *path.last().ok_or_else(|| bad("empty recurrence"))?;
        if r.mode.bottom() == 0
            && (last.b - last.a - 1 < 3 || last.b - last.a - 1 > r.options.max_loop_unpaired)
        {
            return Ok(());
        }
        for outer in ENDS {
            if !self.budget.work(1) {
                return Err(Error::TooLarge);
            }
            if !outer.available(r, first, true) {
                continue;
            }
            for inner in ENDS {
                if r.mode.bottom() == 0 && inner != EndState::Bare {
                    continue;
                }
                if r.mode.bottom() != 0 && !inner.available(r, last, false) {
                    continue;
                }
                let bytes = path.len() * std::mem::size_of::<Pair>();
                if !self.budget.work(path.len()) || !self.budget.enter(bytes) {
                    return Err(Error::TooLarge);
                }
                let structure = Structure {
                    pairs: path.to_vec(),
                    outer_end: outer,
                    inner_end: inner,
                };
                let result = (|| {
                    if r.same_species() {
                        if !self.budget.work(path.len() * 4 + 1) {
                            return Err(Error::TooLarge);
                        }
                        let exchanged = Structure {
                            pairs: structure
                                .pairs
                                .iter()
                                .rev()
                                .map(|p| Pair { a: p.b, b: p.a })
                                .collect(),
                            outer_end: inner.exchanged(),
                            inner_end: outer.exchanged(),
                        };
                        if r.objective(&exchanged.pairs) && exchanged < structure {
                            self.report.counts.exchange_duplicates += 1;
                            return Ok(None);
                        }
                    }
                    evaluation::evaluate_bound(
                        r,
                        &structure,
                        &self.report.context_revision,
                        self.budget,
                    )
                    .map(Some)
                })();
                self.budget.leave(bytes);
                if let Some(value) = result? {
                    self.record(value)?
                }
            }
        }
        Ok(())
    }
    fn walk(&mut self, outer: Pair) -> Result<(), Error> {
        let mut path = Vec::with_capacity(200);
        let mut frames = Vec::with_capacity(200);
        path.push(outer);
        frames.push(Frame {
            emitted: false,
            gap_a: 0,
            gap_b: 0,
        });
        while !frames.is_empty() {
            if !self.budget.work(1) {
                return Err(Error::TooLarge);
            }
            let index = frames.len() - 1;
            if !frames[index].emitted {
                frames[index].emitted = true;
                self.report.counts.recurrence_states += 1;
                self.emit(&path)?;
                if path.iter().any(|p| !self.request.canonical(*p)) {
                    // Every extension retains this unavailable contact. It cannot
                    // yield a known energy; unknown coverage was retained above.
                    self.report.counts.pruned_unknown_prefixes += 1;
                    if !self
                        .report
                        .missing_examples
                        .iter()
                        .any(|m| m.kind == MissingKind::GtStackOrClosure)
                        && self.report.missing_examples.len() < 32
                    {
                        let missing = Missing {
                            kind: MissingKind::GtStackOrClosure,
                            outer: *path
                                .iter()
                                .find(|p| !self.request.canonical(**p))
                                .ok_or_else(|| bad("unknown prefix missing contact"))?,
                            key: "GT paired contact".into(),
                        };
                        if self.budget.trace(
                            bounded_json::size(&missing, 2048)?
                                .max(std::mem::size_of::<Missing>() + missing.key.capacity()),
                        ) {
                            self.report.missing_examples.push(missing)
                        } else {
                            self.report.trace_retention_complete = false
                        }
                    }
                    frames.pop();
                    path.pop();
                    continue;
                }
            }
            let frame = &mut frames[index];
            let limit = self.request.options.max_loop_unpaired;
            if frame.gap_a > limit {
                frames.pop();
                path.pop();
                continue;
            }
            let a = frame.gap_a;
            let b = frame.gap_b;
            frame.gap_b += 1;
            if frame.gap_a + frame.gap_b > limit {
                frame.gap_a += 1;
                frame.gap_b = 0;
            }
            self.report.counts.considered_transitions += 1;
            if !self.budget.work(1) {
                return Err(Error::TooLarge);
            }
            let current = *path.last().ok_or_else(|| bad("empty recurrence path"))?;
            let Some(next_b) = current.b.checked_sub(1 + b) else {
                continue;
            };
            let next = Pair {
                a: current.a + 1 + a,
                b: next_b,
            };
            let r = self.request;
            if next.a >= r.strands[0].ordered.len()
                || next.b >= r.strands[r.mode.bottom()].ordered.len()
                || (r.mode.bottom() == 0 && (next.b < next.a || next.b - next.a < 4))
                || !r.pair_geometry(next)
            {
                continue;
            }
            if path.len() == 200 {
                return Err(Error::TooLarge);
            }
            path.push(next);
            frames.push(Frame {
                emitted: false,
                gap_a: 0,
                gap_b: 0,
            });
        }
        Ok(())
    }
}
/// Reuse ONE caller-owned budget across all single/pair/pool interactions.
/// This is explicit bounded recurrence enumeration, not contiguous scoring or
/// an uncharged exponential enumerator disguised as an O(n²) dynamic program.
pub fn search(request: &Request, budget: &mut Budget) -> Result<Report, Error> {
    request.validate()?;
    if budget.limits() != request.limits {
        return Err(bad("shared budget limits differ"));
    }
    let before = budget.used();
    let context = request.revision()?;
    let encoded_header = bounded_json::size(request, 8192)? + 4096;
    let owned_header = request.cloned_payload_bytes()
        + std::mem::size_of::<Report>()
        + (request.options.max_retained_structures + 1) * std::mem::size_of::<Evaluation>()
        + 32 * std::mem::size_of::<Missing>()
        + SCOPE.len()
        + 256;
    let header = encoded_header.max(owned_header);
    if !budget.trace(header) {
        return Err(Error::TooLarge);
    }
    // Nonrecursive traversal, two 200-element vectors, one temporary exchanged
    // pair list, plus separately admitted evaluation buffers. Retained traces
    // have their own cumulative byte ledger and are never credited/reset.
    let live = 200 * (2 * std::mem::size_of::<Pair>() + std::mem::size_of::<Frame>());
    let admitted = budget.enter(live);
    let mut s = Search {
        request,
        budget,
        report: Report {
            engine: ENGINE.into(),
            context_revision: context,
            parameter_revision: request.profile.revision()?,
            request: request.clone(),
            usage_before: before,
            usage_after: before,
            counts: Counts::default(),
            search_complete: admitted,
            parameter_coverage_complete: false,
            trace_retention_complete: true,
            best_trace_retained: false,
            best_evaluated_energy_microkcal_per_mol: None,
            retained: Vec::with_capacity(request.options.max_retained_structures + 1),
            missing_examples: Vec::with_capacity(32),
            scope: SCOPE.into(),
            report_revision: String::new(),
        },
    };
    if admitted {
        let result = (|| {
            for a in 0..request.strands[0].ordered.len() {
                for b in 0..request.strands[request.mode.bottom()].ordered.len() {
                    if !s.budget.work(1) {
                        return Err(Error::TooLarge);
                    }
                    if request.mode.bottom() == 0 && (b < a || b - a < 4) {
                        continue;
                    }
                    let pair = Pair { a, b };
                    if request.pair_geometry(pair) {
                        s.walk(pair)?
                    }
                }
            }
            Ok(())
        })();
        s.budget.leave(live);
        match result {
            Ok(()) => {}
            Err(Error::TooLarge) => s.report.search_complete = false,
            Err(error) => return Err(error),
        }
    }
    s.report.usage_after = s.budget.used();
    s.report.parameter_coverage_complete = s.report.search_complete
        && s.report.counts.evaluated_unknown == 0
        && s.report.counts.pruned_unknown_prefixes == 0;
    s.report.best_trace_retained =
        s.report.retained.iter().any(|v| {
            v.energy_microkcal_per_mol == s.report.best_evaluated_energy_microkcal_per_mol
        });
    s.report.report_revision = s.report.seal()?;
    bounded_json::preflight(&s.report, 8 * 1024 * 1024)?;
    Ok(s.report)
}
