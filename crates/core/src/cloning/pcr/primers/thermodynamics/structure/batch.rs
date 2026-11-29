//! The same energy requests, one monotonic budget, an explicit complete row roster.
use super::{
    Budget, Limits, Report, Request, Usage,
    model::{ENGINE, SCOPE, bad},
    search,
};
use crate::encoding::bounded_json;
use collagene_model::Error;
use serde::{Deserialize, Serialize};
pub const MAX_REQUESTS: usize = 8384;
pub const MAX_BATCH_BYTES: usize = 16 * 1024 * 1024;
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct BatchRequest {
    /// The same current request representation; every row has identical GLOBAL
    /// limits. Repeated strand occurrences retain each row's exact source context.
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Request,MAX_REQUESTS>")]
    pub requests: Vec<Request>,
}
impl BatchRequest {
    pub fn validate(&self) -> Result<(), Error> {
        if self.requests.is_empty() || self.requests.len() > MAX_REQUESTS {
            return Err(Error::TooLarge);
        }
        bounded_json::preflight(self, MAX_BATCH_BYTES)?;
        let limits = self.requests[0].limits;
        for request in &self.requests {
            request.validate()?;
            if request.limits != limits {
                return Err(bad("batch rows must declare the same global limits"));
            }
        }
        Ok(())
    }
    /// Complete status-roster reservation shared with enclosing bounded owners.
    pub(crate) fn roster_charges(count: usize) -> Result<(usize, usize), Error> {
        if count == 0 || count > MAX_REQUESTS {
            return Err(Error::TooLarge);
        }
        let live = count
            .checked_mul(std::mem::size_of::<Row>())
            .ok_or(Error::TooLarge)?;
        let trace = count
            .checked_mul(256)
            .and_then(|n| n.checked_add(8192))
            .ok_or(Error::TooLarge)?
            .max(
                live.checked_add(count.checked_mul(64).ok_or(Error::TooLarge)?)
                    .and_then(|n| n.checked_add(8192))
                    .ok_or(Error::TooLarge)?,
            );
        Ok((trace, live))
    }
    pub fn limits(&self) -> Result<Limits, Error> {
        self.validate()?;
        Ok(self.requests[0].limits)
    }
    pub fn revision(&self) -> Result<String, Error> {
        self.validate()?;
        bounded_json::hash(&(ENGINE, "batch1", self.requests[0].profile.revision()?, self))
    }
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub enum RowState {
    Evaluated,
    Limited,
    NotEvaluatedLimit,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Row {
    pub request_index: usize,
    pub request_revision: String,
    pub state: RowState,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub report: Option<Report>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BatchReport {
    pub engine: String,
    pub context_revision: String,
    pub parameter_revision: String,
    pub limits: Limits,
    pub usage_before: Usage,
    pub usage_after: Usage,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Row,MAX_REQUESTS>")]
    pub rows: Vec<Row>,
    /// Every requested row searched its evaluable domain. Parameter coverage and
    /// trace retention remain separate facts in each native row report.
    pub search_complete: bool,
    pub scope: String,
    pub report_revision: String,
}
impl BatchReport {
    fn seal(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine,
            &self.context_revision,
            &self.parameter_revision,
            self.limits,
            self.usage_before,
            self.usage_after,
            &self.rows,
            self.search_complete,
            &self.scope,
        ))
    }
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.limits.validate()?;
        bounded_json::preflight(self, MAX_BATCH_BYTES)?;
        if self.engine != ENGINE
            || self.context_revision != expected
            || expected.len() != 64
            || self.parameter_revision != super::Profile::PrimaryDnaUnbranched37V1.revision()?
            || self.report_revision != self.seal()?
            || self.rows.is_empty()
            || self.rows.len() > MAX_REQUESTS
            || self.scope != SCOPE
            || self.usage_after.work_charge > self.limits.max_work
            || self.usage_after.evaluations > self.limits.max_evaluations
            || self.usage_after.trace_bytes > self.limits.max_trace_bytes
            || self.usage_after.peak_live_payload_bytes > self.limits.max_live_payload_bytes
        {
            return Err(bad("batch report context, quotas or integrity differs"));
        }
        let mut prior = self.usage_before;
        for (index, row) in self.rows.iter().enumerate() {
            if row.request_index != index || row.request_revision.len() != 64 {
                return Err(bad("batch row roster differs"));
            }
            match (&row.report, row.state) {
                (None, RowState::NotEvaluatedLimit) => {}
                (Some(report), state) if state != RowState::NotEvaluatedLimit => {
                    report.validate_binding(&row.request_revision)?;
                    if report.request.limits != self.limits
                        || report.usage_before.work_charge < prior.work_charge
                        || report.usage_before.evaluations < prior.evaluations
                        || report.usage_before.trace_bytes < prior.trace_bytes
                        || report.usage_before.refusals < prior.refusals
                        || report.usage_before.peak_live_payload_bytes
                            < prior.peak_live_payload_bytes
                        || (state == RowState::Evaluated) != report.search_complete
                    {
                        return Err(bad("batch row renewed its budget or changed limits"));
                    }
                    prior = report.usage_after;
                }
                _ => return Err(bad("batch state/report presence differs")),
            }
        }
        if self.usage_after.work_charge < prior.work_charge
            || self.usage_after.evaluations < prior.evaluations
            || self.usage_after.trace_bytes < prior.trace_bytes
            || self.usage_after.refusals < prior.refusals
            || self.usage_after.peak_live_payload_bytes < prior.peak_live_payload_bytes
            || self.search_complete != self.rows.iter().all(|r| r.state == RowState::Evaluated)
        {
            return Err(bad("batch completion differs"));
        }
        Ok(())
    }
    pub fn validate_request(&self, request: &BatchRequest) -> Result<(), Error> {
        self.validate_binding(&request.revision()?)?;
        if self.rows.len() != request.requests.len() || self.limits != request.requests[0].limits {
            return Err(bad("batch requested roster differs"));
        }
        for (row, expected) in self.rows.iter().zip(&request.requests) {
            if row.request_revision != expected.revision()? {
                return Err(bad("batch source, tails, objective or conditions differ"));
            }
        }
        Ok(())
    }
}
/// Fresh source-bound assessment of every explicit request. A failed reservation
/// never renews prior work. Later cheaper rows are still tried; no error text is
/// parsed to decide whether a scientific calculation happened.
pub fn assess(request: &BatchRequest, budget: &mut Budget) -> Result<BatchReport, Error> {
    request.validate()?;
    if budget.limits() != request.requests[0].limits {
        return Err(bad("batch budget limits differ"));
    }
    let before = budget.used();
    let context = request.revision()?;
    // Complete indexed state roster admission occurs BEFORE allocating/cloning.
    let (roster, row_payload) = BatchRequest::roster_charges(request.requests.len())?;
    if !budget.trace(roster) {
        return Err(Error::TooLarge);
    }
    if !budget.enter(row_payload) {
        return Err(Error::TooLarge);
    }
    let result = (|| {
        let mut rows = Vec::with_capacity(request.requests.len());
        for (index, row) in request.requests.iter().enumerate() {
            let revision = row.revision()?;
            let used = budget.used();
            if used.work_charge >= row.limits.max_work
                || used.evaluations >= row.limits.max_evaluations
                || used.trace_bytes >= row.limits.max_trace_bytes
            {
                rows.push(Row {
                    request_index: index,
                    request_revision: revision,
                    state: RowState::NotEvaluatedLimit,
                    report: None,
                });
                continue;
            }
            let result = search(row, budget);
            let (state, report) = match result {
                Ok(report) => (
                    if report.search_complete {
                        RowState::Evaluated
                    } else {
                        RowState::Limited
                    },
                    Some(report),
                ),
                Err(Error::TooLarge) => (RowState::NotEvaluatedLimit, None),
                Err(error) => return Err(error),
            };
            rows.push(Row {
                request_index: index,
                request_revision: revision,
                state,
                report,
            });
        }
        let mut result = BatchReport {
            engine: ENGINE.into(),
            context_revision: context,
            parameter_revision: request.requests[0].profile.revision()?,
            limits: budget.limits(),
            usage_before: before,
            usage_after: budget.used(),
            search_complete: rows.iter().all(|r| r.state == RowState::Evaluated),
            rows,
            scope: SCOPE.into(),
            report_revision: String::new(),
        };
        result.report_revision = result.seal()?;
        bounded_json::preflight(&result, MAX_BATCH_BYTES)?;
        Ok(result)
    })();
    budget.leave(row_payload);
    result
}
