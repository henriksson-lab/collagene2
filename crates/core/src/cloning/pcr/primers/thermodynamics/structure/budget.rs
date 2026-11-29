use collagene_model::Error;
use serde::{Deserialize, Serialize};
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Limits {
    pub max_work: u64,
    pub max_live_payload_bytes: usize,
    pub max_trace_bytes: usize,
    pub max_evaluations: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_work: 8_000_000,
            max_live_payload_bytes: 16 * 1024 * 1024,
            max_trace_bytes: 2 * 1024 * 1024,
            max_evaluations: 50_000,
        }
    }
}
impl Limits {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_work > 64_000_000
            || self.max_live_payload_bytes > 64 * 1024 * 1024
            || self.max_trace_bytes > 8 * 1024 * 1024
            || self.max_evaluations > 1_000_000
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Usage {
    /// Conservative monotonic transition/lookup/copy admission units, not measured CPU instructions or elapsed time.
    pub work_charge: u64,
    pub evaluations: usize,
    pub trace_bytes: usize,
    pub peak_live_payload_bytes: usize,
    pub refusals: usize,
}
pub struct Budget {
    limits: Limits,
    usage: Usage,
    live: usize,
}
impl Budget {
    pub fn new(limits: Limits) -> Result<Self, Error> {
        limits.validate()?;
        Ok(Self {
            limits,
            usage: Usage::default(),
            live: 0,
        })
    }
    pub fn limits(&self) -> Limits {
        self.limits
    }
    pub fn used(&self) -> Usage {
        self.usage
    }
    /// Charge and lend one additional owned request payload without renewing
    /// work. The caller constructs it only after this admission, inside `f`.
    pub(crate) fn with_input_payload<T>(
        &mut self,
        bytes: usize,
        f: impl FnOnce(&mut Self) -> Result<T, Error>,
    ) -> Result<T, Error> {
        if !self.work(bytes) || !self.enter(bytes) {
            return Err(Error::TooLarge);
        }
        let result = f(self);
        self.leave(bytes);
        result
    }
    pub(super) fn work(&mut self, n: usize) -> bool {
        let Some(next) = self.usage.work_charge.checked_add(n as u64) else {
            self.usage.refusals += 1;
            return false;
        };
        if next > self.limits.max_work {
            self.usage.refusals += 1;
            return false;
        }
        self.usage.work_charge = next;
        true
    }
    pub(super) fn evaluation(&mut self) -> bool {
        if self.usage.evaluations >= self.limits.max_evaluations {
            self.usage.refusals += 1;
            return false;
        }
        self.usage.evaluations += 1;
        true
    }
    pub(super) fn trace(&mut self, n: usize) -> bool {
        if self
            .usage
            .trace_bytes
            .checked_add(n)
            .is_none_or(|v| v > self.limits.max_trace_bytes)
        {
            self.usage.refusals += 1;
            return false;
        }
        self.usage.trace_bytes += n;
        true
    }
    pub(super) fn enter(&mut self, n: usize) -> bool {
        let Some(next) = self
            .live
            .checked_add(n)
            .filter(|n| *n <= self.limits.max_live_payload_bytes)
        else {
            self.usage.refusals += 1;
            return false;
        };
        self.live = next;
        self.usage.peak_live_payload_bytes = self.usage.peak_live_payload_bytes.max(next);
        true
    }
    pub(super) fn leave(&mut self, n: usize) {
        self.live -= n;
    }
}
