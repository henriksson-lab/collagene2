//! Aggregate native declaration allowances; standalone per-phase limits remain separate.
use super::*;
value! {
    pub struct DeclarationLimits {
        pub max_items: usize,
        pub max_bases: usize,
        pub max_comparisons: usize,
        pub max_findings: usize,
        pub max_phase_report_bytes: usize,
    }
}
impl Default for DeclarationLimits {
    fn default() -> Self {
        Self {
            // Multiple explicitly declared phases share this aggregate roster.
            // Their actual work, source bytes and retained evidence remain capped.
            max_items: 256,
            max_bases: 1_000_000,
            max_comparisons: 8_000_000,
            max_findings: 1024,
            max_phase_report_bytes: 512 * 1024,
        }
    }
}
impl DeclarationLimits {
    pub fn validate(&self) -> Result<(), Error> {
        if !(1..=256).contains(&self.max_items) {
            return Err(Error::TooLarge);
        }
        self.phase_limits()
            .validate()
            .map_err(super::super::lib_error)
    }
    /// One local phase uses the remaining shared allowances; aggregate items do
    /// not widen the standalone foundation input's 128-item boundary.
    pub(super) fn phase_limits(&self) -> Limits {
        Limits {
            max_parts: self.max_items.min(128),
            max_bases: self.max_bases,
            max_comparisons: self.max_comparisons,
            max_findings: self.max_findings,
            max_report_bytes: self.max_phase_report_bytes,
        }
    }
}
