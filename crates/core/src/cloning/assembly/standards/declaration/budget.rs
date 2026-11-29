use super::*;
/// One in-process allowance shared by native grammar reviews, including refusals.
/// Not serializable and never restored from retained documentary evidence.
#[derive(Debug)]
pub struct DeclarationBudget {
    limit: usize,
    charged: usize,
    observed: usize,
    projection_work: usize,
    ceilings: Vec<usize>,
}
impl DeclarationBudget {
    pub fn new(limit: usize) -> Result<Self, Error> {
        if limit > 64_000_000 {
            return Err(Error::TooLarge);
        }
        Ok(Self {
            limit,
            charged: 0,
            observed: 0,
            projection_work: 0,
            ceilings: Vec::new(),
        })
    }
    pub(crate) fn charge_projection_work(&mut self, amount: usize) -> Result<(), Error> {
        self.reserve(amount)?;
        self.projection_work = self
            .projection_work
            .checked_add(amount)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    pub(crate) fn projection_work(&self) -> usize {
        self.projection_work
    }
    /// Includes explicit reservations whose native failure returned no counter.
    pub fn charged(&self) -> usize {
        self.charged
    }
    /// Measured comparisons from successful, validated native reports only.
    pub fn observed_comparisons(&self) -> usize {
        self.observed
    }
    pub fn remaining(&self) -> usize {
        self.ceilings
            .iter()
            .copied()
            .fold(self.limit, usize::min)
            .saturating_sub(self.charged)
    }
    pub(super) fn enter(&mut self, limit: usize) -> Result<(), Error> {
        if self.ceilings.len() >= 16 {
            return Err(Error::TooLarge);
        }
        self.ceilings
            .push(self.charged + self.remaining().min(limit));
        Ok(())
    }
    pub(super) fn leave(&mut self) {
        self.ceilings.pop();
    }
    pub(super) fn reserve(&mut self, amount: usize) -> Result<(), Error> {
        if amount > self.remaining() {
            return Err(Error::TooLarge);
        }
        self.charged = self
            .charged
            .checked_add(amount)
            .filter(|n| *n <= self.limit)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    pub(super) fn settle(&mut self, reserved: usize, observed: usize) -> Result<(), Error> {
        if observed > reserved || reserved > self.charged {
            return Err(bad("native comparison ledger differs"));
        }
        let measured = self.observed.checked_add(observed).ok_or(Error::TooLarge)?;
        self.charged -= reserved - observed;
        self.observed = measured;
        Ok(())
    }
}
value! {
    pub enum Charge {
        NotRun,
        Observed {
            comparisons: usize,
        },
        /// Native error returned without its internal counter. Retain the reserved
        /// allowance, explicitly not an assertion that all these comparisons ran.
        ReservedOnNativeRefusal {
            allowance: usize,
        },
    }
}
impl Charge {
    pub fn charged(&self) -> usize {
        match self {
            Self::NotRun => 0,
            Self::Observed { comparisons } => *comparisons,
            Self::ReservedOnNativeRefusal { allowance } => *allowance,
        }
    }
}
