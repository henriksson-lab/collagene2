//! User-entered source coordinates for the shared constrained primer designer.
#[cfg(target_arch = "wasm32")]
pub(crate) mod view;
use collagene_core::cloning::pcr::primers::{ThermoConditions, design::*};
use collagene_core::sequence::analysis::Primer;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct IntervalDraft {
    pub start: String,
    pub end: String,
}
impl IntervalDraft {
    fn new(start: usize, end: usize) -> Self {
        Self {
            start: start.to_string(),
            end: end.to_string(),
        }
    }
    fn span(&self, label: &str) -> Result<Span, String> {
        let start = number(&self.start, &format!("{label} start"))?
            .checked_sub(1)
            .ok_or_else(|| format!("{label} starts at base 1 or greater"))?;
        let end = number(&self.end, &format!("{label} end"))?;
        let length = end
            .checked_sub(start)
            .filter(|length| *length > 0)
            .ok_or_else(|| format!("{label} end precedes its start"))?;
        Ok(Span { start, length })
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) enum RegionKind {
    Allowed,
    Required,
    Excluded,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct RegionDraft {
    pub key: u64,
    pub kind: RegionKind,
    pub interval: IntervalDraft,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct JunctionDraft {
    pub key: u64,
    pub after_base: String,
    pub before: String,
    pub after: String,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct EndDraft {
    pub forced: bool,
    pub positions: IntervalDraft,
    pub min_length: String,
    pub max_length: String,
    pub name: String,
    pub annealing: String,
    pub tail: String,
    pub site: IntervalDraft,
    pub regions: Vec<RegionDraft>,
    pub junctions: Vec<JunctionDraft>,
}
impl EndDraft {
    fn new(length: usize, reverse: bool) -> Self {
        Self {
            forced: false,
            positions: if reverse {
                IntervalDraft::new(length, length)
            } else {
                IntervalDraft::new(1, 1)
            },
            min_length: "18".into(),
            max_length: "30".into(),
            name: if reverse { "reverse" } else { "forward" }.into(),
            annealing: String::new(),
            tail: String::new(),
            site: IntervalDraft::new(1, length),
            regions: Vec::new(),
            junctions: Vec::new(),
        }
    }
    fn native(&self, reverse: bool) -> Result<EndDesign, String> {
        if self.regions.len() > 96 || self.junctions.len() > 16 {
            return Err("Too many primer constraints".into());
        }
        let choice = if self.forced {
            AnnealingChoice::Forced {
                primer: Primer::new(&self.name, &self.annealing, &self.tail)
                    .map_err(|error| error.to_string())?,
                site: self.site.span("Fixed primer binding region")?,
            }
        } else {
            let offset = usize::from(!reverse);
            let min = number(&self.positions.start, "First primer position")?
                .checked_sub(offset)
                .ok_or("Primer positions start at base 1 or greater")?;
            let max = number(&self.positions.end, "Last primer position")?
                .checked_sub(offset)
                .ok_or("Primer positions start at base 1 or greater")?;
            if min > max {
                return Err("First primer position exceeds the last".into());
            }
            AnnealingChoice::Search {
                five_prime_boundaries: BoundaryRange { min, max },
                min_length: number(&self.min_length, "Minimum primer length")?,
                max_length: number(&self.max_length, "Maximum primer length")?,
                tail: self.tail.clone(),
            }
        };
        let regions = |kind| -> Result<Vec<Span>, String> {
            self.regions
                .iter()
                .filter(|row| row.kind == kind)
                .map(|row| row.interval.span("Primer constraint"))
                .collect()
        };
        let allowed = regions(RegionKind::Allowed)?;
        let junctions = self
            .junctions
            .iter()
            .map(|row| {
                Ok(Junction {
                    boundary: number(&row.after_base, "Junction after base")?,
                    minimum_before: number(&row.before, "Bases before junction")?,
                    minimum_after: number(&row.after, "Bases after junction")?,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        Ok(EndDesign {
            choice,
            allowed: if allowed.is_empty() {
                AllowedRegions::Window
            } else {
                AllowedRegions::Union(allowed)
            },
            required_annealing_regions: regions(RegionKind::Required)?,
            excluded_annealing_regions: regions(RegionKind::Excluded)?,
            junctions,
        })
    }
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct Draft {
    pub window: IntervalDraft,
    pub forward: EndDraft,
    pub reverse: EndDraft,
    pub product_min: String,
    pub product_max: String,
    pub include_tails: bool,
    pub required_product: Vec<RegionDraft>,
    next_key: u64,
}
impl Draft {
    pub fn new(length: usize) -> Self {
        Self {
            window: IntervalDraft::new(1, length),
            forward: EndDraft::new(length, false),
            reverse: EndDraft::new(length, true),
            product_min: "1".into(),
            product_max: length.to_string(),
            include_tails: false,
            required_product: vec![RegionDraft {
                key: 0,
                kind: RegionKind::Required,
                interval: IntervalDraft::new(1, length),
            }],
            next_key: 1,
        }
    }
    pub fn require_selection(
        &mut self,
        start: usize,
        end: usize,
        source_length: usize,
        circular: bool,
    ) -> Result<(), String> {
        let length = end
            .checked_sub(start)
            .filter(|length| *length > 0 && *length <= source_length)
            .ok_or("Select a range within one source turn")?;
        if start >= source_length || (!circular && end > source_length) {
            return Err("Selection lies outside this sequence".into());
        }
        let (window_start, target_start) = if circular {
            let flank = (source_length - length) / 2;
            let window_start = (start + source_length - flank) % source_length;
            (
                window_start,
                window_start + (start + source_length - window_start) % source_length,
            )
        } else {
            (0, start)
        };
        let window_end = window_start
            .checked_add(source_length)
            .ok_or("Selection is too large")?;
        let target_end = target_start
            .checked_add(length)
            .ok_or("Selection is too large")?;
        self.window = IntervalDraft::new(window_start + 1, window_end);
        self.forward.positions = IntervalDraft::new(target_start + 1, target_start + 1);
        self.reverse.positions = IntervalDraft::new(target_end, target_end);
        let Some(next_key) = self.next_key.checked_add(1) else {
            return Err("Too many form edits".into());
        };
        self.required_product = vec![RegionDraft {
            key: self.next_key,
            kind: RegionKind::Required,
            interval: IntervalDraft::new(target_start + 1, target_end),
        }];
        self.next_key = next_key;
        Ok(())
    }
    pub fn options(&self, conditions: ThermoConditions) -> Result<DesignOptions, String> {
        if self.required_product.len() > 32 {
            return Err("Too many required product regions".into());
        }
        Ok(DesignOptions {
            window: self.window.span("Search region")?,
            forward: self.forward.native(false)?,
            reverse: self.reverse.native(true)?,
            required_product_regions: self
                .required_product
                .iter()
                .map(|row| row.interval.span("Required product region"))
                .collect::<Result<_, _>>()?,
            product_size: ProductSize {
                scope: if self.include_tails {
                    LengthScope::OrderedProduct
                } else {
                    LengthScope::TemplateSpan
                },
                min: number(&self.product_min, "Minimum product length")?,
                max: number(&self.product_max, "Maximum product length")?,
            },
            criteria: Criteria {
                conditions,
                ..Criteria::default()
            },
        })
    }
    pub fn identity(&self) -> String {
        // Internal comparison only, never rendered or exported as a user report.
        serde_json::to_string(self).expect("bounded form contains only strings, integers and lists")
    }
    fn end(&self, reverse: bool) -> &EndDraft {
        if reverse {
            &self.reverse
        } else {
            &self.forward
        }
    }
    fn end_mut(&mut self, reverse: bool) -> &mut EndDraft {
        if reverse {
            &mut self.reverse
        } else {
            &mut self.forward
        }
    }
    fn regions(&self, reverse: Option<bool>) -> &[RegionDraft] {
        match reverse {
            Some(reverse) => &self.end(reverse).regions,
            None => &self.required_product,
        }
    }
    fn regions_mut(&mut self, reverse: Option<bool>) -> &mut Vec<RegionDraft> {
        match reverse {
            Some(reverse) => &mut self.end_mut(reverse).regions,
            None => &mut self.required_product,
        }
    }
    fn add_region(&mut self, reverse: Option<bool>) {
        let rows = match reverse {
            Some(reverse) => &mut self.end_mut(reverse).regions,
            None => &mut self.required_product,
        };
        if rows.len() >= 32 {
            return;
        }
        let row = RegionDraft {
            key: self.next_key,
            kind: RegionKind::Required,
            interval: self.window.clone(),
        };
        let Some(next_key) = self.next_key.checked_add(1) else {
            return;
        };
        self.next_key = next_key;
        match reverse {
            Some(reverse) => self.end_mut(reverse).regions.push(row),
            None => self.required_product.push(row),
        }
    }
    fn add_junction(&mut self, reverse: bool) {
        if self.end(reverse).junctions.len() >= 16 {
            return;
        }
        let row = JunctionDraft {
            key: self.next_key,
            after_base: self.window.start.clone(),
            before: "1".into(),
            after: "1".into(),
        };
        let Some(next_key) = self.next_key.checked_add(1) else {
            return;
        };
        self.next_key = next_key;
        self.end_mut(reverse).junctions.push(row);
    }
}
fn number(text: &str, label: &str) -> Result<usize, String> {
    text.trim()
        .parse::<usize>()
        .map_err(|_| format!("{label} must be a whole number"))
}

#[cfg(test)]
mod tests;
