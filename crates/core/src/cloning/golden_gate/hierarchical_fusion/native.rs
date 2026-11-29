//! Ephemeral bindings from actual selected native paths and exact-PCR receipts.
//! No label/DNA identity joins, fake PlanInputs or public report authority.
use super::{Reaction, Request, search::Work};
use crate::{
    chemistry::{End, Polarity, Strand},
    cloning::{
        golden_gate::{
            fusion_design as fusion,
            pool_scope::{Capture, PathPart},
            primers,
        },
        pcr::source::Template,
    },
    planning::plan::{DesignPlan, Operation, Source},
    sequence::analysis::Primer,
    verification::engine::Evaluation,
};
use collagene_model::Error;
use std::collections::{BTreeMap, BTreeSet};

fn bad(message: &str) -> Error {
    Error::Unsupported(format!("joint Golden Gate native binding: {message}"))
}
fn rc(value: &str) -> Result<String, Error> {
    Ok(collagene_model::Sequence::dna(value)?
        .reverse_complement()?
        .as_str()
        .into())
}
fn template<'a>(
    plan: &'a DesignPlan,
    baseline: &'a Evaluation,
    source: &Source,
    strand: Strand,
) -> Result<Template<'a>, Error> {
    match source {
        Source::Input(id) if strand == Strand::Top => {
            let input = plan
                .inputs
                .iter()
                .find(|input| &input.id == id)
                .ok_or_else(|| bad("actual PCR input is absent"))?;
            Template::reference(&input.molecule)
        }
        Source::Step(step) => {
            let reference = baseline
                .report
                .product(*step)
                .ok_or_else(|| bad("live template product is unavailable"))?;
            let tracked = baseline
                .tracked
                .get(*step)
                .and_then(Option::as_ref)
                .ok_or_else(|| bad("live template has no native strand state"))?;
            Template::fresh(reference, tracked, strand)
        }
        _ => Err(bad(
            "original inputs do not authorize Bottom-strand material",
        )),
    }
}
#[derive(serde::Serialize)]
pub(super) struct PreparedWrite {
    pub forward: Primer,
    pub reverse: Primer,
    pub forward_start: usize,
    pub reverse_start: usize,
}
struct Mutable<'a> {
    producer: usize,
    source: Source,
    strand: Strand,
    frame: Template<'a>,
    template_core_start: usize,
    forward_start: usize,
    reverse_start: usize,
    forward: &'a Primer,
    reverse: &'a Primer,
    clamp: String,
    spacer: String,
}
struct Row<'a> {
    geometry: fusion::LayoutRow,
    fixed: (End, End),
    mutable: Option<Mutable<'a>>,
}
pub(crate) struct BoundReaction<'a> {
    pub declaration: &'a Reaction,
    pub original_path: Vec<PathPart>,
    pub sequence: &'a str,
    circular: bool,
    rows: Vec<Row<'a>>,
    overhang: usize,
    enzyme: super::super::GoldenGateEnzyme,
    terminal: Vec<String>,
}
impl<'a> BoundReaction<'a> {
    pub fn bind(
        request: &'a Request,
        baseline: &'a Evaluation,
        capture: &Capture,
        reaction: &'a Reaction,
    ) -> Result<Self, Error> {
        Self::bind_plan(request, &request.plan, baseline, capture, reaction)
    }
    /// Reuses exactly the baseline physical cut/frame admission for a fresh,
    /// explicit canonical plan. No DNA correspondence selects its path.
    pub(super) fn bind_plan(
        request: &Request,
        plan: &'a crate::planning::plan::DesignPlan,
        baseline: &'a Evaluation,
        capture: &Capture,
        reaction: &'a Reaction,
    ) -> Result<Self, Error> {
        let (templates, options, candidate_index) = match plan.steps.get(reaction.assembly_step) {
            Some(Operation::SelectedGoldenGate {
                templates,
                options,
                candidate_index,
                ..
            }) => (templates, options, *candidate_index),
            _ => {
                return Err(bad(
                    "joint reaction requires an explicitly selected native full-pool Golden Gate operation",
                ));
            }
        };
        let scope = capture
            .scopes
            .get(&reaction.assembly_step)
            .ok_or_else(|| bad("same-pass reaction scope was not retained"))?
            .as_ref()
            .map_err(|_| bad("same-pass reaction scope exceeded its native bound"))?;
        if scope.selected_index != candidate_index
            || scope.selected_path.is_empty()
            || scope.selected_path.len() > 32
        {
            return Err(bad("selected path is unavailable"));
        }
        let sequence = baseline
            .report
            .product(reaction.assembly_step)
            .ok_or_else(|| bad("baseline selected product is unavailable"))?
            .sequence
            .as_str();
        if !sequence.bytes().all(|base| b"ACGT".contains(&base)) {
            return Err(bad(
                "ambiguous selected body has no admitted concrete placement domain",
            ));
        }
        let profile = options.enzyme.profile();
        let overhang = usize::try_from(
            profile.mechanism.require_single_pair()?.bottom
                - profile.mechanism.require_single_pair()?.top,
        )
        .map_err(|_| Error::TooLarge)?;
        let mutable: BTreeSet<_> = request.mutable_preparations.iter().copied().collect();
        let mut rows = Vec::new();
        let mut offset = 0usize;
        for selected in &scope.selected_path {
            let (pool_index, fragment) = scope
                .fragments
                .iter()
                .enumerate()
                .find(|(_, fragment)| {
                    fragment.source_index == selected.source_index
                        && fragment.fragment_index == selected.fragment_index
                })
                .ok_or_else(|| bad("selected fragment is not in the actual checked pool"))?;
            let left = scope
                .ends
                .iter()
                .find(|end| end.fragment_index == pool_index && end.left)
                .ok_or_else(|| bad("selected fragment has no actual left end"))?
                .end
                .clone();
            let right = scope
                .ends
                .iter()
                .find(|end| end.fragment_index == pool_index && !end.left)
                .ok_or_else(|| bad("selected fragment has no actual right end"))?
                .end
                .clone();
            let fixed = if selected.reverse {
                (right, left)
            } else {
                (left, right)
            };
            if [&fixed.0, &fixed.1].iter().any(|end| {
                end.polarity != Polarity::FivePrime
                    || end.overhang.len() != overhang
                    || !end.overhang.bytes().all(|base| b"ACGT".contains(&base))
            }) {
                return Err(bad(
                    "selected path is outside the admitted concrete cohesive placement class",
                ));
            }
            let length = if selected.reverse {
                fragment.bottom_length
            } else {
                fragment.top_length
            };
            let end = offset.checked_add(length).ok_or(Error::TooLarge)?;
            let source = templates
                .get(selected.source_index)
                .ok_or_else(|| bad("selected fragment template index changed"))?;
            let mut geometry = fusion::LayoutRow {
                start: offset as i64,
                end: end as i64,
                core_start: offset as i64,
                core_end: end as i64,
                reverse: selected.reverse,
                primer_encoded_suffix: 0,
                primer_lengths: None,
            };
            let binding = match source {
                Source::Step(producer) if mutable.contains(producer) => {
                    let (source, forward, reverse, strand) = match &plan.steps[*producer] {
                        Operation::Pcr {
                            template,
                            forward,
                            reverse,
                            template_strand,
                            ..
                        } => (template, forward, reverse, *template_strand),
                        _ => {
                            return Err(bad(
                                "only an actual selected exact-PCR producer is mutable",
                            ));
                        }
                    };
                    let receipt = capture
                        .pcr
                        .get(producer)
                        .ok_or_else(|| bad("actual PCR receipt was not retained"))?
                        .as_ref()
                        .map_err(|_| bad("actual PCR oligo-role correspondence is unresolved"))?;
                    if receipt.source != *source || receipt.strand != strand {
                        return Err(bad("actual PCR source/frame binding changed"));
                    }
                    let inherited = receipt
                        .product_length
                        .checked_sub(receipt.forward_tail_length)
                        .and_then(|n| n.checked_sub(receipt.reverse_tail_length))
                        .ok_or(Error::TooLarge)?;
                    let frame_end = receipt
                        .reverse_start
                        .checked_add(reverse.annealing.len())
                        .ok_or(Error::TooLarge)?;
                    let span = if receipt.frame_length == 0 {
                        return Err(bad("empty actual PCR frame"));
                    } else if receipt.topology == collagene_model::Topology::Circular {
                        let distance = frame_end
                            .checked_add(receipt.frame_length)
                            .and_then(|n| n.checked_sub(receipt.forward_start))
                            .ok_or(Error::TooLarge)?
                            % receipt.frame_length;
                        if distance == 0 {
                            receipt.frame_length
                        } else {
                            distance
                        }
                    } else {
                        frame_end
                            .checked_sub(receipt.forward_start)
                            .ok_or_else(|| bad("actual PCR frame directions disagree"))?
                    };
                    if span != inherited || inherited > receipt.frame_length {
                        return Err(bad("actual PCR endpoint/source-copy receipt disagrees"));
                    }
                    let facts = scope
                        .source_geometry
                        .get(selected.source_index)
                        .ok_or_else(|| bad("actual source cleavage geometry missing"))?;
                    if facts.site_count != 2 {
                        return Err(bad(
                            "mutable preparation requires exactly the two actual added Type-IIS cuts",
                        ));
                    }
                    let left_cut = facts
                        .two_cuts
                        .iter()
                        .find(|cut| !cut.reverse)
                        .ok_or_else(|| bad("added forward cut missing"))?;
                    let right_cut = facts
                        .two_cuts
                        .iter()
                        .find(|cut| cut.reverse)
                        .ok_or_else(|| bad("added reverse cut missing"))?;
                    if left_cut.top_cut != Some(fragment.top_start)
                        || right_cut.top_cut != fragment.top_start.checked_add(fragment.top_length)
                        || left_cut.recognition_start > 12
                    {
                        return Err(bad(
                            "selected fragment is not the actual two-added-cut core",
                        ));
                    }
                    let header = left_cut
                        .top_cut
                        .ok_or_else(|| bad("actual top cut unavailable"))?;
                    let motif_end = left_cut
                        .recognition_start
                        .checked_add(profile.recognition.len())
                        .ok_or(Error::TooLarge)?;
                    if motif_end > header
                        || header > forward.tail.len()
                        || header > reverse.tail.len()
                        || forward.tail.get(left_cut.recognition_start..motif_end)
                            != Some(profile.recognition.as_str())
                        || forward.tail.get(..header) != reverse.tail.get(..header)
                    {
                        return Err(bad(
                            "actual primer headers do not bind the declared Type-IIS geometry",
                        ));
                    }
                    let bottom_start = usize::try_from(fragment.bottom_start).map_err(|_| {
                        bad("negative native PCR fragment Bottom boundary is unsupported")
                    })?;
                    let bottom_end = bottom_start
                        .checked_add(fragment.bottom_length)
                        .ok_or(Error::TooLarge)?;
                    if left_cut.bottom_cut != Some(bottom_start)
                        || right_cut.bottom_cut != Some(bottom_end)
                    {
                        return Err(bad("actual Bottom cut/fragment offsets disagree"));
                    }
                    let (window_start, window_end) = if selected.reverse {
                        (bottom_start, bottom_end)
                    } else {
                        (
                            fragment.top_start,
                            fragment
                                .top_start
                                .checked_add(fragment.top_length)
                                .ok_or(Error::TooLarge)?,
                        )
                    };
                    let core_start = window_start.max(receipt.forward_tail_length);
                    let core_end = window_end.min(
                        receipt
                            .product_length
                            .checked_sub(receipt.reverse_tail_length)
                            .ok_or(Error::TooLarge)?,
                    );
                    if core_start >= core_end {
                        return Err(bad("selected fragment has no inherited template body"));
                    }
                    let frame = template(plan, baseline, source, strand)?;
                    if frame.sequence.len() != receipt.frame_length
                        || frame.topology != receipt.topology
                    {
                        return Err(bad("native template frame changed"));
                    }
                    let template_core_start = receipt
                        .forward_start
                        .checked_add(core_start - receipt.forward_tail_length)
                        .ok_or(Error::TooLarge)?;
                    let (oriented_start, oriented_end) = if selected.reverse {
                        (window_end - core_end, window_end - core_start)
                    } else {
                        (core_start - window_start, core_end - window_start)
                    };
                    geometry.core_start =
                        offset.checked_add(oriented_start).ok_or(Error::TooLarge)? as i64;
                    geometry.core_end =
                        offset.checked_add(oriented_end).ok_or(Error::TooLarge)? as i64;
                    geometry.primer_lengths =
                        Some((forward.annealing.len(), reverse.annealing.len()));
                    Some(Mutable {
                        producer: *producer,
                        source: source.clone(),
                        strand,
                        frame,
                        template_core_start,
                        forward_start: receipt.forward_start,
                        reverse_start: receipt.reverse_start,
                        forward,
                        reverse,
                        clamp: forward.tail[..left_cut.recognition_start].into(),
                        spacer: forward.tail[motif_end..header].into(),
                    })
                }
                _ => None,
            };
            rows.push(Row {
                geometry,
                fixed,
                mutable: binding,
            });
            offset = end;
        }
        if offset != sequence.len() {
            return Err(bad(
                "selected source-strand top concatenation is not the whole actual product",
            ));
        }
        let terminal = if options.circular {
            Vec::new()
        } else {
            vec![
                rows[0].fixed.0.overhang.clone(),
                rc(&rows[rows.len() - 1].fixed.1.overhang)?,
            ]
        };
        Ok(Self {
            declaration: reaction,
            original_path: scope.selected_path.clone(),
            sequence,
            circular: options.circular,
            rows,
            overhang,
            enzyme: options.enzyme,
            terminal,
        })
    }
    pub fn matches_fresh_frames(
        &self,
        capture: &Capture,
        writes: &BTreeMap<usize, PreparedWrite>,
    ) -> bool {
        self.rows
            .iter()
            .filter_map(|row| row.mutable.as_ref())
            .all(|binding| {
                capture
                    .pcr
                    .get(&binding.producer)
                    .and_then(|value| value.as_ref().ok())
                    .is_some_and(|receipt| {
                        writes.get(&binding.producer).is_some_and(|expected| {
                            receipt.forward_start == expected.forward_start
                                && receipt.reverse_start == expected.reverse_start
                        }) && receipt.source == binding.source
                            && receipt.strand == binding.strand
                            && receipt.frame_length == binding.frame.sequence.len()
                            && receipt.topology == binding.frame.topology
                    })
            })
    }
    pub fn actual_mutable_producers(&self) -> impl Iterator<Item = usize> + '_ {
        self.rows
            .iter()
            .filter_map(|row| row.mutable.as_ref().map(|binding| binding.producer))
    }
    pub fn shifts_count(&self) -> usize {
        self.rows.len() - 1 + usize::from(self.circular)
    }
    pub fn domains(&self) -> Result<Vec<Vec<i32>>, Error> {
        let count = self.rows.len() - 1 + usize::from(self.circular);
        let mut domains = vec![vec![0]; count];
        let mut seen = BTreeSet::new();
        for window in &self.declaration.windows {
            if window.junction >= count
                || !seen.insert(window.junction)
                || window.min_shift < -128
                || window.max_shift > 128
                || window.min_shift > window.max_shift
            {
                return Err(bad("invalid exact native junction window"));
            }
            domains[window.junction] = (window.min_shift..=window.max_shift).collect();
        }
        for (index, domain) in domains.iter_mut().enumerate() {
            if self.rows[index].mutable.is_none()
                || self.rows[(index + 1) % self.rows.len()].mutable.is_none()
            {
                domain.retain(|value| *value == 0);
            }
            domain.sort_by_key(|value| (value.unsigned_abs(), *value < 0));
        }
        Ok(domains)
    }
    pub fn writes(
        &self,
        shifts: &[i32],
        work: &mut Work,
    ) -> Result<Option<BTreeMap<usize, PreparedWrite>>, Error> {
        if !work.geometry(fusion::layout_work(
            self.rows.len(),
            self.circular,
            self.overhang,
            self.terminal.len(),
        )?) {
            return Ok(None);
        }
        let rows = self
            .rows
            .iter()
            .map(|row| fusion::LayoutRow {
                start: row.geometry.start,
                end: row.geometry.end,
                core_start: row.geometry.core_start,
                core_end: row.geometry.core_end,
                reverse: row.geometry.reverse,
                primer_encoded_suffix: row.geometry.primer_encoded_suffix,
                primer_lengths: row.geometry.primer_lengths,
            })
            .collect::<Vec<_>>();
        // Different producer clamps may differ; use the largest actual overhead
        // for the shared admission bound, then the exact per-producer constructor.
        let overhead = self
            .rows
            .iter()
            .filter_map(|row| row.mutable.as_ref())
            .map(|row| row.clamp.len() + self.enzyme.profile().recognition.len() + row.spacer.len())
            .max()
            .unwrap_or(0);
        let layout = fusion::Layout {
            sequence: self.sequence,
            circular: self.circular,
            rows: &rows,
            tail_overhead: overhead,
            overhang_length: self.overhang,
        };
        let Some(geometry) = fusion::bound_geometries(&layout, shifts)? else {
            return Ok(None);
        };
        let count = shifts.len();
        let keys = (0..count)
            .map(|index| {
                let next = &geometry[(index + 1) % geometry.len()];
                fusion::bound_slice(
                    self.sequence,
                    self.circular,
                    next.start,
                    next.start + self.overhang as i64,
                )
            })
            .collect::<Result<Vec<_>, Error>>()?;
        if !fusion::compatible(&keys, &self.terminal, &self.declaration.constraints)? {
            return Ok(None);
        }
        let mut writes = BTreeMap::new();
        for (index, (row, placed)) in self.rows.iter().zip(&geometry).enumerate() {
            let Some(binding) = &row.mutable else {
                let incoming = if index > 0 {
                    keys.get(index - 1)
                } else if self.circular {
                    keys.last()
                } else {
                    None
                };
                if incoming.is_some_and(|value| value != &row.fixed.0.overhang)
                    || keys
                        .get(index)
                        .is_some_and(|value| rc(value).ok().as_ref() != Some(&row.fixed.1.overhang))
                {
                    return Ok(None);
                }
                continue;
            };
            if placed.start == row.geometry.start && placed.end == row.geometry.end {
                let value = PreparedWrite {
                    forward: binding.forward.clone(),
                    reverse: binding.reverse.clone(),
                    forward_start: binding.forward_start,
                    reverse_start: binding.reverse_start,
                };
                if let Some(previous) = writes.get(&binding.producer) {
                    if crate::encoding::bounded_json::hash(previous)?
                        != crate::encoding::bounded_json::hash(&value)?
                    {
                        return Ok(None);
                    }
                } else {
                    writes.insert(binding.producer, value);
                }
                continue;
            }
            let trimmed_low = if row.geometry.reverse {
                row.geometry.core_end - placed.core_end
            } else {
                placed.core_start - row.geometry.core_start
            };
            let start = binding
                .template_core_start
                .checked_add(usize::try_from(trimmed_low).map_err(|_| Error::TooLarge)?)
                .ok_or(Error::TooLarge)?;
            let length = (placed.core_end - placed.core_start) as usize;
            if !work.geometry(
                length
                    .checked_mul(2)
                    .ok_or(Error::TooLarge)?
                    .checked_add(800)
                    .ok_or(Error::TooLarge)?,
            ) {
                return Ok(None);
            }
            let prefix = fusion::bound_slice(
                self.sequence,
                self.circular,
                placed.start,
                placed.core_start,
            )?;
            let suffix =
                fusion::bound_slice(self.sequence, self.circular, placed.core_end, placed.end)?;
            let outgoing = if let Some(key) = keys.get(index) {
                key.clone()
            } else {
                self.terminal[1].clone()
            };
            let pair = primers::construct_pair_from_span(
                binding.frame,
                &primers::TailConfig {
                    enzyme: self.enzyme,
                    clamp: &binding.clamp,
                    spacer: &binding.spacer,
                },
                &primers::PairGeometry {
                    start,
                    end: start.checked_add(length).ok_or(Error::TooLarge)?,
                    reverse: row.geometry.reverse,
                    forward_length: binding.forward.annealing.len(),
                    reverse_length: binding.reverse.annealing.len(),
                    right_overhang: &outgoing,
                    prefix: &prefix,
                    inserted: &suffix,
                    forward_name: &binding.forward.name,
                    reverse_name: &binding.reverse.name,
                },
            )?;
            let value = PreparedWrite {
                forward: pair.forward,
                reverse: pair.reverse,
                forward_start: start % binding.frame.sequence.len(),
                reverse_start: start
                    .checked_add(length)
                    .and_then(|end| end.checked_sub(binding.reverse.annealing.len()))
                    .ok_or(Error::TooLarge)?
                    % binding.frame.sequence.len(),
            };
            if let Some(previous) = writes.get(&binding.producer) {
                if crate::encoding::bounded_json::hash(previous)?
                    != crate::encoding::bounded_json::hash(&value)?
                {
                    return Ok(None);
                }
            } else {
                writes.insert(binding.producer, value);
            }
        }
        Ok(Some(writes))
    }
}
