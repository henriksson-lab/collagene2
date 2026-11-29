//! Transient strand-coordinate capture from the same chosen reference graph.
//! No serde: a decoded reference report is never a physical capture capability.
//! This geometry assumes complete paired input extents. The core must separately
//! admit actual fresh strands, crossover chemistry, exterior termini and nicks.
use super::{Graph, Input, Product, Topology};

pub const MODEL: &str = "lambda-int-completed-exchange-strand-map-1";
pub const MAX_SEGMENTS: usize = 1024;
pub const MAX_BONDS: usize = 256;
pub const MAX_AUDIT_CALLS: usize = 4_000_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    Top,
    Bottom,
}
impl Strand {
    fn other(self) -> Self {
        match self {
            Self::Top => Self::Bottom,
            Self::Bottom => Self::Top,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    pub max_segments: usize,
    pub max_bonds: usize,
    pub max_audit_calls: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_segments: MAX_SEGMENTS,
            max_bonds: MAX_BONDS,
            max_audit_calls: MAX_AUDIT_CALLS,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unavailable {
    CandidateNotRetained,
    UnadmittedProfile,
    CaptureLimit,
    UnsupportedGeometry,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Segment {
    pub output_start: usize,
    pub output_end: usize,
    pub input: usize,
    pub source_strand: Strand,
    pub source_start: usize,
    pub source_end: usize,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Endpoint {
    pub input: usize,
    pub strand: Strand,
    pub boundary: usize,
}
/// A newly sealed completed-exchange phosphodiester bond. Source continuity,
/// including an unreacted circular input's existing closing bond, is excluded.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExchangeBond {
    pub output_boundary: usize,
    pub from: Endpoint,
    pub to: Endpoint,
    pub subtype: u8,
}
#[derive(Debug)]
pub struct ProductMap {
    product_index: usize,
    product_revision: String,
    top: Vec<Segment>,
    bottom: Vec<Segment>,
    top_bonds: Vec<ExchangeBond>,
    bottom_bonds: Vec<ExchangeBond>,
}
impl ProductMap {
    pub fn product_index(&self) -> usize {
        self.product_index
    }
    pub fn product_revision(&self) -> &str {
        &self.product_revision
    }
    pub fn segments(&self, strand: Strand) -> &[Segment] {
        match strand {
            Strand::Top => &self.top,
            Strand::Bottom => &self.bottom,
        }
    }
    pub fn exchange_bonds(&self, strand: Strand) -> &[ExchangeBond] {
        match strand {
            Strand::Top => &self.top_bonds,
            Strand::Bottom => &self.bottom_bonds,
        }
    }
}
#[derive(Debug)]
pub struct CandidateMaps {
    candidate_id: usize,
    batch_revision: String,
    input_roles: Vec<String>,
    input_revisions: Vec<String>,
    products: Vec<ProductMap>,
}
impl CandidateMaps {
    pub fn candidate_id(&self) -> usize {
        self.candidate_id
    }
    pub fn batch_revision(&self) -> &str {
        &self.batch_revision
    }
    pub fn input_roles(&self) -> &[String] {
        &self.input_roles
    }
    pub fn input_revisions(&self) -> &[String] {
        &self.input_revisions
    }
    pub fn products(&self) -> &[ProductMap] {
        &self.products
    }
}
#[derive(Debug)]
pub struct Capture {
    selected_candidate: usize,
    limits: Limits,
    segments: usize,
    bonds: usize,
    audit_calls: usize,
    outcome: Result<CandidateMaps, Unavailable>,
}
impl Capture {
    pub fn selected_candidate(&self) -> usize {
        self.selected_candidate
    }
    pub fn outcome(&self) -> Result<&CandidateMaps, Unavailable> {
        self.outcome.as_ref().map_err(|e| *e)
    }
    pub fn into_outcome(self) -> Result<CandidateMaps, Unavailable> {
        self.outcome
    }
    pub fn charged_segments(&self) -> usize {
        self.segments
    }
    pub fn charged_bonds(&self) -> usize {
        self.bonds
    }
    /// Reserved comparison calls; charged before the independent atom audit.
    pub fn charged_audit_calls(&self) -> usize {
        self.audit_calls
    }
    pub(super) fn new(selected_candidate: usize, limits: Limits, admitted: bool) -> Self {
        let failure = if !admitted {
            Unavailable::UnadmittedProfile
        } else if limits.max_segments > MAX_SEGMENTS
            || limits.max_bonds > MAX_BONDS
            || limits.max_audit_calls > MAX_AUDIT_CALLS
        {
            Unavailable::CaptureLimit
        } else {
            Unavailable::CandidateNotRetained
        };
        Self {
            selected_candidate,
            limits,
            segments: 0,
            bonds: 0,
            audit_calls: 0,
            outcome: Err(failure),
        }
    }
    pub(super) fn begin(&self, id: usize) -> Option<Builder> {
        (id == self.selected_candidate
            && self.outcome.as_ref().err() == Some(&Unavailable::CandidateNotRetained))
        .then(|| Builder {
            limits: self.limits,
            segments: self.segments,
            bonds: self.bonds,
            failure: None,
            products: Vec::new(),
            pending: Pending::default(),
        })
    }
    pub(super) fn charge_attempt(&mut self, builder: &Builder) {
        self.segments = builder.segments;
        self.bonds = builder.bonds;
        if builder.failure == Some(Unavailable::CaptureLimit) {
            self.outcome = Err(Unavailable::CaptureLimit);
        }
    }
    pub(super) fn install(
        &mut self,
        id: usize,
        batch_revision: &str,
        inputs: &[Input],
        products: &[Product],
        mut builder: Builder,
    ) {
        self.segments = builder.segments;
        self.bonds = builder.bonds;
        let calls = products.iter().try_fold(0usize, |n, p| {
            n.checked_add(p.molecule.sequence.len().checked_mul(2)?)
        });
        let Some(calls) = calls.filter(|n| *n <= self.limits.max_audit_calls) else {
            self.outcome = Err(Unavailable::CaptureLimit);
            return;
        };
        self.audit_calls = calls;
        if let Some(reason) = builder.failure {
            self.outcome = Err(reason);
            return;
        }
        if !audit(inputs, products, &builder.products) {
            self.outcome = Err(Unavailable::UnsupportedGeometry);
            return;
        }
        self.outcome = Ok(CandidateMaps {
            candidate_id: id,
            batch_revision: batch_revision.into(),
            input_roles: inputs.iter().map(|i| i.role.clone()).collect(),
            input_revisions: inputs.iter().map(|i| i.molecule.revision()).collect(),
            products: std::mem::take(&mut builder.products),
        });
    }
}
#[derive(Default)]
struct Pending {
    top: Vec<PendingSegment>,
    bottom: Vec<PendingSegment>,
    top_bonds: Vec<PendingBond>,
    bottom_bonds: Vec<PendingBond>,
}
struct PendingSegment {
    start: i64,
    end: i64,
    input: usize,
    strand: Strand,
    source_start: usize,
    source_end: usize,
}
struct PendingBond {
    position: i64,
    from: Endpoint,
    to: Endpoint,
    subtype: u8,
}
pub(super) struct Builder {
    limits: Limits,
    segments: usize,
    bonds: usize,
    failure: Option<Unavailable>,
    products: Vec<ProductMap>,
    pending: Pending,
}
impl Builder {
    fn fail(&mut self, reason: Unavailable) {
        self.failure = Some(reason);
        self.products.clear();
        self.pending = Pending::default();
    }
    fn charge_segments(&mut self, n: usize) -> bool {
        match self
            .segments
            .checked_add(n)
            .filter(|n| *n <= self.limits.max_segments)
        {
            Some(total) => {
                self.segments = total;
                true
            }
            None => {
                self.fail(Unavailable::CaptureLimit);
                false
            }
        }
    }
    fn charge_bonds(&mut self, n: usize) -> bool {
        match self
            .bonds
            .checked_add(n)
            .filter(|n| *n <= self.limits.max_bonds)
        {
            Some(total) => {
                self.bonds = total;
                true
            }
            None => {
                self.fail(Unavailable::CaptureLimit);
                false
            }
        }
    }
    pub(super) fn edge(
        &mut self,
        inputs: &[Input],
        graph: &Graph,
        index: usize,
        reverse: bool,
        output_start: usize,
        output_end: usize,
    ) {
        if self.failure.is_some() {
            return;
        }
        let result = self.edge_inner(inputs, graph, index, reverse, output_start, output_end);
        if result.is_err() {
            self.fail(Unavailable::UnsupportedGeometry);
        }
    }
    fn edge_inner(
        &mut self,
        inputs: &[Input],
        graph: &Graph,
        index: usize,
        reverse: bool,
        output_start: usize,
        output_end: usize,
    ) -> Result<(), ()> {
        let e = graph.edges.get(index).ok_or(())?;
        let input = inputs.get(e.input).ok_or(())?;
        let n = input.molecule.sequence.len();
        if n == 0 {
            return Err(());
        }
        let circular = input.molecule.topology == Topology::Circular;
        for output_strand in [Strand::Top, Strand::Bottom] {
            let source_strand = if reverse {
                output_strand.other()
            } else {
                output_strand
            };
            let start_shift = shift(graph, e.a, source_strand);
            let end_shift = shift(graph, e.b, source_strand);
            let start = e.start as i64 + start_shift;
            let end = e.end as i64 + if e.wrap { n as i64 } else { 0 } + end_shift;
            let length = usize::try_from(end - start).map_err(|_| ())?;
            if length > n || (!circular && (start < 0 || end > n as i64)) {
                return Err(());
            }
            let output_shift = if reverse { -end_shift } else { start_shift };
            let mut cursor = output_start as i64 + output_shift;
            let normalized = start.rem_euclid(n as i64) as usize;
            let first = length.min(n - normalized);
            let mut ranges = [(normalized, normalized + first), (0, length - first)];
            if reverse {
                ranges.reverse();
            }
            // Two source-origin splits and later output-origin splits at most.
            if !self.charge_segments(4) {
                return Ok(());
            }
            for (a, b) in ranges {
                if a == b {
                    continue;
                }
                let (source_start, source_end) = match source_strand {
                    Strand::Top => (a, b),
                    Strand::Bottom => (n - b, n - a),
                };
                let pending = PendingSegment {
                    start: cursor,
                    end: cursor + (b - a) as i64,
                    input: e.input,
                    strand: source_strand,
                    source_start,
                    source_end,
                };
                match output_strand {
                    Strand::Top => self.pending.top.push(pending),
                    Strand::Bottom => self.pending.bottom.push(pending),
                }
                cursor += (b - a) as i64;
            }
            let expected = output_end as i64 + if reverse { -start_shift } else { end_shift };
            if cursor != expected {
                return Err(());
            }
        }
        let exit = if reverse { e.a } else { e.b };
        let Some(&entry) = graph.joins.get(&exit) else {
            return Ok(());
        };
        let Some((hit, _)) = graph.port_hit.get(&exit) else {
            return Ok(());
        };
        let (to_hit, _) = graph.port_hit.get(&entry).ok_or(())?;
        if hit.subtype != to_hit.subtype {
            return Err(());
        }
        if !self.charge_bonds(2) {
            return Ok(());
        }
        let next_edge = graph
            .edges
            .get(*graph.node_edge.get(&entry).ok_or(())?)
            .ok_or(())?;
        let next_reverse = entry == next_edge.b;
        for output_strand in [Strand::Top, Strand::Bottom] {
            let from_strand = if reverse {
                output_strand.other()
            } else {
                output_strand
            };
            let to_strand = if next_reverse {
                output_strand.other()
            } else {
                output_strand
            };
            let from_r = if reverse { e.start } else { e.end };
            let to_r = if next_reverse {
                next_edge.end
            } else {
                next_edge.start
            };
            let from = endpoint(
                inputs,
                e.input,
                from_strand,
                from_r as i64 + shift(graph, exit, from_strand),
            )?;
            let to = endpoint(
                inputs,
                next_edge.input,
                to_strand,
                to_r as i64 + shift(graph, entry, to_strand),
            )?;
            let position = output_end as i64
                + if reverse {
                    -shift(graph, exit, from_strand)
                } else {
                    shift(graph, exit, from_strand)
                };
            let bond = if output_strand == Strand::Top {
                PendingBond {
                    position,
                    from,
                    to,
                    subtype: hit.subtype,
                }
            } else {
                PendingBond {
                    position,
                    from: to,
                    to: from,
                    subtype: hit.subtype,
                }
            };
            match output_strand {
                Strand::Top => self.pending.top_bonds.push(bond),
                Strand::Bottom => self.pending.bottom_bonds.push(bond),
            }
        }
        Ok(())
    }
    pub(super) fn finish_product(&mut self, index: usize, product: &Product) {
        if self.failure.is_some() {
            return;
        }
        let n = product.molecule.sequence.len();
        let circular = product.molecule.topology == Topology::Circular;
        let pending = std::mem::take(&mut self.pending);
        let normalize = |segments: Vec<PendingSegment>, strand| -> Result<Vec<Segment>, ()> {
            let mut out = Vec::new();
            for p in segments {
                if p.source_end.checked_sub(p.source_start) != usize::try_from(p.end - p.start).ok()
                {
                    return Err(());
                }
                let (start, end) = if strand == Strand::Top {
                    (p.start, p.end)
                } else {
                    (n as i64 - p.end, n as i64 - p.start)
                };
                if !circular && (start < 0 || end > n as i64) {
                    return Err(());
                }
                let a = start.rem_euclid(n as i64) as usize;
                let length = (end - start) as usize;
                let first = length.min(n - a);
                for (dest_start, source_start, len) in [
                    (a, p.source_start, first),
                    (0, p.source_start + first, length - first),
                ] {
                    if len > 0 {
                        out.push(Segment {
                            output_start: dest_start,
                            output_end: dest_start + len,
                            input: p.input,
                            source_strand: p.strand,
                            source_start,
                            source_end: source_start + len,
                        });
                    }
                }
            }
            out.sort_by_key(|p| p.output_start);
            Ok(out)
        };
        let bonds = |pending: Vec<PendingBond>, strand| -> Result<Vec<ExchangeBond>, ()> {
            pending
                .into_iter()
                .map(|p| {
                    let position = if strand == Strand::Top {
                        p.position
                    } else {
                        n as i64 - p.position
                    };
                    if !circular && (position <= 0 || position >= n as i64) {
                        return Err(());
                    }
                    Ok(ExchangeBond {
                        output_boundary: if circular {
                            position.rem_euclid(n as i64) as usize
                        } else {
                            position as usize
                        },
                        from: p.from,
                        to: p.to,
                        subtype: p.subtype,
                    })
                })
                .collect()
        };
        let result = (|| {
            Ok::<_, ()>(ProductMap {
                product_index: index,
                product_revision: product.molecule.revision(),
                top: normalize(pending.top, Strand::Top)?,
                bottom: normalize(pending.bottom, Strand::Bottom)?,
                top_bonds: bonds(pending.top_bonds, Strand::Top)?,
                bottom_bonds: bonds(pending.bottom_bonds, Strand::Bottom)?,
            })
        })();
        match result {
            Ok(p) => self.products.push(p),
            Err(()) => self.fail(Unavailable::UnsupportedGeometry),
        }
    }
}
fn shift(graph: &Graph, port: usize, strand: Strand) -> i64 {
    match graph.port_hit.get(&port) {
        Some((hit, _)) => match (strand, hit.reverse) {
            (Strand::Top, true) => -7,
            (Strand::Bottom, false) => 7,
            _ => 0,
        },
        None => 0,
    }
}
fn endpoint(inputs: &[Input], input: usize, strand: Strand, r: i64) -> Result<Endpoint, ()> {
    let m = inputs.get(input).ok_or(())?;
    let n = m.molecule.sequence.len() as i64;
    let r = if m.molecule.topology == Topology::Circular {
        r.rem_euclid(n)
    } else if (0..=n).contains(&r) {
        r
    } else {
        return Err(());
    };
    let boundary = if strand == Strand::Top { r } else { n - r };
    Ok(Endpoint {
        input,
        strand,
        boundary: if m.molecule.topology == Topology::Circular {
            boundary.rem_euclid(n) as usize
        } else {
            boundary as usize
        },
    })
}
fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => 0,
    }
}
fn audit(inputs: &[Input], products: &[Product], maps: &[ProductMap]) -> bool {
    if products.len() != maps.len() {
        return false;
    }
    let mut intervals = Vec::new();
    for (index, (product, map)) in products.iter().zip(maps).enumerate() {
        let n = product.molecule.sequence.len();
        if map.product_index != index {
            return false;
        }
        for strand in [Strand::Top, Strand::Bottom] {
            let mut end = 0;
            for segment in map.segments(strand) {
                let Some(input) = inputs.get(segment.input) else {
                    return false;
                };
                let source = input.molecule.sequence.as_str().as_bytes();
                if segment.output_start != end
                    || segment.output_end > n
                    || segment.source_start >= segment.source_end
                    || segment.source_end > source.len()
                    || segment.source_end - segment.source_start
                        != segment.output_end - segment.output_start
                {
                    return false;
                }
                for k in 0..segment.output_end - segment.output_start {
                    let i = segment.source_start + k;
                    let d = segment.output_start + k;
                    let a = if segment.source_strand == Strand::Top {
                        source[i]
                    } else {
                        complement(source[source.len() - 1 - i])
                    };
                    let output = product.molecule.sequence.as_str().as_bytes();
                    let b = if strand == Strand::Top {
                        output[d]
                    } else {
                        complement(output[n - 1 - d])
                    };
                    if a == 0 || a != b {
                        return false;
                    }
                }
                end = segment.output_end;
                intervals.push((
                    segment.input,
                    segment.source_strand as u8,
                    segment.source_start,
                    segment.source_end,
                ));
            }
            if end != n {
                return false;
            }
        }
    }
    intervals.sort_unstable();
    let mut ordinal = 0;
    for (input, source) in inputs.iter().enumerate() {
        for strand in 0..2 {
            let mut end = 0;
            while ordinal < intervals.len()
                && intervals[ordinal].0 == input
                && intervals[ordinal].1 == strand
            {
                let (_, _, a, b) = intervals[ordinal];
                if a != end {
                    return false;
                }
                end = b;
                ordinal += 1;
            }
            if end != source.molecule.sequence.len() {
                return false;
            }
        }
    }
    ordinal == intervals.len()
}

#[cfg(test)]
mod tests;
