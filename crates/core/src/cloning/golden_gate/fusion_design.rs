//! Source-bound signed fusion-placement proposals. Search preserves a frozen
//! independent reference; only explicit materialization invokes PCR/digestion.
use crate::{
    chemistry::{End, Polarity, Terminus},
    cloning::{
        assembly::{
            junction_edit::{self as junction, Intent},
            recipe::{self as assembly_recipe, Preparation},
        },
        golden_gate::{
            junction_edit::{self as gate, Row},
            primers,
        },
        ligation::recipe as ligation_recipe,
        restriction::catalog as catalog_digest,
    },
    planning::plan::PlanInput,
};
use collagene_model::{Error, Molecule, Sequence};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
pub const ENGINE_VERSION: &str = "golden-gate-fusion-design-2";
pub const MAX_ROWS: usize = 32;
pub const MAX_SHIFT: i32 = 128;
pub const MAX_STATES: usize = 100_000;
pub const MAX_CANDIDATES: usize = 256;
pub const MAX_SEARCH_WORK: usize = 20_000_000;
pub const MAX_SCORING_WORK: usize = 20_000_000;
macro_rules! dto {($($t:tt)*)=>{#[derive(Clone,Debug,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($t)*};}
dto! {pub struct Window {pub junction:usize,pub min_shift:i32,pub max_shift:i32}}
dto! {pub struct Constraints {pub reject_palindromes:bool,pub distinct_reverse_complements:bool,pub minimum_hamming:usize}}
impl Default for Constraints {
    fn default() -> Self {
        Self {
            reject_palindromes: true,
            distinct_reverse_complements: true,
            minimum_hamming: 1,
        }
    }
}
dto! {pub struct Limits {pub max_states:usize,pub max_candidates:usize}}
impl Default for Limits {
    fn default() -> Self {
        Self {
            max_states: 10_000,
            max_candidates: 64,
        }
    }
}
dto! {pub struct Request {pub base:gate::Request,pub windows:Vec<Window>,pub constraints:Constraints,pub limits:Limits}}
dto! {
    pub struct Candidate {
        pub id: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, i32, MAX_ROWS>")]
        pub shifts: Vec<i32>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, MAX_ROWS>")]
        pub fusions: Vec<String>,
    }
}
dto! {
    pub struct Selection {
        pub context_revision: String,
        pub candidate_id: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, i32, MAX_ROWS>")]
        pub shifts: Vec<i32>,
    }
}
dto! {pub struct Report {
    pub context_revision:String,pub request:Request,pub original_intent:Intent,
    pub terminal_fusions:Vec<String>,pub candidates:Vec<Candidate>,pub states_examined:usize,
    /// Exhaustion of the declared geometric assignment domain only.
    pub search_complete: bool,
    pub retention: Retention,
    pub feasible_candidates: usize,
    pub candidates_scored: usize,
    /// Conservative admitted geometry/constraint work units, not wall time.
    pub search_work: usize,
    /// Matrix lookups plus bounded score construction/retention work units.
    pub scoring_work: usize,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(feature = "json-schema", schemars(required))]
    pub limit: Option<SearchLimit>,
    pub limits:Vec<String>,pub warnings:Vec<String>,
}}
/// Retention changes which feasible placements are kept, never source geometry.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum Retention {
    Prefix,
    BestScored,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum SearchLimit {
    StateLimit,
    WorkLimit,
    RetentionLimit,
    ScoringLimit,
}

// Intended joining pairs and literal, unpaired physical competitors. Linear
// terminal keys in Report are assembly-top keys; the right physical 5′ end
// therefore has the reverse-complement orientation.
dto! {
    #[derive(PartialEq, Eq)]
    pub struct EndScope {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 32>")]
        pub intended_junctions: Vec<String>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 256>")]
        pub physical_competitors: Vec<String>,
    }
}
pub(crate) fn candidate_end_scope(
    report: &Report,
    candidate: &Candidate,
) -> Result<EndScope, Error> {
    candidate_scope(
        candidate,
        &report.terminal_fusions,
        report.request.base.base.circular,
    )
}
pub(crate) fn candidate_scope(
    candidate: &Candidate,
    terminals: &[String],
    circular: bool,
) -> Result<EndScope, Error> {
    Ok(EndScope {
        intended_junctions: candidate.fusions.clone(),
        physical_competitors: if circular {
            Vec::new()
        } else {
            if terminals.len() != 2 {
                return Err(bad("linear terminal end count changed"));
            }
            vec![terminals[0].clone(), rc(&terminals[1])?]
        },
    })
}
/// Read-only scope extraction, never a fresh scientific receipt or a default
/// candidate selection. Imported reports must still be recomputed for authority.
pub fn end_scope(report: &Report, candidate_id: &str) -> Result<EndScope, Error> {
    report.validate_binding(&report.context_revision)?;
    let candidate = report
        .candidates
        .iter()
        .find(|c| c.id == candidate_id)
        .ok_or_else(|| bad("explicit candidate is not retained"))?;
    candidate_end_scope(report, candidate)
}
dto! {pub struct Placement {pub role:String,pub input_id:String,pub start:usize,pub end:usize,pub reverse:bool,pub prefix:String,pub suffix:String,pub oriented_top:String}}
dto! {pub struct Materialized {
    pub context_revision:String,pub parent_context:String,pub request:Request,pub selection:Selection,
    pub candidate:Candidate,pub original_intent:Intent,pub terminal_fusions:Vec<String>,
    pub recipe:ligation_recipe::Recipe,pub designs:Vec<Option<primers::Row>>,pub placements:Vec<Placement>,pub warnings:Vec<String>,
}}
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("Golden Gate fusion placement: {s}"))
}
fn hex(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
fn dna(s: &str) -> bool {
    s.bytes().all(|b| b"ACGT".contains(&b))
}
fn rc(s: &str) -> Result<String, Error> {
    if s.is_empty() {
        Ok(String::new())
    } else {
        Ok(Sequence::dna(s)?.reverse_complement()?.as_str().into())
    }
}
fn shape(r: &Request) -> Result<usize, Error> {
    let k = gate::dimensions(&r.base)?;
    let n = r.base.rows.len();
    let count = n - 1 + usize::from(r.base.base.circular);
    if n > MAX_ROWS
        || r.windows.len() > count
        || r.limits.max_states == 0
        || r.limits.max_states > MAX_STATES
        || r.limits.max_candidates == 0
        || r.limits.max_candidates > MAX_CANDIDATES
        || r.constraints.minimum_hamming > k
    {
        return Err(bad("invalid bounded search policy"));
    }
    let mut seen = BTreeSet::new();
    for w in &r.windows {
        if w.junction >= count
            || !seen.insert(w.junction)
            || w.min_shift > w.max_shift
            || w.min_shift < -MAX_SHIFT
            || w.max_shift > MAX_SHIFT
        {
            return Err(bad("invalid or duplicate signed placement window"));
        }
    }
    crate::encoding::bounded_json::hash(r)?;
    Ok(k)
}
/// Borrowed bounds before input copies, hashing, source scans or native preparation.
pub fn preflight(inputs: &[(&str, &Molecule)], r: &Request) -> Result<(), Error> {
    shape(r)?;
    // Fusion preparation does not model independently declared outer termini.
    junction::inserts(&r.base.base, &r.base.edits)?;
    junction::intent_preflight(inputs, &r.base.base, &r.base.edits, None)?;
    let catalog = catalog_digest::browsing_catalog()?;
    let mut retained = Vec::new();
    let mut work = 0usize;
    for row in &r.base.rows {
        match row {
            Row::Retain(row) => {
                gate::retained_pin(row, &catalog, r.base.enzyme)?;
                retained.push(row.source.clone());
            }
            Row::DesignPcr {
                input_id,
                forward_length,
                reverse_length,
                ..
            } => {
                let m = inputs
                    .iter()
                    .find(|(id, _)| *id == input_id)
                    .map(|(_, m)| *m)
                    .ok_or_else(|| bad("missing explicitly bound original"))?;
                primers::physical_source(m)?;
                if !dna(m.sequence.as_str()) {
                    return Err(bad("selected PCR source requires concrete original DNA"));
                }
                work = work
                    .checked_add(
                        m.sequence
                            .len()
                            .checked_add(800)
                            .and_then(|n| n.checked_mul((forward_length + reverse_length + 32) * 8))
                            .ok_or(Error::TooLarge)?,
                    )
                    .filter(|n| *n <= 100_000_000)
                    .ok_or(Error::TooLarge)?;
            }
        }
    }
    if !retained.is_empty() {
        assembly_recipe::preparation_rows_preflight(inputs, &r.base.base.name, &retained)?;
    }
    crate::encoding::bounded_json::hash(&(inputs, r))?;
    Ok(())
}
fn pins(inputs: &[PlanInput]) -> Result<Vec<(&str, &str)>, Error> {
    if inputs.is_empty() || inputs.len() > MAX_ROWS {
        return Err(Error::TooLarge);
    }
    for i in inputs {
        if !hex(&i.revision) || i.revision != i.molecule.revision() {
            return Err(bad("original input revision changed"));
        }
    }
    Ok(inputs
        .iter()
        .map(|i| (i.id.as_str(), i.revision.as_str()))
        .collect())
}
pub fn inspect_revision(inputs: &[PlanInput], r: &Request) -> Result<String, Error> {
    if inputs.is_empty() || inputs.len() > MAX_ROWS {
        return Err(Error::TooLarge);
    }
    preflight(
        &inputs
            .iter()
            .map(|i| (i.id.as_str(), &i.molecule))
            .collect::<Vec<_>>(),
        r,
    )?;
    crate::encoding::bounded_json::hash(&(ENGINE_VERSION, pins(inputs)?, r))
}
fn from_intent(intent: &Intent, r: &Request) -> Result<String, Error> {
    intent.validate_binding(&intent.context_revision)?;
    if crate::encoding::bounded_json::hash(&intent.base_request)?
        != crate::encoding::bounded_json::hash(&r.base.base)?
        || intent.edits != r.base.edits
    {
        return Err(bad("original independent intent changed"));
    }
    let raw = intent
        .target
        .metadata
        .get("assembly_junction_edit:inputs")
        .filter(|s| s.len() <= 16_384)
        .ok_or_else(|| bad("missing original revision pins"))?;
    let pins: Vec<(String, String)> =
        serde_json::from_str(raw).map_err(|_| bad("invalid source pins"))?;
    if pins.is_empty()
        || pins.len() > MAX_ROWS
        || pins
            .iter()
            .any(|(id, rev)| id.is_empty() || id.len() > 128 || !hex(rev))
    {
        return Err(bad("invalid bounded source pins"));
    }
    crate::encoding::bounded_json::hash(&(ENGINE_VERSION, pins, r))
}
#[derive(Clone)]
pub(crate) struct Geometry {
    pub start: i64,
    pub end: i64,
    pub core_start: i64,
    pub core_end: i64,
}
/// Borrowed placement facts shared by original-reference design and actual
/// native producer bindings. These are not an executable/persisted stage graph.
pub(crate) struct LayoutRow {
    pub start: i64,
    pub end: i64,
    pub core_start: i64,
    pub core_end: i64,
    pub reverse: bool,
    pub primer_encoded_suffix: usize,
    pub primer_lengths: Option<(usize, usize)>,
}
pub(crate) struct Layout<'a> {
    pub sequence: &'a str,
    pub circular: bool,
    pub rows: &'a [LayoutRow],
    pub tail_overhead: usize,
    pub overhang_length: usize,
}
pub(crate) fn bound_geometries(
    layout: &Layout<'_>,
    shifts: &[i32],
) -> Result<Option<Vec<Geometry>>, Error> {
    let n = layout.rows.len();
    if n == 0 || n > MAX_ROWS || shifts.len() != n - 1 + usize::from(layout.circular) {
        return Err(bad("wrong bounded ordered junction count"));
    }
    let k = layout.overhang_length;
    if !matches!(k, 3 | 4) {
        return Err(bad("unsupported placement overhang length"));
    }
    let mut result = Vec::with_capacity(n);
    for (i, row) in layout.rows.iter().enumerate() {
        let incoming = if i > 0 {
            shifts[i - 1]
        } else if layout.circular {
            shifts[n - 1]
        } else {
            0
        };
        let outgoing = if i + 1 < n || layout.circular {
            shifts[i]
        } else {
            0
        };
        let start = row
            .start
            .checked_add(i64::from(incoming))
            .ok_or(Error::TooLarge)?;
        let end = row
            .end
            .checked_add(i64::from(outgoing))
            .ok_or(Error::TooLarge)?;
        let cs = start.max(row.core_start);
        let ce = end.min(row.core_end);
        if end <= start || ce <= cs || cs - start > 200 || end - ce > 200 {
            return Ok(None);
        }
        if !layout.circular && (start < 0 || end > layout.sequence.len() as i64) {
            return Ok(None);
        }
        match row.primer_lengths {
            None => {
                if start != row.start || end != row.end {
                    return Ok(None);
                }
            }
            Some((forward_length, reverse_length)) => {
                let core = (ce - cs) as usize;
                let annealed = core.checked_sub(row.primer_encoded_suffix);
                if core <= k || annealed.is_none_or(|a| a < forward_length + reverse_length) {
                    return Ok(None);
                }
                let prefix = (cs - start) as usize;
                let suffix = (end - ce) as usize;
                let (ft, rt) = if row.reverse {
                    (k + suffix, row.primer_encoded_suffix + prefix)
                } else {
                    (prefix, k + suffix)
                };
                if forward_length + layout.tail_overhead + ft > 200
                    || reverse_length + layout.tail_overhead + rt > 200
                {
                    return Ok(None);
                }
            }
        }
        result.push(Geometry {
            start,
            end,
            core_start: cs,
            core_end: ce,
        });
    }
    Ok(Some(result))
}
fn geometries(
    intent: &Intent,
    r: &Request,
    shifts: &[i32],
    k: usize,
) -> Result<Option<Vec<Geometry>>, Error> {
    if shifts.len() != r.base.rows.len() - 1 + usize::from(r.base.base.circular) {
        return Err(bad("wrong ordered junction count"));
    }
    for (i, shift) in shifts.iter().enumerate() {
        let bounds = r
            .windows
            .iter()
            .find(|w| w.junction == i)
            .map(|w| (w.min_shift, w.max_shift))
            .unwrap_or((0, 0));
        if *shift < bounds.0 || *shift > bounds.1 {
            return Err(bad("candidate exceeds declared placement windows"));
        }
    }
    let rows = intent
        .adjusted_fragments
        .iter()
        .zip(&r.base.rows)
        .enumerate()
        .map(|(index, (fragment, row))| {
            let f = fragment.reference_fragment()?;
            let old = &intent.fragments[index];
            Ok(LayoutRow {
                start: old.output_start as i64,
                end: old.output_end as i64,
                core_start: old.output_start as i64,
                core_end: old.output_start as i64 + (f.end - f.start) as i64,
                reverse: f.reverse,
                primer_encoded_suffix: if f.reverse { k } else { 0 },
                primer_lengths: match row {
                    Row::Retain(_) => None,
                    Row::DesignPcr {
                        forward_length,
                        reverse_length,
                        ..
                    } => Some((*forward_length, *reverse_length)),
                },
            })
        })
        .collect::<Result<Vec<_>, Error>>()?;
    bound_geometries(
        &Layout {
            sequence: intent.target.sequence.as_str(),
            circular: r.base.base.circular,
            rows: &rows,
            tail_overhead: r.base.clamp.len()
                + r.base.enzyme.profile().recognition.len()
                + r.base.spacer.len(),
            overhang_length: k,
        },
        shifts,
    )
}
fn slice(intent: &Intent, start: i64, end: i64) -> Result<String, Error> {
    bound_slice(
        intent.target.sequence.as_str(),
        intent.base_request.circular,
        start,
        end,
    )
}
pub(crate) fn bound_slice(
    sequence: &str,
    circular: bool,
    start: i64,
    end: i64,
) -> Result<String, Error> {
    let bytes = sequence.as_bytes();
    let len = end
        .checked_sub(start)
        .filter(|n| *n >= 0 && *n <= bytes.len() as i64)
        .ok_or_else(|| bad("placement exceeds one intended turn"))? as usize;
    if !circular && (start < 0 || end > bytes.len() as i64) {
        return Err(bad("linear placement crosses a free end"));
    }
    if bytes.is_empty() {
        return Err(bad("empty independent target"));
    }
    let start = start.rem_euclid(bytes.len() as i64) as usize;
    Ok((0..len)
        .map(|i| bytes[(start + i) % bytes.len()] as char)
        .collect())
}
fn fusions(intent: &Intent, r: &Request, g: &[Geometry], k: usize) -> Result<Vec<String>, Error> {
    (0..r.base.rows.len() - 1 + usize::from(r.base.base.circular))
        .map(|i| {
            let next = &g[(i + 1) % g.len()];
            slice(intent, next.start, next.start + k as i64)
        })
        .collect()
}
#[cfg(not(target_arch = "wasm32"))]
fn fixed(
    inputs: &[PlanInput],
    r: &Request,
    intent: &Intent,
    k: usize,
) -> Result<(Vec<Option<(End, End)>>, Vec<String>), Error> {
    let rows = r
        .base
        .rows
        .iter()
        .enumerate()
        .filter_map(|(i, row)| {
            if let Row::Retain(row) = row {
                Some((i, row.clone()))
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let mut ends = vec![None; r.base.rows.len()];
    if !rows.is_empty() {
        let recipe = ligation_recipe::Recipe {
            standard: None,
            name: r.base.base.name.clone(),
            fragments: rows.iter().map(|(_, r)| r.clone()).collect(),
            circular: false,
            allow_nicked: r.base.allow_nicked,
        };
        // Only unchanged manual preparations run here, once outside the search loop.
        // The final-only target assessment of this partial recipe is not consumed.
        let preview = ligation_recipe::preview(
            inputs,
            &intent.target,
            &recipe,
            crate::cloning::assembly::recipe::CleavagePolicy::PositionalChecked,
        )?;
        for ((original, _), physical) in rows.iter().zip(&preview.physical) {
            let pair = physical
                .as_ref()
                .and_then(|p| p.ends.clone())
                .ok_or_else(|| bad("retained preparation has no established fixed ends"))?;
            if [&pair.0, &pair.1].iter().any(|e| {
                e.polarity != Polarity::FivePrime || e.overhang.len() != k || !dna(&e.overhang)
            }) {
                return Err(bad(
                    "retained preparation is outside the chosen cohesive-end geometry; it is not silently repaired",
                ));
            }
            ends[*original] = Some(pair);
        }
        if rows.iter().any(|(i, _)| ends[*i].is_none()) {
            return Err(bad(
                "retained preparation failed before fixed ends were established",
            ));
        }
    }
    let terminal = if r.base.base.circular {
        vec![]
    } else {
        let left = if let Some((left, _)) = &ends[0] {
            left.overhang.clone()
        } else {
            slice(intent, 0, k as i64)?
        };
        let last = ends.len() - 1;
        let right = if let Some((_, right)) = &ends[last] {
            rc(&right.overhang)?
        } else {
            r.base
                .terminal_right_overhang
                .clone()
                .ok_or_else(|| bad("linear PCR row needs its explicit terminal fusion"))?
        };
        vec![left, right]
    };
    Ok((ends, terminal))
}
pub(crate) fn compatible(
    keys: &[String],
    terminals: &[String],
    policy: &Constraints,
) -> Result<bool, Error> {
    let all = keys.iter().chain(terminals).collect::<Vec<_>>();
    for (i, key) in all.iter().enumerate() {
        let reverse = rc(key)?;
        if policy.reject_palindromes && key.as_str() == reverse {
            return Ok(false);
        }
        for other in all.iter().take(i) {
            let other_reverse = rc(other)?;
            if policy.distinct_reverse_complements
                && (key.as_str() == other.as_str() || key.as_str() == other_reverse)
            {
                return Ok(false);
            }
            let distance = key
                .bytes()
                .zip(other.bytes())
                .filter(|(a, b)| a != b)
                .count()
                .min(
                    key.bytes()
                        .zip(other_reverse.bytes())
                        .filter(|(a, b)| a != b)
                        .count(),
                );
            if distance < policy.minimum_hamming {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
fn identity(
    context: &str,
    shifts: &[i32],
    fusions: &[String],
    terminal: &[String],
) -> Result<String, Error> {
    crate::encoding::bounded_json::hash(&(
        ENGINE_VERSION,
        "candidate",
        context,
        shifts,
        fusions,
        terminal,
    ))
}
fn advance(values: &mut [usize], domains: &[Vec<i32>]) -> bool {
    for i in (0..values.len()).rev() {
        if values[i] + 1 < domains[i].len() {
            values[i] += 1;
            return true;
        }
        values[i] = 0;
    }
    false
}
fn domains(r: &Request) -> Vec<Vec<i32>> {
    let count = r.base.rows.len() - 1 + usize::from(r.base.base.circular);
    let mut domains = vec![vec![0]; count];
    for window in &r.windows {
        domains[window.junction] = (window.min_shift..=window.max_shift).collect();
    }
    for (index, domain) in domains.iter_mut().enumerate() {
        if matches!(&r.base.rows[index], Row::Retain(_))
            || matches!(
                &r.base.rows[(index + 1) % r.base.rows.len()],
                Row::Retain(_)
            )
        {
            domain.retain(|shift| *shift == 0);
        }
        domain.sort_by_key(|shift| (shift.unsigned_abs(), *shift < 0));
    }
    domains
}
pub(crate) fn layout_work(
    rows: usize,
    circular: bool,
    k: usize,
    terminal_count: usize,
) -> Result<usize, Error> {
    if rows == 0 || rows > MAX_ROWS || !matches!(k, 3 | 4) || terminal_count > 2 {
        return Err(Error::TooLarge);
    }
    let keys = rows - 1 + usize::from(circular) + terminal_count;
    keys.checked_mul(keys + 1)
        .and_then(|n| n.checked_mul(k * 4))
        .and_then(|n| n.checked_add(rows * 32))
        .ok_or(Error::TooLarge)
}
fn placement_work(r: &Request, k: usize, terminal_count: usize) -> Result<usize, Error> {
    layout_work(r.base.rows.len(), r.base.base.circular, k, terminal_count)
}
fn candidate(
    context: &str,
    intent: &Intent,
    request: &Request,
    shifts: &[i32],
    k: usize,
    fixed: &[Option<(End, End)>],
    terminal: &[String],
) -> Result<Option<Candidate>, Error> {
    if shifts.len() != request.base.rows.len() - 1 + usize::from(request.base.base.circular) {
        return Err(bad("wrong ordered junction count"));
    }
    // This explicit invariant also applies to single-placement selections which
    // never enter the enumerator. Manual preparation is not a movable domain.
    for (index, shift) in shifts.iter().enumerate() {
        if *shift != 0
            && (matches!(&request.base.rows[index], Row::Retain(_))
                || matches!(
                    &request.base.rows[(index + 1) % request.base.rows.len()],
                    Row::Retain(_)
                ))
        {
            return Err(bad("manual preparation requires zero adjacent shifts"));
        }
    }
    let Some(geometry) = geometries(intent, request, shifts, k)? else {
        return Ok(None);
    };
    let keys = fusions(intent, request, &geometry, k)?;
    for (index, ends) in fixed.iter().enumerate() {
        if let Some((left, right)) = ends {
            let incoming = if index > 0 {
                Some(&keys[index - 1])
            } else if request.base.base.circular {
                keys.last()
            } else {
                None
            };
            if incoming.is_some_and(|key| key != &left.overhang)
                || keys
                    .get(index)
                    .is_some_and(|key| rc(key).ok().as_ref() != Some(&right.overhang))
            {
                return Ok(None);
            }
        }
    }
    if !compatible(&keys, terminal, &request.constraints)? {
        return Ok(None);
    }
    Ok(Some(Candidate {
        id: identity(context, shifts, &keys, terminal)?,
        shifts: shifts.to_vec(),
        fusions: keys,
    }))
}
impl Selection {
    /// Cheap source-context/domain admission for revision and UI callbacks.
    /// Actual geometry, fixed native ends and candidate ID are checked by the
    /// worker's single-placement materializer, never inferred by this method.
    fn validate_shape(&self, request: &Request, context: &str) -> Result<(), Error> {
        if self.context_revision != context
            || !hex(&self.candidate_id)
            || self.shifts.len()
                != request.base.rows.len() - 1 + usize::from(request.base.base.circular)
        {
            return Err(bad("selection source/request/shift shape changed"));
        }
        for (index, shift) in self.shifts.iter().enumerate() {
            let (minimum, maximum) = request
                .windows
                .iter()
                .find(|window| window.junction == index)
                .map(|window| (window.min_shift, window.max_shift))
                .unwrap_or((0, 0));
            if *shift < minimum
                || *shift > maximum
                || (*shift != 0
                    && (matches!(&request.base.rows[index], Row::Retain(_))
                        || matches!(
                            &request.base.rows[(index + 1) % request.base.rows.len()],
                            Row::Retain(_)
                        )))
            {
                return Err(bad(
                    "selected shifts exceed declared or fixed manual domains",
                ));
            }
        }
        Ok(())
    }
}
struct NativeSearch {
    context_revision: String,
    intent: Intent,
    fixed: Vec<Option<(End, End)>>,
    terminal: Vec<String>,
    k: usize,
}
#[cfg(not(target_arch = "wasm32"))]
impl NativeSearch {
    fn new(inputs: &[PlanInput], request: &Request) -> Result<Self, Error> {
        let context_revision = inspect_revision(inputs, request)?;
        let k = shape(request)?;
        let intent = junction::build_intent(inputs, &request.base.base, &request.base.edits, None)?;
        if !dna(intent.target.sequence.as_str()) {
            return Err(bad(
                "fusion proposals require concrete independent intended DNA",
            ));
        }
        let (fixed, terminal) = fixed(inputs, request, &intent, k)?;
        Ok(Self {
            context_revision,
            intent,
            fixed,
            terminal,
            k,
        })
    }
    fn selected(&self, request: &Request, selection: &Selection) -> Result<Candidate, Error> {
        selection.validate_shape(request, &self.context_revision)?;
        let selected = candidate(
            &self.context_revision,
            &self.intent,
            request,
            &selection.shifts,
            self.k,
            &self.fixed,
            &self.terminal,
        )?
        .ok_or_else(|| bad("selected placement violates current source geometry or constraints"))?;
        if selected.id != selection.candidate_id {
            return Err(bad("selected shifts and candidate identity differ"));
        }
        Ok(selected)
    }
}
pub(crate) enum Visit {
    Continue { scored: bool, work: usize },
    ScoringLimit,
}
/// One assignment/geometry kernel. The score owner receives each feasible
/// candidate once and must admit its work before performing its bounded score.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn search(
    inputs: &[PlanInput],
    request: &Request,
    retention: Retention,
    mut visit: impl FnMut(Candidate, &[String], usize, &mut Vec<Candidate>) -> Result<Visit, Error>,
) -> Result<Report, Error> {
    let native = NativeSearch::new(inputs, request)?;
    let domains = domains(request);
    let impossible = domains.iter().any(Vec::is_empty);
    let mut indices = vec![0; domains.len()];
    let mut candidates = Vec::new();
    let mut states = 0usize;
    let mut work = 0usize;
    let mut scoring_work = 0usize;
    let mut feasible_candidates = 0usize;
    let mut candidates_scored = 0usize;
    let mut complete = impossible;
    let mut limit = None;
    let charge = placement_work(request, native.k, native.terminal.len())?;
    while !impossible {
        if states >= request.limits.max_states {
            limit = Some(SearchLimit::StateLimit);
            break;
        }
        if work.checked_add(charge).is_none_or(|n| n > MAX_SEARCH_WORK) {
            limit = Some(SearchLimit::WorkLimit);
            break;
        }
        let shifts = domains
            .iter()
            .zip(&indices)
            .map(|(domain, index)| domain[*index])
            .collect::<Vec<_>>();
        states += 1;
        work += charge;
        let mut scoring_limited = false;
        if let Some(candidate) = candidate(
            &native.context_revision,
            &native.intent,
            request,
            &shifts,
            native.k,
            &native.fixed,
            &native.terminal,
        )? {
            feasible_candidates += 1;
            match visit(
                candidate,
                &native.terminal,
                MAX_SCORING_WORK - scoring_work,
                &mut candidates,
            )? {
                Visit::Continue { scored, work } => {
                    scoring_work = scoring_work
                        .checked_add(work)
                        .filter(|n| *n <= MAX_SCORING_WORK)
                        .ok_or(Error::TooLarge)?;
                    candidates_scored += usize::from(scored);
                }
                Visit::ScoringLimit => scoring_limited = true,
            }
        }
        let more = advance(&mut indices, &domains);
        if scoring_limited {
            complete = !more;
            limit = Some(SearchLimit::ScoringLimit);
            break;
        }
        if !more {
            complete = true;
            break;
        }
        if retention == Retention::Prefix && candidates.len() >= request.limits.max_candidates {
            limit = Some(SearchLimit::RetentionLimit);
            break;
        }
    }
    let limits = limit.map(|kind| match kind {
        SearchLimit::StateLimit => "Declared assignment limit reached; unexamined placements remain.",
        SearchLimit::WorkLimit => "Geometry/constraint work limit reached; unexamined placements remain.",
        SearchLimit::RetentionLimit => "Unranked prefix retention limit reached; further placements were not searched.",
        SearchLimit::ScoringLimit => "Scoring work limit reached before a feasible placement could be scored; no complete ranked-domain claim.",
    }.to_owned()).into_iter().collect();
    let report = Report {
        context_revision: native.context_revision.clone(),
        request: request.clone(),
        original_intent: native.intent,
        terminal_fusions: native.terminal,
        candidates,
        states_examined: states,
        search_complete: complete,
        retention,
        feasible_candidates,
        candidates_scored,
        search_work: work,
        scoring_work,
        limit,
        limits,
        warnings: vec![
            "Signed placements preserve independently declared intended DNA. Copied flanks are explicit primer-introduced bases, not inherited source-coordinate annotations.".into(),
            "Palindrome, reverse-complement and Hamming rules are mathematical constraints, not measured fidelity, reaction yield or exhaustive mixture uniqueness. Linear free cohesive ends remain actual singleton competitors.".into(),
            "Search does not establish PCR uniqueness or cleavage. Materialize one explicit shift/identity selection, then freshly verify its physical recipe against the independent target.".into(),
            "Manual rows fix adjacent domains to zero. Geometry work is conservatively charged per evaluated assignment; score work separately admits matrix lookups plus bounded score construction/retention.".into(),
        ],
    };
    report.validate_binding(&native.context_revision)?;
    Ok(report)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn inspect(inputs: &[PlanInput], request: &Request) -> Result<Report, Error> {
    search(
        inputs,
        request,
        Retention::Prefix,
        |candidate, _, _, retained| {
            retained.push(candidate);
            Ok(Visit::Continue {
                scored: false,
                work: 0,
            })
        },
    )
}
fn selected_revision(parent: &str, selection: &Selection) -> Result<String, Error> {
    crate::encoding::bounded_json::hash(&(ENGINE_VERSION, "materialize", parent, selection))
}
pub fn materialize_revision(
    inputs: &[PlanInput],
    r: &Request,
    s: &Selection,
) -> Result<String, Error> {
    let parent = inspect_revision(inputs, r)?;
    s.validate_shape(r, &parent)?;
    selected_revision(&parent, s)
}
fn placements(
    intent: &Intent,
    r: &Request,
    shifts: &[i32],
    k: usize,
) -> Result<Vec<Placement>, Error> {
    let geometry = geometries(intent, r, shifts, k)?
        .ok_or_else(|| bad("placement no longer preserves its original source cores"))?;
    intent
        .adjusted_fragments
        .iter()
        .zip(geometry)
        .enumerate()
        .map(|(i, (original, g))| {
            let original = original.reference_fragment()?;
            let old = &intent.fragments[i];
            let left = (g.core_start - old.output_start as i64) as usize;
            let right = (old.output_start + (original.end - original.start)) as i64 - g.core_end;
            let mut start = original.start
                + if original.reverse {
                    right as usize
                } else {
                    left
                };
            let mut end = original.end
                - if original.reverse {
                    left
                } else {
                    right as usize
                };
            let n = old.source_length;
            if start >= n {
                start -= n;
                end -= n;
            }
            Ok(Placement {
                role: original.role.clone(),
                input_id: original.input_id.clone(),
                start,
                end,
                reverse: original.reverse,
                prefix: slice(intent, g.start, g.core_start)?,
                suffix: slice(intent, g.core_end, g.end)?,
                oriented_top: slice(intent, g.start, g.end)?,
            })
        })
        .collect()
}
#[cfg(not(target_arch = "wasm32"))]
pub fn materialize(
    inputs: &[PlanInput],
    r: &Request,
    s: &Selection,
) -> Result<Materialized, Error> {
    let native = NativeSearch::new(inputs, r)?;
    let candidate = native.selected(r, s)?;
    let context_revision = selected_revision(&native.context_revision, s)?;
    let placed = placements(&native.intent, r, &candidate.shifts, native.k)?;
    let catalog = catalog_digest::builtin_catalog()?;
    let selection = catalog_digest::select(
        &catalog,
        &[r.base.enzyme.profile().name.to_ascii_lowercase()],
    )?;
    let enzymes = selection.assumed_cleavage_enzymes(&catalog)?;
    let specs = placed
        .iter()
        .enumerate()
        .filter_map(|(i, p)| {
            if let Row::DesignPcr {
                forward_length,
                reverse_length,
                ..
            } = &r.base.rows[i]
            {
                Some(primers::Fragment {
                    role: p.role.clone(),
                    input_id: p.input_id.clone(),
                    start: p.start,
                    end: p.end,
                    reverse: p.reverse,
                    forward_length: *forward_length,
                    reverse_length: *reverse_length,
                    right_overhang: candidate
                        .fusions
                        .get(i)
                        .cloned()
                        .unwrap_or_else(|| native.terminal[1].clone()),
                })
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    let template = primers::Request {
        name: r.base.base.name.clone(),
        fragments: specs,
        enzyme: r.base.enzyme,
        clamp: r.base.clamp.clone(),
        spacer: r.base.spacer.clone(),
    };
    let mut designs = Vec::new();
    let mut fragments = Vec::new();
    for (i, (row, p)) in r.base.rows.iter().zip(&placed).enumerate() {
        match row {
            Row::Retain(row) => {
                fragments.push(row.clone());
                designs.push(None);
            }
            Row::DesignPcr { .. } => {
                let original = inputs
                    .iter()
                    .find(|v| v.id == p.input_id)
                    .ok_or_else(|| bad("selected source unavailable"))?;
                let spec = template
                    .fragments
                    .iter()
                    .find(|f| f.role == p.role)
                    .ok_or_else(|| bad("selected role unavailable"))?;
                let (fragment, evidence) = primers::design_row_with_flanks(
                    original, &template, spec, &p.prefix, &p.suffix, &selection, &enzymes,
                )?;
                if evidence.oriented_top != p.oriented_top {
                    return Err(bad(
                        "fresh physical preparation differs from the frozen independent placement",
                    ));
                }
                fragments.push(ligation_recipe::Fragment {
                    source: fragment,
                    treatment: None,
                });
                designs.push(Some(evidence));
            }
        }
        let _ = i;
    }
    let recipe = ligation_recipe::Recipe {
        standard: None,
        name: r.base.base.name.clone(),
        fragments,
        circular: r.base.base.circular,
        allow_nicked: r.base.allow_nicked,
    };
    ligation_recipe::preflight(inputs, &native.intent.target, &recipe)?;
    let result = Materialized {
        context_revision: context_revision.clone(),
        parent_context: native.context_revision,
        request: r.clone(),
        selection: s.clone(),
        candidate,
        original_intent: native.intent,
        terminal_fusions: native.terminal,
        recipe,
        designs,
        placements: placed,
        warnings: vec!["Explicit placement independently revalidated against current source geometry; retention/ranking does not grant physical or experimental authority.".into()],
    };
    result.validate_binding(&context_revision)?;
    Ok(result)
}
impl Report {
    /// Structural binding only. Imported proposals never authorize native chemistry.
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        let k = shape(&self.request)?;
        let domain_count = domains(&self.request).iter().fold(1usize, |count, domain| {
            count.saturating_mul(domain.len()).min(MAX_STATES + 1)
        });
        let charge = placement_work(&self.request, k, self.terminal_fusions.len())?;
        if !hex(expected)
            || self.context_revision != expected
            || from_intent(&self.original_intent, &self.request)? != expected
            || self.candidates.len() > self.request.limits.max_candidates
            || self.states_examined > self.request.limits.max_states
            || self.states_examined > domain_count
            || self.feasible_candidates > self.states_examined
            || self.candidates_scored > self.feasible_candidates
            || self.search_work > MAX_SEARCH_WORK
            || self.scoring_work > MAX_SCORING_WORK
            || self.search_work
                != self
                    .states_examined
                    .checked_mul(charge)
                    .ok_or(Error::TooLarge)?
            || self.search_complete != (self.states_examined == domain_count)
            || self.limit.is_none() != self.limits.is_empty()
            || self.limits.len() > 1
            || self.terminal_fusions.len()
                != if self.request.base.base.circular {
                    0
                } else {
                    2
                }
            || self
                .terminal_fusions
                .iter()
                .any(|f| f.len() != k || !dna(f))
        {
            return Err(bad("search report binding/counts changed"));
        }
        match self.retention {
            Retention::Prefix => {
                if self.candidates_scored != 0
                    || self.scoring_work != 0
                    || self.feasible_candidates != self.candidates.len()
                    || self.limit == Some(SearchLimit::ScoringLimit)
                {
                    return Err(bad("unranked prefix evidence changed"));
                }
            }
            Retention::BestScored => {
                let unscored = usize::from(self.limit == Some(SearchLimit::ScoringLimit));
                if self.feasible_candidates != self.candidates_scored + unscored
                    || self.candidates.len()
                        != self
                            .candidates_scored
                            .min(self.request.limits.max_candidates)
                    || self.scoring_work < self.candidates_scored
                    || self.limit == Some(SearchLimit::RetentionLimit)
                {
                    return Err(bad("best-found scoring evidence changed"));
                }
            }
        }
        let stop_valid = match self.limit {
            None => self.search_complete,
            Some(SearchLimit::StateLimit) => {
                !self.search_complete && self.states_examined == self.request.limits.max_states
            }
            Some(SearchLimit::WorkLimit) => {
                !self.search_complete
                    && self
                        .search_work
                        .checked_add(charge)
                        .is_none_or(|n| n > MAX_SEARCH_WORK)
            }
            Some(SearchLimit::RetentionLimit) => {
                !self.search_complete && self.candidates.len() == self.request.limits.max_candidates
            }
            Some(SearchLimit::ScoringLimit) => self.feasible_candidates > self.candidates_scored,
        };
        if !stop_valid {
            return Err(bad("search stopping reason contradicts evaluated domain"));
        }
        let mut ids = BTreeSet::new();
        for retained in &self.candidates {
            let rebuilt = candidate(
                expected,
                &self.original_intent,
                &self.request,
                &retained.shifts,
                k,
                &[],
                &self.terminal_fusions,
            )?
            .ok_or_else(|| bad("reported placement is invalid"))?;
            if rebuilt.id != retained.id
                || rebuilt.fusions != retained.fusions
                || !ids.insert(&retained.id)
            {
                return Err(bad("candidate identity/fusion/constraint changed"));
            }
        }
        texts(&self.limits, 8)?;
        texts(&self.warnings, 16)?;
        crate::encoding::bounded_json::hash(self)?;
        Ok(())
    }
}
fn texts(values: &[String], max: usize) -> Result<(), Error> {
    if values.len() > max || values.iter().any(|s| s.len() > 4096) {
        Err(Error::TooLarge)
    } else {
        Ok(())
    }
}
impl Materialized {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        let k = shape(&self.request)?;
        let parent = from_intent(&self.original_intent, &self.request)?;
        self.selection.validate_shape(&self.request, &parent)?;
        if !hex(expected)
            || self.context_revision != expected
            || self.parent_context != parent
            || self.selection.context_revision != parent
            || self.selection.candidate_id != self.candidate.id
            || self.selection.shifts != self.candidate.shifts
            || self.candidate.id
                != identity(
                    &parent,
                    &self.candidate.shifts,
                    &self.candidate.fusions,
                    &self.terminal_fusions,
                )?
            || expected
                != crate::encoding::bounded_json::hash(&(
                    ENGINE_VERSION,
                    "materialize",
                    &parent,
                    &self.selection,
                ))?
            || self.recipe.name != self.request.base.base.name
            || self.recipe.circular != self.request.base.base.circular
            || self.recipe.allow_nicked != self.request.base.allow_nicked
            || self.designs.len() != self.request.base.rows.len()
            || self.placements.len() != self.designs.len()
            || self.recipe.fragments.len() != self.designs.len()
            || self.terminal_fusions.len()
                != if self.request.base.base.circular {
                    0
                } else {
                    2
                }
        {
            return Err(bad("materialized binding/recipe changed"));
        }
        let expected_placements = placements(
            &self.original_intent,
            &self.request,
            &self.candidate.shifts,
            k,
        )?;
        if crate::encoding::bounded_json::hash(&expected_placements)?
            != crate::encoding::bounded_json::hash(&self.placements)?
        {
            return Err(bad(
                "materialized original-source intervals or copied flanks changed",
            ));
        }
        let g = geometries(
            &self.original_intent,
            &self.request,
            &self.candidate.shifts,
            k,
        )?
        .ok_or_else(|| bad("invalid placed rows"))?;
        if self.candidate.fusions != fusions(&self.original_intent, &self.request, &g, k)?
            || !compatible(
                &self.candidate.fusions,
                &self.terminal_fusions,
                &self.request.constraints,
            )?
        {
            return Err(bad("materialized fusion set changed"));
        }
        let catalog = catalog_digest::browsing_catalog()?;
        let pin = catalog_digest::select(
            &catalog,
            &[self.request.base.enzyme.profile().name.to_ascii_lowercase()],
        )?;
        for (i, (((original, row), design), placement)) in self
            .request
            .base
            .rows
            .iter()
            .zip(&self.recipe.fragments)
            .zip(&self.designs)
            .zip(&self.placements)
            .enumerate()
        {
            match original {
                Row::Retain(original) => {
                    if design.is_some()
                        || crate::encoding::bounded_json::hash(original)?
                            != crate::encoding::bounded_json::hash(row)?
                    {
                        return Err(bad("manual preparation changed"));
                    }
                }
                Row::DesignPcr {
                    forward_length,
                    reverse_length,
                    ..
                } => {
                    let d = design
                        .as_ref()
                        .ok_or_else(|| bad("missing selected PCR evidence"))?;
                    let Preparation::PcrCatalogDigest {
                        forward,
                        reverse,
                        selection,
                        fragment_index,
                        repair,
                        template_strand: crate::chemistry::Strand::Top,
                        ..
                    } = &row.source.preparation
                    else {
                        return Err(bad("selected preparation is not actual pinned PCR/digest"));
                    };
                    let fusion = self
                        .candidate
                        .fusions
                        .get(i)
                        .or_else(|| self.terminal_fusions.get(1))
                        .ok_or_else(|| bad("missing right fusion"))?;
                    if d.role != placement.role
                        || d.input_id != placement.input_id
                        || row.source.role != placement.role
                        || row.source.input_id != placement.input_id
                        || row.source.reverse != placement.reverse
                        || row.treatment.is_some()
                        || repair.is_some()
                        || d.fragment_index != *fragment_index
                        || d.forward.annealing.len() != *forward_length
                        || d.reverse.annealing.len() != *reverse_length
                        || d.oriented_top != placement.oriented_top
                        || d.forward.tail != d.forward_tail.sequence()
                        || d.reverse.tail != d.reverse_tail.sequence()
                        || crate::encoding::bounded_json::hash(forward)?
                            != crate::encoding::bounded_json::hash(&d.forward)?
                        || crate::encoding::bounded_json::hash(reverse)?
                            != crate::encoding::bounded_json::hash(&d.reverse)?
                        || crate::encoding::bounded_json::hash(selection)?
                            != crate::encoding::bounded_json::hash(&pin)?
                        || crate::encoding::bounded_json::hash(&d.selection)?
                            != crate::encoding::bounded_json::hash(&pin)?
                        || d.left.polarity != Polarity::FivePrime
                        || d.right.polarity != Polarity::FivePrime
                        || d.left.chemistry != Terminus::CLEAVED
                        || d.right.chemistry != Terminus::CLEAVED
                        || d.left.overhang != placement.oriented_top[..k]
                        || d.right.overhang != rc(fusion)?
                    {
                        return Err(bad("actual PCR/digest row changed"));
                    }
                    if forward.ordered_sequence().len() > 200
                        || reverse.ordered_sequence().len() > 200
                    {
                        return Err(Error::TooLarge);
                    }
                }
            }
        }
        // An independent letter check of the declared partition, including circle
        // origin movement. This never derives intended DNA from physical products.
        let actual = self
            .placements
            .iter()
            .map(|p| p.oriented_top.as_str())
            .collect::<String>();
        let first = g[0].start;
        let expected_letters = slice(
            &self.original_intent,
            first,
            first + self.original_intent.target.sequence.len() as i64,
        )?;
        if actual != expected_letters {
            return Err(bad("placement changed independent intended DNA"));
        }
        texts(&self.warnings, 16)?;
        crate::encoding::bounded_json::hash(self)?;
        Ok(())
    }
}
