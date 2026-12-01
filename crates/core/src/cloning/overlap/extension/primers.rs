//! Native anchored overlap-extension primer proposals from original DNA and
//! separately declared literal edits. No intended-product sequence is an input.
use crate::cloning::pcr::source::Template;
use crate::{
    cloning::{
        assembly::edit_intent::Edit,
        overlap::{
            extension::{
                self as overlap_extension,
                pcr::{self as overlap_extension_pcr, PrimerPair},
            },
            primer_design::Fragment,
        },
        pcr::primers::{
            self,
            design::{self, DesignOptions, DesignReport, PrimerSearchSettings},
        },
    },
    planning::plan::{DesignPlan, PlanInput, Source},
    verification::{
        self,
        evidence::{Status, VerificationReport},
    },
};
use collagene_model::{Alphabet, Error, Location, Molecule, Sequence, Topology};
use serde::{Deserialize, Serialize};
use std::io::Write;
pub const ENGINE_VERSION: &str = "overlap-extension-primer-design-2";
const MAX_SOURCE_BASES: usize = 2 << 20;
const MAX_SOURCE_BYTES: usize = 4 << 20;
const MAX_REPORT_BYTES: usize = (32 << 20) - (64 << 10);
const MAX_EDIT_BASES: usize = 100_000;
pub(crate) const MAX_WORK: usize = 100_000_000;
macro_rules! dto {($($t:tt)*)=>{#[derive(Clone,Debug,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($t)*};}
dto! {pub struct Options {
    pub primer_options:PrimerSearchSettings,
    pub homology_flank:usize,
    pub max_oligo_length:usize,
    pub outer_forward_tail:String,
    pub outer_reverse_tail:String,
    pub min_paired_bases:usize,
    pub max_comparisons:usize,
    pub max_candidates:usize
}}
impl Default for Options {
    fn default() -> Self {
        Self {
            primer_options: PrimerSearchSettings::default(),
            homology_flank: 12,
            max_oligo_length: primers::MAX_OLIGO,
            outer_forward_tail: String::new(),
            outer_reverse_tail: String::new(),
            min_paired_bases: 12,
            max_comparisons: 20_000_000,
            max_candidates: 100,
        }
    }
}
dto! {pub struct BoundOrigin {pub event:crate::material::lineage::EventBinding,pub origin:crate::material::run::MaterialOrigin}}
dto! {pub struct Request {
 pub fragment:Fragment,pub edits:Vec<Edit>,pub options:Options,
 pub template_strand:crate::chemistry::Strand,
 #[serde(deserialize_with="crate::encoding::required_option")]
 pub material_binding:Option<BoundOrigin>,
}}
// Documentary coordinate evidence only; never restored as native material.
dto! {pub struct SourceFrame {
 pub template_strand:crate::chemistry::Strand,pub state_revision:String,
 pub sequence:Sequence,pub topology:Topology,pub context_revision:String,
}}
#[derive(Clone, Copy)]
struct Frame<'a> {
    reference: &'a Molecule,
    sequence: &'a Sequence,
    topology: Topology,
    strand: crate::chemistry::Strand,
}
impl Frame<'_> {
    fn view(&self) -> crate::sequence::analysis::TemplateView<'_> {
        crate::sequence::analysis::TemplateView {
            sequence: self.sequence,
            topology: self.topology,
            template_strand: self.strand,
        }
    }
}
impl<'a> From<Template<'a>> for Frame<'a> {
    fn from(t: Template<'a>) -> Self {
        Self {
            reference: t.reference,
            sequence: t.sequence,
            topology: t.topology,
            strand: t.strand,
        }
    }
}

dto! {pub struct PairSearch {pub call:String,pub candidates:usize,pub examined:usize,pub rejected:usize,pub selected_index:usize,pub capped:bool,pub unique_geometry:bool,pub notes:Vec<String>}}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub context_revision: String,
    pub engine_version: String,
    pub source_revision: String,
    pub source_frame: SourceFrame,
    pub request: Request,
    pub preparation: overlap_extension_pcr::Request,
    /// Independently edited reference in ORIGINAL source orientation, with only
    /// the explicitly declared outer tails. Apply fragment.reverse at assembly.
    pub expected: Molecule,
    pub plan: DesignPlan,
    pub verification: VerificationReport,
    /// Three native design calls in the selected stored source frame, never fake stock DNA.
    pub designs: Vec<DesignReport>,
    pub search: Vec<PairSearch>,
    pub warnings: Vec<String>,
}
/// Genuine native primer-planning/compilation phase, without final molecular
/// verification. Embedding workflows supply their independently frozen target
/// and verify their composed plan once. This is not physical source authority.
#[derive(Clone, Debug)]
pub struct Compilation {
    pub context_revision: String,
    pub engine_version: String,
    pub source_revision: String,
    pub request: Request,
    pub preparation: overlap_extension_pcr::Request,
    pub expected: Molecule,
    pub designs: Vec<DesignReport>,
    pub search: Vec<PairSearch>,
    pub warnings: Vec<String>,
}
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("overlap-extension primer planning: {s}"))
}
fn hex(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
fn token(s: &str) -> Result<(), Error> {
    if s.trim().is_empty() || s.len() > 128 || s.chars().any(char::is_control) {
        Err(bad("declare bounded contribution and input identities"))
    } else {
        Ok(())
    }
}
fn concrete(s: &str) -> bool {
    s.bytes().all(|b| b"ACGT".contains(&b))
}
struct Count {
    bytes: usize,
    maximum: usize,
}
impl Write for Count {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.bytes = self
            .bytes
            .checked_add(b.len())
            .filter(|n| *n <= self.maximum)
            .ok_or_else(|| std::io::Error::other("bounded overlap-extension primer report"))?;
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
fn bytes(value: &impl Serialize, maximum: usize) -> Result<(), Error> {
    serde_json::to_writer(Count { bytes: 0, maximum }, value).map_err(|_| Error::TooLarge)
}
fn options(o: &Options) -> Result<(), Error> {
    let p = &o.primer_options;
    p.validate()?;
    if p.criteria.max_pairs > 20 {
        return Err(bad(
            "native overlap preparation retains at most20 ranked pairs",
        ));
    }
    if o.homology_flank == 0
        || o.homology_flank > primers::MAX_OLIGO
        || o.max_oligo_length < p.min_length
        || o.max_oligo_length > primers::MAX_OLIGO
        || o.outer_forward_tail.len() > o.max_oligo_length
        || o.outer_reverse_tail.len() > o.max_oligo_length
        || !concrete(&o.outer_forward_tail)
        || !concrete(&o.outer_reverse_tail)
        || o.min_paired_bases == 0
        || o.max_comparisons == 0
        || o.max_comparisons > overlap_extension::MAX_COMPARISONS
        || o.max_candidates == 0
        || o.max_candidates > overlap_extension::MAX_CANDIDATES
    {
        return Err(bad(
            "invalid homology, concrete outer tails, total oligo length or bounded terminal search settings",
        ));
    }
    Ok(())
}
fn conflicts(a: usize, b: usize, c: usize, d: usize) -> bool {
    if a == b {
        c <= a && a <= d
    } else if c == d {
        a <= c && c <= b
    } else {
        a < d && c < b
    }
}
struct StoredEdit<'a> {
    start: usize,
    end: usize,
    edit: &'a Edit,
}
struct Bounds<'a> {
    length: usize,
    start: usize,
    end: usize,
    insert_length: usize,
    homology: usize,
    edits: Vec<StoredEdit<'a>>,
}
fn bounds<'a>(source: Frame<'_>, r: &'a Request) -> Result<Bounds<'a>, Error> {
    options(&r.options)?;
    if source.strand != r.template_strand {
        return Err(bad("declaration differs from selected source strand frame"));
    }
    token(&r.fragment.role)?;
    token(&r.fragment.input_id)?;
    if r.edits.is_empty() || r.edits.len() > crate::cloning::assembly::edit_intent::MAX_EDITS {
        return Err(bad("declare1..256 literal contribution edits"));
    }
    collagene_model::bounds::model_preflight(&[source.reference])?;
    if source.sequence.alphabet() != Alphabet::Dna
        || source.sequence.is_empty()
        || source.sequence.len() > MAX_SOURCE_BASES
    {
        return Err(Error::TooLarge);
    }
    source.reference.validate()?;
    bytes(
        &(source.reference, source.sequence, source.strand),
        MAX_SOURCE_BYTES,
    )?;
    let f = &r.fragment;
    let n = source.sequence.len();
    let length = f
        .end
        .checked_sub(f.start)
        .filter(|n| *n > 0 && *n <= source.sequence.len())
        .ok_or_else(|| bad("select one nonempty source contribution of at most one turn"))?;
    if f.start >= n
        || f.end > f.start.checked_add(n).ok_or(Error::TooLarge)?
        || source.topology == Topology::Linear && f.end > n
    {
        return Err(bad(
            "only circular source intervals may cross the original origin",
        ));
    }
    if (0..length)
        .any(|j| !b"ACGT".contains(&source.sequence.as_str().as_bytes()[(f.start + j) % n]))
    {
        return Err(bad(
            "the selected contribution must contain concrete DNA calls",
        ));
    }
    let mut edits = Vec::with_capacity(r.edits.len());
    let mut total = 0usize;
    for (i, e) in r.edits.iter().enumerate() {
        if e.role != f.role
            || e.end.checked_sub(e.start) != Some(e.expected.len())
            || e.end > length
            || !concrete(&e.expected)
            || !concrete(&e.replacement)
            || e.expected == e.replacement
        {
            return Err(bad(
                "edits require this contribution role, bounded original half-open coordinates and distinct uppercase DNA literals",
            ));
        }
        total = total
            .checked_add(e.expected.len())
            .and_then(|n| n.checked_add(e.replacement.len()))
            .filter(|n| *n <= MAX_EDIT_BASES)
            .ok_or(Error::TooLarge)?;
        if r.edits[..i]
            .iter()
            .any(|other| conflicts(e.start, e.end, other.start, other.end))
        {
            return Err(bad(
                "edits overlap or share an ambiguous insertion boundary",
            ));
        }
        for (j, expected) in e.expected.bytes().enumerate() {
            let offset = if f.reverse {
                length - 1 - (e.start + j)
            } else {
                e.start + j
            };
            let raw = source.sequence.as_str().as_bytes()[(f.start + offset) % n];
            let actual = if f.reverse {
                collagene_model::complement(raw, Alphabet::Dna)
            } else {
                raw
            };
            if actual != expected {
                return Err(bad(
                    "an expected edit literal differs from the unchanged source contribution",
                ));
            }
        }
        let (start, end) = if f.reverse {
            (length - e.end, length - e.start)
        } else {
            (e.start, e.end)
        };
        edits.push(StoredEdit {
            start,
            end,
            edit: e,
        });
    }
    edits.sort_by_key(|e| (e.start, e.end));
    let start = edits.first().ok_or(Error::TooLarge)?.start;
    let end = edits.iter().map(|e| e.end).max().ok_or(Error::TooLarge)?;
    let removed = edits.iter().try_fold(0usize, |n, e| {
        n.checked_add(e.end - e.start).ok_or(Error::TooLarge)
    })?;
    let added = edits.iter().try_fold(0usize, |n, e| {
        n.checked_add(e.edit.replacement.len())
            .ok_or(Error::TooLarge)
    })?;
    let insert_length = (end - start)
        .checked_sub(removed)
        .and_then(|n| n.checked_add(added))
        .ok_or(Error::TooLarge)?;
    let h = r.options.homology_flank;
    let minimum = r.options.primer_options.min_length;
    let right = length - end;
    if start < minimum.checked_mul(2).ok_or(Error::TooLarge)?
        || right < 2 * minimum
        || h >= start
        || h >= right
    {
        return Err(bad(
            "both unchanged flanks must fit nonoverlapping anchored primer domains and retain sequence beyond the homology; boundary edits require another preparation method",
        ));
    }
    let inner_tail = h.checked_add(insert_length).ok_or(Error::TooLarge)?;
    if inner_tail
        .checked_add(minimum)
        .is_none_or(|n| n > r.options.max_oligo_length)
        || r.options
            .outer_forward_tail
            .len()
            .checked_add(minimum)
            .is_none_or(|n| n > r.options.max_oligo_length)
        || r.options
            .outer_reverse_tail
            .len()
            .checked_add(minimum)
            .is_none_or(|n| n > r.options.max_oligo_length)
    {
        return Err(bad(
            "the central edit bridge and declared tails do not fit the oligo limit with the required annealing domains",
        ));
    }
    let homology = inner_tail.checked_add(h).ok_or(Error::TooLarge)?;
    if homology < r.options.min_paired_bases || homology > r.options.max_comparisons {
        return Err(bad(
            "selected terminal homology cannot meet the declared pairing/comparison limits",
        ));
    }
    let bounds = Bounds {
        length,
        start,
        end,
        insert_length,
        homology,
        edits,
    };
    let derived = derived_options(source, r, &bounds, "", "", false)?;
    let reserve = reserved_work(source.sequence.len(), r, &bounds, &derived)?;
    let minimum_search = source
        .sequence
        .len()
        .checked_mul(r.options.primer_options.min_length)
        .and_then(|n| n.checked_mul(24))
        .ok_or(Error::TooLarge)?;
    reserve
        .checked_add(minimum_search)
        .filter(|n| *n <= MAX_WORK)
        .ok_or(Error::TooLarge)?;
    Ok(bounds)
}
fn reserved_work(
    comparison_bases: usize,
    r: &Request,
    b: &Bounds<'_>,
    derived: &[DesignOptions; 3],
) -> Result<usize, Error> {
    let inner = r.options.homology_flank + b.insert_length;
    let mut work = 0usize;
    for o in derived {
        let count = o.maximum_length() - o.minimum_length() + 1;
        let width = o.maximum_length()
            + o.forward
                .tail()
                .len()
                .max(o.reverse.tail().len())
                .max(inner);
        let pairs = count
            .checked_mul(count)
            .and_then(|n| n.checked_mul(width))
            .and_then(|n| n.checked_mul(width))
            .and_then(|n| n.checked_mul(2))
            .ok_or(Error::TooLarge)?;
        if pairs > 20_000_000 {
            return Err(bad(
                "native primer-pair work exceeds its comparison bound; narrow the length range",
            ));
        }
        let screens = count
            .checked_mul(width)
            .and_then(|n| n.checked_mul(width))
            .and_then(|n| n.checked_mul(12))
            .ok_or(Error::TooLarge)?;
        work = work
            .checked_add(pairs)
            .and_then(|n| n.checked_add(screens))
            .filter(|n| *n <= MAX_WORK)
            .ok_or(Error::TooLarge)?;
    }
    // Reserve all final verifier PCR scans and two terminal scans (planning and
    // final reconstruction). Ranked-pair scans must fit the remaining budget.
    let final_scan = comparison_bases
        .checked_add(b.insert_length)
        .and_then(|n| {
            n.checked_add(r.options.outer_forward_tail.len() + r.options.outer_reverse_tail.len())
        })
        .and_then(|n| n.checked_mul(r.options.primer_options.max_length))
        .and_then(|n| n.checked_mul(32))
        .ok_or(Error::TooLarge)?;
    let terminal = b
        .length
        .checked_mul(6)
        .and_then(|n| n.checked_add(b.homology))
        .ok_or(Error::TooLarge)?
        .min(r.options.max_comparisons);
    work.checked_add(final_scan)
        .and_then(|n| n.checked_add(terminal.checked_mul(2)?))
        .filter(|n| *n <= MAX_WORK)
        .ok_or(Error::TooLarge)
}
/// Borrowed source, literal-edit, geometry and aggregate work guards before any
/// full source is cloned or native primer/PCR search is started.
pub(crate) fn documentary_preflight(source: &Molecule, request: &Request) -> Result<(), Error> {
    collagene_model::bounds::model_preflight(&[source])?;
    crate::material::capsule::material_origins_preflight(
        request.material_binding.iter().map(|b| &b.origin),
    )?;
    bytes(
        &(
            source,
            request,
            request.material_binding.as_ref().map(|b| &b.origin),
        ),
        MAX_REPORT_BYTES,
    )?;
    if request.edits.is_empty()
        || request.edits.len() > crate::cloning::assembly::edit_intent::MAX_EDITS
        || request.fragment.start >= request.fragment.end
        || request.fragment.end - request.fragment.start > MAX_SOURCE_BASES
    {
        return Err(bad(
            "declare a bounded nonempty contribution and literal edits",
        ));
    }
    let mut literal_bases = 0usize;
    for edit in &request.edits {
        literal_bases = literal_bases
            .checked_add(edit.expected.len())
            .and_then(|n| n.checked_add(edit.replacement.len()))
            .filter(|n| *n <= MAX_EDIT_BASES)
            .ok_or(Error::TooLarge)?;
    }
    source.validate()?;
    options(&request.options)?;
    token(&request.fragment.role)?;
    token(&request.fragment.input_id)?;
    match &request.material_binding {
        None => {
            if request.template_strand != crate::chemistry::Strand::Top {
                return Err(bad("Bottom frame requires an exact native saved origin"));
            }
            bounds(Template::reference(source)?.into(), request)?;
        }
        Some(binding) => {
            binding.origin.validate_documentary()?;
            if binding.origin.event() != &binding.event
                || binding.event.revision != source.revision()
            {
                return Err(bad("saved template event differs from exact source"));
            }
        }
    }
    Ok(())
}
fn binding_preflight(
    source: &Molecule,
    request: &Request,
    workspace: Option<&crate::documents::workspace::Workspace>,
) -> Result<(), Error> {
    documentary_preflight(source, request)?;
    if let Some(binding) = &request.material_binding {
        let workspace = workspace
            .ok_or_else(|| bad("saved template requires its retained native workspace"))?;
        binding
            .origin
            .validate_workspace_receipt(workspace, &binding.event)?;
        if crate::material::run::resolve(workspace, &binding.event)? != source {
            return Err(bad("saved template differs from retained event snapshot"));
        }
    }
    Ok(())
}
pub fn preflight(
    source: &Molecule,
    request: &Request,
    workspace: Option<&crate::documents::workspace::Workspace>,
) -> Result<(), Error> {
    binding_preflight(source, request, workspace)
}
fn context(source: &Molecule, request: &Request) -> Result<String, Error> {
    crate::encoding::bounded_json::hash(&(ENGINE_VERSION, source.revision(), request))
}
pub fn design_revision(
    source: &Molecule,
    request: &Request,
    workspace: Option<&crate::documents::workspace::Workspace>,
) -> Result<String, Error> {
    preflight(source, request, workspace)?;
    context(source, request)
}
fn segment(source: Frame<'_>, f: &Fragment, start: usize, end: usize, out: &mut String) {
    let n = source.sequence.len();
    for i in start..end {
        out.push(source.sequence.as_str().as_bytes()[(f.start + i) % n] as char);
    }
}
fn replacement(out: &mut String, e: &Edit, reverse: bool) {
    if reverse {
        for b in e.replacement.bytes().rev() {
            out.push(collagene_model::complement(b, Alphabet::Dna) as char);
        }
    } else {
        out.push_str(&e.replacement);
    }
}
fn edited(source: Frame<'_>, r: &Request, b: &Bounds<'_>, start: usize, end: usize) -> String {
    let mut out = String::new();
    let mut cursor = start;
    for e in &b.edits {
        segment(source, &r.fragment, cursor, e.start, &mut out);
        replacement(&mut out, e.edit, r.fragment.reverse);
        cursor = e.end;
    }
    segment(source, &r.fragment, cursor, end, &mut out);
    out
}
fn expected(source: Frame<'_>, r: &Request, b: &Bounds<'_>) -> Result<Molecule, Error> {
    let mut dna = r.options.outer_forward_tail.clone();
    dna.push_str(&edited(source, r, b, 0, b.length));
    // An absent outer tail contributes no bases; it is not a standalone DNA
    // sequence. Sequence::dna deliberately rejects an empty sequence.
    if !r.options.outer_reverse_tail.is_empty() {
        dna.push_str(
            Sequence::dna(&r.options.outer_reverse_tail)?
                .reverse_complement()?
                .as_str(),
        );
    }
    Molecule::dna(
        format!("{} independently edited preparation", r.fragment.role),
        &dna,
        Topology::Linear,
    )
}
fn derived_options(
    source: Frame<'_>,
    r: &Request,
    b: &Bounds<'_>,
    left_tail: &str,
    right_tail: &str,
    real: bool,
) -> Result<[DesignOptions; 3], Error> {
    let o = &r.options;
    let p = &o.primer_options;
    let inner = o.homology_flank + b.insert_length;
    let right_start = (r.fragment.start + b.end) % source.sequence.len();
    let mut left = p.fixed_interval(
        r.fragment.start,
        r.fragment.start + b.start,
        String::new(),
        if real {
            left_tail.into()
        } else {
            "A".repeat(inner)
        },
    )?;
    let mut right = p.fixed_interval(
        right_start,
        right_start + b.length - b.end,
        if real {
            right_tail.into()
        } else {
            "A".repeat(inner)
        },
        String::new(),
    )?;
    let mut outer = p.fixed_interval(
        r.fragment.start,
        r.fragment.end,
        o.outer_forward_tail.clone(),
        o.outer_reverse_tail.clone(),
    )?;
    left.limit_maximum_length(
        p.max_length
            .min(b.start - p.min_length)
            .min(o.max_oligo_length - inner),
    )?;
    right.limit_maximum_length(
        p.max_length
            .min(b.length - b.end - p.min_length)
            .min(o.max_oligo_length - inner),
    )?;
    outer.limit_maximum_length(
        p.max_length
            .min(b.start)
            .min(b.length - b.end)
            .min(o.max_oligo_length - o.outer_forward_tail.len().max(o.outer_reverse_tail.len())),
    )?;
    Ok([left, right, outer])
}
pub(crate) fn propose(
    source: Template<'_>,
    options: &DesignOptions,
    label: &str,
    role: &str,
    budget: &mut Budget,
) -> Result<DesignReport, Error> {
    let mut report =
        design::design_primers_view(source.view(), options, &source.reference.revision(), budget)?;
    if !report.search_complete {
        return Err(Error::TooLarge);
    }
    if report.pairs.is_empty() {
        return Err(bad(&format!(
            "no {label} pair passes the declared native primer filters; adjust the filters or preparation method explicitly"
        )));
    }
    for index in 0..report.pairs.len() {
        report.rename_pair(
            index,
            format!("{role}-{label}-{}-forward", index + 1),
            format!("{role}-{label}-{}-reverse", index + 1),
        )?;
    }
    Ok(report)
}
pub(crate) struct Budget {
    pub(crate) used: usize,
    pub(crate) limit: usize,
    pub(crate) materialized: usize,
    pub(crate) material_limit: usize,
    pub(crate) work_refusals: usize,
    pub(crate) material_refusals: usize,
    pub(crate) design_bytes: usize,
}
impl Budget {
    pub(crate) fn reserve(&mut self, n: usize) -> bool {
        let Some(total) = self.used.checked_add(n).filter(|n| *n <= self.limit) else {
            self.work_refusals = self.work_refusals.saturating_add(1);
            return false;
        };
        self.used = total;
        true
    }
    pub(crate) fn reserve_material(&mut self, n: usize) -> bool {
        let Some(total) = self
            .materialized
            .checked_add(n)
            .filter(|n| *n <= self.material_limit)
        else {
            self.material_refusals = self.material_refusals.saturating_add(1);
            return false;
        };
        self.materialized = total;
        true
    }
}
pub(crate) fn select(
    source: Template<'_>,
    d: &DesignReport,
    call: &str,
    start: usize,
    length: usize,
    budget: &mut Budget,
) -> (
    PairSearch,
    Option<crate::sequence::analysis::PcrGeometryProduct>,
) {
    let mut search = PairSearch {
        call: call.into(),
        candidates: d.pairs.len(),
        examined: 0,
        rejected: 0,
        selected_index: 0,
        capped: false,
        unique_geometry: false,
        notes: vec![],
    };
    for (index, pair) in d.pairs.iter().enumerate() {
        let cost = source
            .comparison_bases()
            .ok()
            .and_then(|bases| {
                bases.checked_mul(
                    pair.forward.primer.annealing.len() + pair.reverse.primer.annealing.len(),
                )
            })
            .and_then(|n| n.checked_mul(4));
        if cost.is_none_or(|cost| !budget.reserve(cost)) || budget.materialized > 32 * 1024 * 1024 {
            search.capped = true;
            search.notes.push("Aggregate source-binding comparison budget stopped ranked-pair search; the diagnostic fallback is not a uniquely established PCR.".into());
            break;
        }
        search.examined += 1;
        match source.geometries_with_usage(&pair.forward.primer, &pair.reverse.primer) {
            Ok((mut products, emitted)) => {
                budget.materialized = budget.materialized.saturating_add(emitted);
                let unique = products.len() == 1
                    && products.first().is_some_and(|g| {
                        g.product.forward_start == start % source.sequence.len()
                            && g.product.reverse_start
                                == (start + length - pair.reverse.primer.annealing.len())
                                    % source.sequence.len()
                            && g.template_length == length
                            && g.forward_tail_length == pair.forward.primer.tail.len()
                            && g.reverse_tail_length == pair.reverse.primer.tail.len()
                            && g.product.primer_witnesses.iter().any(|w| {
                                w.forward_index == 0
                                    && w.reverse_index == 1
                                    && w.forward_primer == pair.forward.primer.name
                                    && w.reverse_primer == pair.reverse.primer.name
                            })
                    });
                if unique {
                    search.selected_index = index;
                    search.unique_geometry = true;
                    search.notes.push(format!("Rank{} is the first searched pair with exactly one native PCR geometry matching the declared source endpoints and oligo roles. No intended DNA or target comparison selected it.",index+1));
                    return (search, products.pop());
                }
                search.rejected += 1;
                search.notes.push(format!("Rank{} retained{} PCR geometries and did not establish the unique declared source interval/oligo roles.",index+1,products.len()));
            }
            Err(error) => {
                // The native engine itself caps one call at32million bases. On
                // interruption charge that whole cap, rather than assuming it
                // allocated no competing products.
                budget.materialized = budget.materialized.saturating_add(64 * 1024 * 1024);
                search.rejected += 1;
                search.capped = true;
                search.notes.push(format!(
                    "Rank{} PCR geometry search did not complete: {}",
                    index + 1,
                    error
                ));
            }
        }
    }
    search.notes.push("No searched pair established the unique declared PCR geometry. Highest-ranked pair0 is retained as a diagnostic proposal; no product or physical authority is inferred.".into());
    (search, None)
}
fn unsearched_outer(d: &DesignReport) -> PairSearch {
    PairSearch{call:"outer".into(),candidates:d.pairs.len(),examined:0,rejected:0,selected_index:0,capped:true,unique_geometry:false,notes:vec!["Outer geometry was not searched because no unique pair of source-bound branch PCRs supplied an actual extension substrate. Highest-ranked outer pair remains diagnostic.".into()]}
}
fn preparation(
    designs: &[DesignReport],
    search: &[PairSearch],
    r: &Request,
    b: &Bounds<'_>,
    template_strand: crate::chemistry::Strand,
) -> Result<overlap_extension_pcr::Request, Error> {
    let pair = |i: usize| {
        let p = designs
            .get(i)
            .and_then(|d| d.pairs.get(search.get(i)?.selected_index))
            .ok_or_else(|| bad("missing native primer pair"))?;
        Ok::<_, Error>(PrimerPair {
            forward: p.forward.primer.clone(),
            reverse: p.reverse.primer.clone(),
            template_strand: if i == 2 {
                crate::chemistry::Strand::Top
            } else {
                template_strand
            },
        })
    };
    Ok(overlap_extension_pcr::Request {
        left: pair(0)?,
        right: pair(1)?,
        outer: pair(2)?,
        extension: overlap_extension::Options {
            overlap: b.homology,
            min_paired_bases: r.options.min_paired_bases,
            max_comparisons: r.options.max_comparisons,
            max_candidates: r.options.max_candidates,
        },
    })
}
fn plan(
    source: Template<'_>,
    r: &Request,
    expected: &Molecule,
    preparation: &overlap_extension_pcr::Request,
) -> Result<DesignPlan, Error> {
    plan_from_frame(source.reference, r, expected, preparation)
}
fn plan_from_frame(
    source: &Molecule,
    r: &Request,
    expected: &Molecule,
    preparation: &overlap_extension_pcr::Request,
) -> Result<DesignPlan, Error> {
    let mut steps = vec![];
    let input = Source::Input(r.fragment.input_id.clone());
    let template = if let Some(binding) = &r.material_binding {
        steps.push(match &binding.origin {
            crate::material::run::MaterialOrigin::Run(origin) => {
                crate::planning::plan::Operation::ReconstructRunProduct {
                    template: input,
                    origin: origin.clone(),
                }
            }
            crate::material::run::MaterialOrigin::Derived(origin) => {
                crate::planning::plan::Operation::ReconstructMaterial {
                    template: input,
                    origin: origin.clone(),
                }
            }
        });
        Source::Step(0)
    } else {
        input
    };
    preparation.append(template, &mut steps)?;
    Ok(DesignPlan {
        standard: None,
        name: format!("{} overlap-extension PCR", r.fragment.role),
        target_revision: expected.revision(),
        inputs: vec![PlanInput {
            id: r.fragment.input_id.clone(),
            revision: source.revision(),
            molecule: source.clone(),
        }],
        steps,
    })
}
pub(crate) fn work_preflight(
    source: &Molecule,
    request: &Request,
) -> Result<(usize, usize), Error> {
    source_work_preflight(Template::reference(source)?, request)
}
pub(crate) fn source_work_preflight(
    source: Template<'_>,
    request: &Request,
) -> Result<(usize, usize), Error> {
    let b = bounds(source.into(), request)?;
    let derived = derived_options(source.into(), request, &b, "", "", false)?;
    let reserve = reserved_work(source.comparison_bases()?, request, &b, &derived)?;
    let material = source
        .sequence
        .len()
        .checked_mul(6)
        .and_then(|n| n.checked_add(b.insert_length.checked_mul(8)?))
        .and_then(|n| {
            n.checked_add(
                request.options.outer_forward_tail.len() + request.options.outer_reverse_tail.len(),
            )
        })
        .ok_or(Error::TooLarge)?;
    Ok((reserve, material))
}
#[cfg(not(target_arch = "wasm32"))]
pub fn design(
    source: &Molecule,
    request: &Request,
    workspace: Option<&crate::documents::workspace::Workspace>,
) -> Result<Report, Error> {
    if let Some(origin) = request
        .material_binding
        .as_ref()
        .map(|binding| &binding.origin)
    {
        let workspace =
            workspace.ok_or_else(|| bad("saved material requires its owning native workspace"))?;
        origin.validate_for_workspace(workspace, origin.event())?;
    }

    preflight(source, request, workspace)?;
    let fresh = request
        .material_binding
        .as_ref()
        .map(|b| b.origin.replay(source))
        .transpose()?;
    let template = match &fresh {
        Some(f) => Template::fresh(source, f.tracked(), request.template_strand)?,
        None => Template::reference(source)?,
    };
    let mut budget = Budget {
        used: 0,
        limit: MAX_WORK,
        materialized: 0,
        material_limit: 64 * 1024 * 1024,
        design_bytes: 0,
        work_refusals: 0,
        material_refusals: 0,
    };
    let compiled = compile_source_with_budget(template, request, &mut budget)?;
    let actual_plan = plan(template, request, &compiled.expected, &compiled.preparation)?;
    let verification = verification::engine::verify(&actual_plan, &compiled.expected);
    let mut warnings = compiled.warnings;
    if verification.status != Status::ConsistentUnderAssumptions {
        warnings.push("The selected oligos did not establish a complete target-consistent physical preparation. Keep verifier findings; intended DNA never substitutes for native material.".into());
    }
    let source_frame = SourceFrame {
        template_strand: template.strand,
        sequence: template.sequence.clone(),
        topology: template.topology,
        state_revision: match &fresh {
            Some(f) => f.tracked().summary()?.state_revision,
            None => source.revision(),
        },
        context_revision: template.context_revision()?,
    };
    let report = Report {
        context_revision: context(source, request)?,
        engine_version: compiled.engine_version,
        source_revision: compiled.source_revision,
        source_frame,
        request: compiled.request,
        preparation: compiled.preparation,
        expected: compiled.expected,
        plan: actual_plan,
        verification,
        designs: compiled.designs,
        search: compiled.search,
        warnings,
    };
    report.validate()?;
    Ok(report)
}
/// Compile against actual native material without a final independent-target verification.
#[cfg(not(target_arch = "wasm32"))]
pub fn compile(
    source: &Molecule,
    request: &Request,
    workspace: Option<&crate::documents::workspace::Workspace>,
) -> Result<Compilation, Error> {
    if let Some(origin) = request
        .material_binding
        .as_ref()
        .map(|binding| &binding.origin)
    {
        let workspace =
            workspace.ok_or_else(|| bad("saved material requires its owning native workspace"))?;
        origin.validate_for_workspace(workspace, origin.event())?;
    }

    preflight(source, request, workspace)?;
    let fresh = request
        .material_binding
        .as_ref()
        .map(|b| b.origin.replay(source))
        .transpose()?;
    let template = match &fresh {
        Some(f) => Template::fresh(source, f.tracked(), request.template_strand)?,
        None => Template::reference(source)?,
    };
    compile_source_with_budget(
        template,
        request,
        &mut Budget {
            used: 0,
            limit: MAX_WORK,
            materialized: 0,
            material_limit: 64 * 1024 * 1024,
            design_bytes: 0,
            work_refusals: 0,
            material_refusals: 0,
        },
    )
}
pub(crate) fn compile_source_with_budget(
    source: Template<'_>,
    request: &Request,
    budget: &mut Budget,
) -> Result<Compilation, Error> {
    if source.strand != request.template_strand {
        return Err(bad(
            "request strand differs from actual native template frame",
        ));
    }
    let b = bounds(source.into(), request)?;
    let source_revision = source.reference.revision();
    let context_revision = crate::encoding::bounded_json::hash(&(
        ENGINE_VERSION,
        source.context_revision()?,
        request,
    ))?;
    let insert = edited(source.into(), request, &b, b.start, b.end);
    let mut right_prefix = String::with_capacity(request.options.homology_flank);
    segment(
        source.into(),
        &request.fragment,
        b.end,
        b.end + request.options.homology_flank,
        &mut right_prefix,
    );
    let left_tail = Sequence::dna(&format!("{insert}{right_prefix}"))?
        .reverse_complement()?
        .as_str()
        .to_owned();
    let mut right_tail = String::with_capacity(request.options.homology_flank + insert.len());
    segment(
        source.into(),
        &request.fragment,
        b.start - request.options.homology_flank,
        b.start,
        &mut right_tail,
    );
    right_tail.push_str(&insert);
    let derived = derived_options(source.into(), request, &b, &left_tail, &right_tail, true)?;
    let reserve = reserved_work(source.comparison_bases()?, request, &b, &derived)?;
    let material = source
        .sequence
        .len()
        .checked_mul(6)
        .and_then(|n| n.checked_add(b.insert_length.checked_mul(8)?))
        .and_then(|n| {
            n.checked_add(
                request.options.outer_forward_tail.len() + request.options.outer_reverse_tail.len(),
            )
        })
        .ok_or(Error::TooLarge)?;
    if !budget.reserve(reserve) || !budget.reserve_material(material) {
        return Err(Error::TooLarge);
    }
    let mut designs = Vec::with_capacity(3);
    for (o, label) in derived.iter().zip(["left", "right", "outer"]) {
        designs.push(propose(source, o, label, &request.fragment.role, budget)?);
    }
    let (left, left_product) = select(
        source,
        &designs[0],
        "left",
        derived[0].window.start,
        derived[0].window.end()? - derived[0].window.start,
        budget,
    );
    let (right, right_product) = select(
        source,
        &designs[1],
        "right",
        derived[1].window.start,
        derived[1].window.end()? - derived[1].window.start,
        budget,
    );
    let outer = if let (Some(left), Some(right)) = (left_product, right_product) {
        let a = crate::chemistry::Duplex::exact_pcr(&left.product.sequence)?;
        let z = crate::chemistry::Duplex::exact_pcr(&right.product.sequence)?;
        let o = overlap_extension::Options {
            overlap: b.homology,
            min_paired_bases: request.options.min_paired_bases,
            max_comparisons: request.options.max_comparisons,
            max_candidates: request.options.max_candidates,
        };
        match overlap_extension::geometry(&a, &z, &o) {
            Ok(geometry) => {
                let actual = geometry
                    .fill
                    .duplex
                    .molecule("Source-bound selected reciprocal extension")?;
                let tracked = crate::chemistry::tracked_duplex::TrackedDuplex::from_unknown_duplex(
                    &geometry.fill.duplex,
                )?;
                select(
                    Template::fresh(&actual, &tracked, crate::chemistry::Strand::Top)?,
                    &designs[2],
                    "outer",
                    0,
                    actual.sequence.len(),
                    budget,
                )
                .0
            }
            Err(error) => {
                let mut report = unsearched_outer(&designs[2]);
                report.notes.push(format!(
                    "Selected branch extension was unavailable: {error}"
                ));
                report
            }
        }
    } else {
        unsearched_outer(&designs[2])
    };
    let search = vec![left, right, outer];
    // Expected DNA is a separate source/literal construction. It is never read by
    // ranked pair selection, which uses only actual source endpoints/strand roles.
    let expected = expected(source.into(), request, &b)?;
    let preparation = preparation(&designs, &search, request, &b, source.strand)?;
    preparation.validate_shape()?;
    let mut warnings=vec![
        "Native anchored pairs are ranked under the requested filters (at most20). Bounded search chooses the first unique declared source-endpoint/oligo-role PCR geometry in each ranked list; the outer list is checked on actual extended branch material. No intended target DNA chooses a pair or product. Searches are not globally optimal or exhaustive beyond the retained native lists.".into(),
        "Derived endpoints, physical maximum lengths, tails and max_pairs are recorded per native call. Requested Tm/GC/salt/structure filters remain unchanged. Work caps or ambiguous/competing PCRs retain an explicit diagnostic fallback rather than inventing material.".into(),
        "Literal edits use original construct-oriented contribution coordinates; reverse edits and replacement DNA are converted back to stored source orientation. The prepared product remains in stored source orientation; apply fragment.reverse only at subsequent assembly.".into(),
        "Expected DNA is independently built from the unchanged source contribution, explicit expected/replacement literals and declared outer tails. It never supplies PCR template material. Reference-geometry uniqueness does not establish physical source chemistry, terminal-mixture uniqueness or experimental success.".into(),
        "Outer forward/reverse tails refer to oligos in stored source orientation. Their endpoints remain on unchanged original flanks. Readable saved-material metadata cannot restore source chemistry; exact closed-origin reconstruction remains necessary where the verifier requires it.".into(),
    ];
    warnings.push(format!("Ranked source searches charged{} comparison-work units (including reserved native design/final-verification work) within{} and{} materialized-base units within64MiB. Native interrupted materialization calls are conservatively charged at their full32MiB cap.",budget.used,MAX_WORK,budget.materialized));
    let report = Compilation {
        context_revision,
        engine_version: ENGINE_VERSION.into(),
        source_revision,
        request: request.clone(),
        preparation,
        expected,
        designs,
        search,
        warnings,
    };
    validate_source_preparation(
        source,
        request,
        &report.context_revision,
        &report.preparation,
        &report.designs,
        &report.search,
    )?;
    bytes(
        &(
            &report.context_revision,
            &report.request,
            &report.preparation,
            &report.expected,
            &report.designs,
            &report.search,
            &report.warnings,
        ),
        MAX_REPORT_BYTES,
    )?;
    Ok(report)
}
fn location_guard(location: &Location, n: usize) -> Result<(), Error> {
    let mut pending = vec![(location, 0usize)];
    let mut count = 0usize;
    while let Some((l, depth)) = pending.pop() {
        count += 1;
        if count > 8 || depth > 4 {
            return Err(Error::TooLarge);
        }
        match l {
            Location::Range {
                start,
                end,
                before: false,
                after: false,
            } if start < end && *end <= n => {}
            Location::Complement(inner) => pending.push((inner, depth + 1)),
            Location::Join(parts) if parts.len() <= 2 => {
                for p in parts {
                    pending.push((p, depth + 1));
                }
            }
            _ => return Err(bad("invalid native primer location geometry")),
        }
    }
    Ok(())
}
/// Bounded readonly correspondence of actual native calls, selected primers
/// and literal edits; no primer ranking/PCR/verification is repeated.
pub fn validate_preparation(
    source: &Molecule,
    request: &Request,
    context: &str,
    prepared: &overlap_extension_pcr::Request,
    designs: &[DesignReport],
    searches: &[PairSearch],
) -> Result<Molecule, Error> {
    validate_source_preparation(
        Template::reference(source)?,
        request,
        context,
        prepared,
        designs,
        searches,
    )
}
pub(crate) fn validate_source_preparation(
    source: Template<'_>,
    request: &Request,
    context: &str,
    prepared: &overlap_extension_pcr::Request,
    designs: &[DesignReport],
    searches: &[PairSearch],
) -> Result<Molecule, Error> {
    if source.strand != request.template_strand {
        return Err(bad("preparation frame differs from request"));
    }
    validate_frame_preparation(
        source.into(),
        request,
        context,
        &source.context_revision()?,
        prepared,
        designs,
        searches,
    )
}
fn validate_frame_preparation(
    source: Frame<'_>,
    request: &Request,
    context: &str,
    source_context: &str,
    prepared: &overlap_extension_pcr::Request,
    designs: &[DesignReport],
    searches: &[PairSearch],
) -> Result<Molecule, Error> {
    if designs.len() != 3 || searches.len() != 3 {
        return Err(bad("expected three native primer calls"));
    }
    for (d, search) in designs.iter().zip(searches) {
        d.validate_view(source.view(), &source.reference.revision(), &d.options)?;
        if d.pairs.is_empty()
            || d.pairs.len() > 20
            || search.candidates != d.pairs.len()
            || search.examined > search.candidates
            || search.rejected > search.examined
            || search.selected_index >= d.pairs.len()
            || search.notes.len() > 22
            || search.notes.iter().any(|s| s.len() > 4096)
            || search.unique_geometry
                && (search.examined != search.selected_index + 1
                    || search.rejected + 1 != search.examined)
            || !search.unique_geometry
                && (search.selected_index != 0 || search.rejected != search.examined)
        {
            return Err(bad("invalid bounded ranked-pair search evidence"));
        }
    }
    bytes(&(request, prepared, designs, searches), MAX_REPORT_BYTES)?;
    let b = bounds(source.into(), request)?;
    let source_revision = source.reference.revision();
    if crate::encoding::bounded_json::hash(&(ENGINE_VERSION, source_context, request))? != context {
        return Err(bad("returned source/request binding changed"));
    }
    prepared.validate_shape()?;
    let insert = edited(source, &request, &b, b.start, b.end);
    let mut right_prefix = String::new();
    segment(
        source,
        &request.fragment,
        b.end,
        b.end + request.options.homology_flank,
        &mut right_prefix,
    );
    let left_tail = Sequence::dna(&format!("{insert}{right_prefix}"))?
        .reverse_complement()?
        .as_str()
        .to_owned();
    let mut right_tail = String::new();
    segment(
        source,
        &request.fragment,
        b.start - request.options.homology_flank,
        b.start,
        &mut right_tail,
    );
    right_tail.push_str(&insert);
    let derived = derived_options(source, &request, &b, &left_tail, &right_tail, true)?;
    for (call_index, (d, o)) in designs.iter().zip(&derived).enumerate() {
        if d.template_strand != source.strand
            || d.source_revision != source_revision
            || d.options != *o
            || d.pairs.len() > o.criteria.max_pairs
            || searches[call_index].call != ["left", "right", "outer"][call_index]
            || d.pairs.windows(2).any(|pair| pair[0].score > pair[1].score)
            || d.evaluated_pairs > 4096
            || d.rejected_pairs > d.evaluated_pairs
            || d.warnings.len() > 32
            || d.warnings.iter().any(|s| s.len() > 8192)
        {
            return Err(bad("returned native primer-call settings changed"));
        }
        for pair in &d.pairs {
            if !pair.score.is_finite()
                || !pair.tm_difference_c.is_finite()
                || pair.forward.primer.annealing.len() + pair.reverse.primer.annealing.len()
                    > o.window.end()? - o.window.start
                || pair.ordered_product_length
                    != (o.window.end()? - o.window.start)
                        + o.forward.tail().len()
                        + o.reverse.tail().len()
            {
                return Err(bad("returned primer pair shape changed"));
            }
            for (candidate, reverse, tail) in [
                (&pair.forward, false, &o.forward.tail()),
                (&pair.reverse, true, &o.reverse.tail()),
            ] {
                let p = &candidate.primer;
                overlap_extension_pcr::primer(p)?;
                if p.annealing.len() < o.minimum_length()
                    || p.annealing.len() > o.maximum_length()
                    || p.tail != *tail
                    || p.ordered_sequence().len() > request.options.max_oligo_length
                    || candidate.analysis.name != p.name
                    || candidate.analysis.annealing != p.annealing.as_str()
                    || candidate.analysis.tail != p.tail
                    || candidate.analysis.ordered_sequence != p.ordered_sequence()
                {
                    return Err(bad("returned oligo differs from its native call/analysis"));
                }
                location_guard(&candidate.location, source.sequence.len())?;
                let mut actual = String::with_capacity(p.annealing.len());
                let start = if reverse {
                    o.window.end()? - p.annealing.len()
                } else {
                    o.window.start
                };
                for j in 0..p.annealing.len() {
                    actual.push(
                        source.sequence.as_str().as_bytes()[(start + j) % source.sequence.len()]
                            as char,
                    );
                }
                if reverse {
                    actual = Sequence::dna(&actual)?
                        .reverse_complement()?
                        .as_str()
                        .to_owned();
                }
                if p.annealing.as_str() != actual
                    || candidate.location.extract(&source.sequence)? != actual
                {
                    return Err(bad(
                        "returned primer does not bind its original anchored endpoint",
                    ));
                }
            }
        }
    }
    let selected = preparation(designs, searches, request, &b, source.strand)?;
    if crate::encoding::bounded_json::hash(&selected)?
        != crate::encoding::bounded_json::hash(prepared)?
    {
        return Err(bad(
            "returned preparation differs from the selected native oligos",
        ));
    }
    expected(source, request, &b)
}
/// Documentary frame/oligo correspondence only; never reconstructs native state.
pub(crate) fn validate_documentary_preparation(
    source: &Molecule,
    request: &Request,
    frame: &SourceFrame,
    internal_context: &str,
    prepared: &overlap_extension_pcr::Request,
    designs: &[DesignReport],
    searches: &[PairSearch],
) -> Result<Molecule, Error> {
    documentary_preflight(source, request)?;
    if frame.template_strand != request.template_strand
        || !hex(&frame.state_revision)
        || !hex(&frame.context_revision)
        || frame.sequence.is_empty()
        || frame.sequence.len() > MAX_SOURCE_BASES
        || frame.sequence.alphabet() != Alphabet::Dna
        || frame.topology != source.topology
        || frame.template_strand == crate::chemistry::Strand::Top
            && frame.sequence != source.sequence
    {
        return Err(bad("documentary native source frame changed"));
    }
    match &request.material_binding {
        None => {
            let reference = Template::reference(source)?;
            if frame.template_strand != crate::chemistry::Strand::Top
                || frame.state_revision != source.revision()
                || frame.context_revision != reference.context_revision()?
            {
                return Err(bad("original reference frame changed"));
            }
        }
        Some(binding) => {
            crate::material::capsule::material_origins_preflight([&binding.origin])?;
            binding.origin.validate_documentary()?;
            if binding.origin.event() != &binding.event
                || binding.event.revision != source.revision()
            {
                return Err(bad("documentary saved source event changed"));
            }
        }
    }
    let view = Frame {
        reference: source,
        sequence: &frame.sequence,
        topology: frame.topology,
        strand: frame.template_strand,
    };
    validate_frame_preparation(
        view,
        request,
        internal_context,
        &frame.context_revision,
        prepared,
        designs,
        searches,
    )
}
impl Report {
    /// Bounded documentary correspondence only. This does not repeat primer
    /// ranking/PCR or grant material authority to an imported report.
    pub fn validate(&self) -> Result<(), Error> {
        self.verification.validate_documentary()?;
        self.verification.validate_for_plan(&self.plan)?;
        if !hex(&self.context_revision)
            || !hex(&self.source_revision)
            || self.engine_version != ENGINE_VERSION
            || self.plan.inputs.len() != 1
            || self.plan.steps.len() != 4 + usize::from(self.request.material_binding.is_some())
            || self.designs.len() != 3
            || self.search.len() != 3
            || self.verification.planned_steps != self.plan.steps.len()
            || self.verification.physical_processing_reports.len()
                > 1 + usize::from(self.request.material_binding.is_some())
            || self.verification.step_reports.len() > self.plan.steps.len()
            || self.verification.reference_step_reports.len() > self.plan.steps.len()
            || self.verification.findings.len() > 1000
            || self.verification.assumptions.len() > 100
            || self
                .verification
                .findings
                .iter()
                .map(|finding| finding.message.as_str())
                .chain(self.verification.assumptions.iter().map(String::as_str))
                .any(|s| s.len() > 8192)
            || self.warnings.len() > 32
            || self.warnings.iter().any(|s| s.len() > 8192)
        {
            return Err(bad("invalid returned report bounds or version"));
        }
        bytes(self, MAX_REPORT_BYTES)?;
        let input = &self.plan.inputs[0];
        let source = &input.molecule;
        if input.id != self.request.fragment.input_id
            || input.revision != self.source_revision
            || source.revision() != self.source_revision
        {
            return Err(bad("returned source input changed"));
        }
        if context(source, &self.request)? != self.context_revision {
            return Err(bad("documentary source/request context changed"));
        }
        let internal_context = crate::encoding::bounded_json::hash(&(
            ENGINE_VERSION,
            &self.source_frame.context_revision,
            &self.request,
        ))?;
        let expected = validate_documentary_preparation(
            source,
            &self.request,
            &self.source_frame,
            &internal_context,
            &self.preparation,
            &self.designs,
            &self.search,
        )?;
        if expected.revision() != self.expected.revision() {
            return Err(bad(
                "returned expected reference differs from independent literal edits",
            ));
        }
        let expected_plan = plan_from_frame(source, &self.request, &expected, &self.preparation)?;
        let expected_steps = expected_plan.steps;
        if self.plan.name != format!("{} overlap-extension PCR", self.request.fragment.role)
            || self.plan.target_revision != expected.revision()
            || crate::encoding::bounded_json::hash(&expected_steps)?
                != crate::encoding::bounded_json::hash(&self.plan.steps)?
            || self.verification.plan_revision
                != crate::planning::plan::DesignPlan::revision(&self.plan)
            || self.verification.target_revision != self.expected.revision()
            || self.verification.engine_version != verification::ENGINE_VERSION
            || self.verification.status == Status::ConsistentUnderAssumptions
                && (self.verification.reconstructed_count() != self.plan.steps.len()
                    || !self.verification.final_product().is_some_and(|p| {
                        p.sequence == self.expected.sequence && p.topology == Topology::Linear
                    }))
        {
            return Err(bad(
                "returned plan/verification/expected-reference correspondence changed",
            ));
        }
        for p in self
            .verification
            .steps
            .iter()
            .filter_map(|step| step.product.as_ref())
        {
            collagene_model::bounds::model_preflight(&[p])?;
        }
        bytes(self, MAX_REPORT_BYTES)
    }
    pub fn validate_sources(
        &self,
        source: &Molecule,
        expected: &str,
        workspace: Option<&crate::documents::workspace::Workspace>,
    ) -> Result<(), Error> {
        self.validate_binding(expected)?;
        preflight(source, &self.request, workspace)?;
        if self.source_revision != source.revision()
            || self.plan.inputs[0].molecule != *source
            || context(source, &self.request)? != expected
        {
            return Err(bad("response differs from exact retained source/request"));
        }
        Ok(())
    }
    pub fn validate_binding(&self, revision: &str) -> Result<(), Error> {
        if self.context_revision != revision {
            return Err(bad("stale source/edit/options context"));
        }
        self.validate()
    }
}

impl design::WorkBudget for Budget {
    fn reserve_work(&mut self, n: usize) -> bool {
        self.reserve(n)
    }
    fn reserve_material(&mut self, n: usize) -> bool {
        // This ledger counts copied design/evidence bytes, never DNA bases.
        // It is shared across all rows and design calls of this private job.
        let Some(total) = self.design_bytes.checked_add(n).filter(|n| *n <= 16 << 20) else {
            self.material_refusals = self.material_refusals.saturating_add(1);
            return false;
        };
        self.design_bytes = total;
        true
    }
}
