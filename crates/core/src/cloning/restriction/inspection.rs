//! Bounded recognition inspection and lazy, assumed-complete duplex products.
//! Recognition evidence is separate from substrate geometry and experimental cleavage.
use crate::{
    chemistry,
    sequence::analysis::{self, Enzyme},
};
use collagene_model::{
    Alphabet, Error, Location, Molecule, Sequence, Topology,
    restriction::{CutPlacement, Mechanism},
};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeSet, io::Write};
pub const ENGINE_VERSION: &str = "restriction-inspection-2";
const INSPECTION_ASSUMPTIONS: &str = "Recognition and reference top-strand lengths do not establish experimental cleavage. Products assume complete cleavage of intact, unmodified-in-effect duplex DNA with required cofactors and coupled-site prerequisites satisfied. These conditions are not freshly established; methylation, reagent conditions and reaction success are not assessed.";
const SCAN_ASSUMPTIONS: &str = "Recognition evidence does not establish experimental cleavage. This scan computes no physical fragments or reference top-strand product lengths; methylation, reagent conditions and reaction success are not assessed.";
const MAX_SOURCE_BYTES: usize = 32 * 1024 * 1024;
const MAX_REPORT_BYTES: usize = 16 * 1024 * 1024;
macro_rules! dto {($($x:tt)*)=>{#[derive(Debug,Clone,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]#[serde(deny_unknown_fields)]$($x)*};}
macro_rules! enumeration {($($x:tt)*)=>{#[derive(Debug,Clone,Copy,PartialEq,Eq,Serialize,Deserialize)]#[cfg_attr(feature="json-schema",derive(schemars::JsonSchema))]$($x)*};}
dto! {#[derive(PartialEq,Eq)] pub struct InspectionOptions {pub max_comparisons:u64,pub max_sites:usize,pub max_fragments:usize,pub max_report_bytes:usize}}
impl Default for InspectionOptions {
    fn default() -> Self {
        Self {
            max_comparisons: 50_000_000,
            max_sites: 10_000,
            max_fragments: 10_000,
            max_report_bytes: 4 * 1024 * 1024,
        }
    }
}
dto! {
    #[derive(PartialEq, Eq)]
    pub struct EnzymeSpec {
        pub name: String,
        pub recognition: String,
        pub mechanism: Mechanism,
    }
}
dto! {#[derive(PartialEq,Eq)] pub struct ReferenceSpan {pub start:usize,pub end:usize}}
enumeration! {pub enum SiteDiagnostic {PossibleRecognition,CutsOutsideSubstrate,AmbiguousStrandGeometry,UnsupportedMechanism}}
enumeration! {pub enum InspectionLimit {Comparisons,Sites,Fragments,ReportBytes}}
dto! {
    #[derive(PartialEq, Eq)]
    pub struct InspectionSite {
        pub index: usize,
        pub enzyme_index: usize,
        pub enzyme: String,
        pub recognition_start: usize,
        pub recognition_length: usize,
        pub reverse: bool,
        pub certain: bool,
        pub spans: Vec<ReferenceSpan>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, CutPlacement, 8>")]
        pub cuts: Vec<CutPlacement>,
        pub diagnostics: Vec<SiteDiagnostic>,
    }
}
dto! {pub struct FragmentSummary {pub index:usize,pub top_start:usize,pub bottom_start:i64,pub duplex:chemistry::DuplexSummary}}
dto! {pub struct RestrictionInspection {pub engine_version:String,pub source_role:String,pub source_revision:String,pub options_revision:String,pub geometry_revision:String,pub batch_revision:String,pub source_length:usize,pub topology:Topology,pub enzymes:Vec<EnzymeSpec>,pub options:InspectionOptions,pub sites:Vec<InspectionSite>,pub scan_complete:bool,pub products_determined:bool,pub comparisons:u64,pub limits:Vec<InspectionLimit>,pub ref_top_lengths:Option<Vec<usize>>,pub fragments:Vec<FragmentSummary>,pub diagnostics:Vec<String>}}
pub const RECIPE_KEY: &str = "restriction_inspection:recipe";
pub const MAX_RECIPE_BYTES: usize = 32 * 1024;
// Unverified producer recipe. It records a reproducible request, never imported physical authority.
dto! {pub struct UnverifiedDigestRecipe {pub schema_version:u16,pub engine_version:String,pub source_role:String,pub source_revision:String,pub geometry_revision:String,pub options_revision:String,pub inspection_revision:String,pub batch_revision:String,pub enzymes:Vec<EnzymeSpec>,pub options:InspectionOptions,pub fragment_index:usize}}
dto! {pub struct DigestProduct {pub engine_version:String,pub batch_revision:String,pub inspection_revision:String,pub source_role:String,pub source_revision:String,pub geometry_revision:String,pub options_revision:String,pub fragment_index:usize,pub molecule:Molecule,pub summary:FragmentSummary,pub enzymes:Vec<EnzymeSpec>,pub options:InspectionOptions,pub projection_findings:Vec<String>}}
fn bad(s: &str) -> Error {
    Error::Unsupported(format!("restriction inspection: {s}"))
}
struct Bound {
    used: usize,
    max: usize,
}
impl Write for Bound {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if b.len() > self.max.saturating_sub(self.used) {
            return Err(std::io::Error::other("bounded scientific evidence"));
        }
        self.used += b.len();
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
fn size<T: Serialize>(v: &T, max: usize) -> Result<usize, Error> {
    let mut w = Bound { used: 0, max };
    serde_json::to_writer(&mut w, v).map_err(|_| Error::TooLarge)?;
    Ok(w.used)
}
fn hash<T: Serialize>(v: &T) -> Result<String, Error> {
    Ok(
        blake3::hash(&serde_json::to_vec(v).map_err(|_| Error::TooLarge)?)
            .to_hex()
            .to_string(),
    )
}
fn hex(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'a'..=b'f'))
}
fn specs(enzymes: &[Enzyme]) -> Vec<EnzymeSpec> {
    enzymes
        .iter()
        .map(|e| EnzymeSpec {
            name: e.name.clone(),
            recognition: e.recognition.clone(),
            mechanism: e.mechanism.clone(),
        })
        .collect()
}
fn enzymes(specs: &[EnzymeSpec]) -> Vec<Enzyme> {
    specs
        .iter()
        .map(|e| Enzyme {
            name: e.name.clone(),
            recognition: e.recognition.clone(),
            mechanism: e.mechanism.clone(),
        })
        .collect()
}
fn role_valid(role: &str) -> bool {
    !role.is_empty() && role.len() <= 256 && role.bytes().all(|b| b.is_ascii_graphic() || b == b' ')
}
impl InspectionOptions {
    pub fn validate(&self) -> Result<(), Error> {
        if self.max_comparisons == 0
            || self.max_comparisons > 1_000_000_000
            || self.max_sites == 0
            || self.max_sites > 10_000
            || self.max_fragments == 0
            || self.max_fragments > 10_000
            || self.max_report_bytes < 4096
            || self.max_report_bytes > MAX_REPORT_BYTES
        {
            return Err(bad("invalid bounds"));
        }
        Ok(())
    }
}
fn geometry_valid(enzymes: &[Enzyme]) -> Result<(), Error> {
    if enzymes.is_empty() || enzymes.len() > 64 {
        return Err(bad("select 1–64 enzymes"));
    }
    let mut names = BTreeSet::new();
    for e in enzymes {
        if e.name.is_empty()
            || e.name.len() > 64
            || !e.name.bytes().all(|b| b.is_ascii_graphic() || b == b' ')
            || !names.insert(e.name.to_ascii_lowercase())
            || e.recognition.is_empty()
            || e.recognition.len() > 64
        {
            return Err(bad("invalid or duplicate enzyme definition"));
        }
        Sequence::dna(&e.recognition)?;
        e.mechanism.validate()?;
    }
    Ok(())
}
fn loc(l: &Location, depth: usize, nodes: &mut usize) -> Result<(), Error> {
    *nodes = nodes.saturating_add(1);
    if depth > 32 || *nodes > 100_000 {
        return Err(Error::TooLarge);
    }
    match l {
        Location::Complement(x) => loc(x, depth + 1, nodes)?,
        Location::Join(xs) | Location::Order(xs) => {
            for x in xs {
                loc(x, depth + 1, nodes)?;
            }
        }
        _ => (),
    }
    Ok(())
}
/// Bounds rich sources before validation, serialization allocation or source hashing.
pub fn source_preflight(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
) -> Result<(), Error> {
    o.validate()?;
    geometry_valid(es)?;
    if !role_valid(role) {
        return Err(bad("invalid source role"));
    }
    if m.sequence.len() > collagene_model::MAX_SEQUENCE_LEN
        || m.features.len() > 100_000
        || m.metadata.len() > 100_000
    {
        return Err(Error::TooLarge);
    }
    let mut nodes = m.features.len().saturating_add(m.metadata.len());
    for f in &m.features {
        nodes = nodes.saturating_add(f.qualifiers.len());
        loc(&f.location, 0, &mut nodes)?;
    }
    if nodes > 100_000 {
        return Err(Error::TooLarge);
    }
    size(m, MAX_SOURCE_BYTES)?;
    m.validate()?;
    if m.sequence.alphabet() != Alphabet::Dna {
        return Err(bad("requires DNA"));
    }
    Ok(())
}
pub fn batch_revision(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
) -> Result<String, Error> {
    source_preflight(role, m, es, o)?;
    hash(&(ENGINE_VERSION, role, m.revision(), specs(es), o))
}
pub fn product_revision(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    index: usize,
) -> Result<String, Error> {
    if index >= o.max_fragments {
        return Err(bad("fragment index exceeds bound"));
    }
    hash(&(
        "restriction-product-1",
        batch_revision(role, m, es, o)?,
        index,
    ))
}
fn spans(start: usize, len: usize, n: usize) -> Vec<ReferenceSpan> {
    let first = len.min(n - start);
    let mut out = vec![ReferenceSpan {
        start,
        end: start + first,
    }];
    if first < len {
        out.push(ReferenceSpan {
            start: 0,
            end: len - first,
        });
    }
    out
}
fn site(
    e: &Enzyme,
    ei: usize,
    index: usize,
    start: usize,
    reverse: bool,
    certain: bool,
    n: usize,
    t: Topology,
) -> InspectionSite {
    let len = e.recognition.len();
    let mut diagnostics = vec![];
    if !certain {
        diagnostics.push(SiteDiagnostic::PossibleRecognition);
    }
    let cuts = match e.mechanism.placed(len, start, reverse) {
        Ok(cuts) => cuts,
        Err(_) => {
            diagnostics.push(SiteDiagnostic::UnsupportedMechanism);
            vec![]
        }
    };
    let palindrome = Sequence::dna(&e.recognition)
        .and_then(|p| Ok(p.reverse_complement()? == p))
        .unwrap_or(false);
    let ambiguous = palindrome && matches!(e.mechanism.orientation_invariant(len), Ok(false));
    if ambiguous {
        diagnostics.push(SiteDiagnostic::AmbiguousStrandGeometry);
    }
    let cuts: Vec<_> = cuts
        .into_iter()
        .enumerate()
        .map(|(cut_index, raw)| CutPlacement {
            cut_index,
            raw,
            bounded: if ambiguous { None } else { raw.bounded(n, t) },
        })
        .collect();
    if cuts.iter().any(|cut| cut.bounded.is_none()) && !ambiguous {
        diagnostics.push(SiteDiagnostic::CutsOutsideSubstrate);
    }
    InspectionSite {
        index,
        enzyme_index: ei,
        enzyme: e.name.clone(),
        recognition_start: start,
        recognition_length: len,
        reverse,
        certain,
        spans: spans(start, len, n),
        cuts,
        diagnostics,
    }
}

fn summary(index: usize, f: &chemistry::DigestFragment) -> Result<FragmentSummary, Error> {
    Ok(FragmentSummary {
        index,
        top_start: f.top_start,
        bottom_start: f.bottom_start,
        duplex: f.duplex.summary()?,
    })
}
fn push_limit(r: &mut RestrictionInspection, l: InspectionLimit) {
    if !r.limits.contains(&l) {
        r.limits.push(l);
    }
}
/// Recognition evidence only, with explicit bounded partial results. This never
/// reconstructs a duplex, computes fragment lengths, or manufactures products.
/// The same source/geometry/options bindings are used by the full inspection.
pub fn scan(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
) -> Result<RestrictionInspection, Error> {
    scan_starts(role, m, es, o, None)
}
/// Recognition candidates in original-reference start windows. This produces no
/// whole-source absence, uniqueness or product claim. Circular recognition and
/// paired geometry still use the original molecule, including origin crossings.
#[cfg(not(target_arch = "wasm32"))]
pub fn scan_windows(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    windows: &[(usize, usize)],
) -> Result<(Vec<InspectionSite>, bool, u64), Error> {
    if windows.len() > 8
        || windows.is_empty()
        || windows.iter().any(|(a, b)| a >= b || *b > m.sequence.len())
        || windows.windows(2).any(|pair| pair[0].1 > pair[1].0)
    {
        return Err(bad("invalid recognition start windows"));
    }
    let scan = scan_starts(role, m, es, o, Some(windows))?;
    Ok((scan.sites, scan.scan_complete, scan.comparisons))
}
fn scan_starts(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    windows: Option<&[(usize, usize)]>,
) -> Result<RestrictionInspection, Error> {
    source_preflight(role, m, es, o)?;
    let mut r = RestrictionInspection {
        engine_version: ENGINE_VERSION.into(),
        source_role: role.into(),
        source_revision: m.revision(),
        options_revision: hash(o)?,
        geometry_revision: hash(&specs(es))?,
        batch_revision: batch_revision(role, m, es, o)?,
        source_length: m.sequence.len(),
        topology: m.topology,
        enzymes: specs(es),
        options: o.clone(),
        sites: vec![],
        scan_complete: true,
        products_determined: false,
        comparisons: 0,
        limits: vec![],
        ref_top_lengths: None,
        fragments: vec![],
        diagnostics: vec![INSPECTION_ASSUMPTIONS.into()],
    };
    if es
        .iter()
        .any(|enzyme| !enzyme.mechanism.has_complete_recognition_definition())
    {
        r.diagnostics.push("Example-only recognition: literal hits are observed lower bounds, not an exhaustive0/1-site or single-cutter classification. Tolerated supplier-cleavable alternatives are unassessed.".into());
    }
    let n = m.sequence.len();
    let bases = m.sequence.as_str().as_bytes();
    let mut bytes = size(&r, o.max_report_bytes)?; // fixed overhead must fit before scanning
    'scan: for (ei, e) in es.iter().enumerate() {
        let p = Sequence::dna(&e.recognition)?;
        if p.len() > n {
            continue;
        }
        let rc = p.reverse_complement()?;
        let mut patterns = vec![(p.as_str(), false)];
        if rc != p {
            patterns.push((rc.as_str(), true));
        }
        for (pattern, reverse) in patterns {
            let end = if m.topology == Topology::Circular {
                n
            } else {
                n - p.len() + 1
            };
            let full_window = [(0, end)];
            let starts = windows.unwrap_or(&full_window);
            for start in starts.iter().flat_map(|(a, b)| *a..(*b).min(end)) {
                let (mut certain, mut matched) = (true, true);
                for (j, b) in pattern.bytes().enumerate() {
                    if r.comparisons == o.max_comparisons {
                        push_limit(&mut r, InspectionLimit::Comparisons);
                        r.scan_complete = false;
                        break 'scan;
                    }
                    r.comparisons += 1;
                    let a = analysis::base_mask(bases[(start + j) % n]);
                    let b = analysis::base_mask(b);
                    if a & b == 0 {
                        matched = false;
                        break;
                    }
                    if a & !b != 0 {
                        certain = false;
                    }
                }
                if matched {
                    if r.sites.len() == o.max_sites {
                        push_limit(&mut r, InspectionLimit::Sites);
                        r.scan_complete = false;
                        break 'scan;
                    }
                    let s = site(e, ei, r.sites.len(), start, reverse, certain, n, m.topology);
                    let additional = size(&s, o.max_report_bytes)?.saturating_add(1);
                    if additional
                        > o.max_report_bytes
                            .saturating_sub(bytes)
                            .saturating_sub(1024)
                    {
                        push_limit(&mut r, InspectionLimit::ReportBytes);
                        r.scan_complete = false;
                        break 'scan;
                    }
                    bytes += additional;
                    r.sites.push(s);
                }
            }
        }
    }
    // Preserve the separately admitted example-only scope warning.
    r.diagnostics[0] = SCAN_ASSUMPTIONS.into();
    size(&r, o.max_report_bytes)?;
    r.validate()?;
    Ok(r)
}

/// Recognition inspection plus lazily summarized assumed-complete duplex products.
/// Existing report bindings and physical-product diagnostics remain unchanged.
pub fn inspect(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
) -> Result<RestrictionInspection, Error> {
    inspect_with_digest(role, m, es, o, || {
        chemistry::Duplex::from_molecule(m).and_then(|d| chemistry::digest(&d, es))
    })
}
/// Private fresh-native composition only. Callers must reconstruct this substrate,
/// never deserialize a producer's physical summary as input authority.
pub(crate) fn inspect_fresh_duplex(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    duplex: &chemistry::Duplex,
) -> Result<RestrictionInspection, Error> {
    duplex.validate()?;
    if duplex.top != m.sequence || duplex.topology != m.topology {
        return Err(bad("fresh duplex/reference binding differs"));
    }
    inspect_with_digest_for_source(role, m, es, o, &duplex.summary()?, || {
        chemistry::digest(duplex, es)
    })
}
pub(crate) fn inspect_with_digest(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    digest: impl FnOnce() -> Result<Vec<chemistry::DigestFragment>, Error>,
) -> Result<RestrictionInspection, Error> {
    inspect_with_digest_inner(role, m, es, o, None, digest)
}
/// Native callers supply a summary of their private freshly replayed substrate;
/// a deserialized summary alone never supplies material to the digest closure.
pub(crate) fn inspect_with_digest_for_source(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    source: &chemistry::DuplexSummary,
    digest: impl FnOnce() -> Result<Vec<chemistry::DigestFragment>, Error>,
) -> Result<RestrictionInspection, Error> {
    inspect_with_digest_inner(role, m, es, o, Some(source), digest)
}
fn inspect_with_digest_inner(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    source: Option<&chemistry::DuplexSummary>,
    digest: impl FnOnce() -> Result<Vec<chemistry::DigestFragment>, Error>,
) -> Result<RestrictionInspection, Error> {
    let mut r = scan(role, m, es, o)?;
    if let Some(source) = source {
        crate::cloning::restriction::cut_selection::source_geometry_preflight(&r, source)?;
    }
    r.diagnostics[0] = INSPECTION_ASSUMPTIONS.into();
    if r.scan_complete
        && es
            .iter()
            .all(|enzyme| enzyme.mechanism.require_cuts().is_ok())
        && r.sites.iter().all(|s| {
            s.certain && !s.cuts.is_empty() && s.cuts.iter().all(|cut| cut.bounded.is_some())
        })
    {
        let cuts: Vec<_> = r
            .sites
            .iter()
            .flat_map(|site| {
                site.cuts.iter().map(move |cut| analysis::CutSite {
                    enzyme: site.enzyme.clone(),
                    recognition_start: site.recognition_start,
                    reverse: site.reverse,
                    cut_index: cut.cut_index,
                    cleavage: cut.raw,
                    certain: site.certain,
                })
            })
            .collect();
        r.ref_top_lengths = Some(analysis::digest_lengths(m, &cuts)?);
        match digest() {
            Ok(fs) => {
                if fs.len() > o.max_fragments {
                    push_limit(&mut r, InspectionLimit::Fragments);
                    r.diagnostics.push("Complete physical fragment set exceeds the selected fragment bound; no product set is asserted.".into());
                } else {
                    r.fragments = fs
                        .iter()
                        .enumerate()
                        .map(|(i, f)| summary(i, f))
                        .collect::<Result<_, _>>()?;
                    r.products_determined = true;
                }
            }
            Err(e) => r
                .diagnostics
                .push(format!("Physical products withheld: {e}")),
        }
    } else {
        r.diagnostics.push("Physical products withheld: recognition scan is partial or contains possible sites/unavailable cuts.".into());
    }
    if size(&r, o.max_report_bytes).is_err() {
        r.fragments.clear();
        r.ref_top_lengths = None;
        r.products_determined = false;
        push_limit(&mut r, InspectionLimit::ReportBytes);
        r.diagnostics =
            vec!["Report output bound reached; product and length summaries withheld.".into()];
        while size(&r, o.max_report_bytes).is_err() {
            if r.sites.pop().is_none() {
                return Err(Error::TooLarge);
            }
            r.scan_complete = false;
        }
    }
    if let Some(source) = source {
        r.validate_with_source(source)?;
    } else {
        r.validate()?;
    }
    Ok(r)
}
/// Recompute the current science and project source annotations into one lazily requested product.
pub fn product(
    role: &str,
    m: &Molecule,
    es: &[Enzyme],
    o: &InspectionOptions,
    index: usize,
) -> Result<DigestProduct, Error> {
    let revision = product_revision(role, m, es, o, index)?;
    let report = inspect(role, m, es, o)?;
    if !report.products_determined {
        return Err(bad(
            "physical product set is not determined under this inspection",
        ));
    }
    let fs = chemistry::digest(&chemistry::Duplex::from_molecule(m)?, es)?;
    let f = fs
        .get(index)
        .ok_or_else(|| bad("fragment index does not exist"))?;
    let base: String = m
        .name
        .chars()
        .take(48)
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.') {
                c
            } else {
                '_'
            }
        })
        .collect();
    let mut molecule = f
        .duplex
        .molecule(format!("{base}_digest_fragment_{}", index + 1))?;
    let mut findings = vec![];
    crate::verification::projection::project_digest_annotations(
        m,
        f,
        &mut molecule,
        &mut findings,
    )?;
    molecule.metadata.insert(
        "restriction_inspection:engine".into(),
        ENGINE_VERSION.into(),
    );
    molecule.metadata.insert(
        "restriction_inspection:batch_revision".into(),
        revision.clone(),
    );
    molecule.metadata.insert(
        "restriction_inspection:source_revision".into(),
        report.source_revision.clone(),
    );
    molecule.metadata.insert("restriction_inspection:assumption".into(),"Assumed complete cleavage; producer recipe is descriptive and cannot restore physical authority.".into());
    let recipe = UnverifiedDigestRecipe {
        schema_version: 2,
        engine_version: ENGINE_VERSION.into(),
        source_role: role.into(),
        source_revision: report.source_revision.clone(),
        geometry_revision: report.geometry_revision.clone(),
        options_revision: report.options_revision.clone(),
        inspection_revision: report.batch_revision.clone(),
        batch_revision: revision.clone(),
        enzymes: specs(es),
        options: o.clone(),
        fragment_index: index,
    };
    recipe.validate()?;
    molecule.metadata.insert(
        RECIPE_KEY.into(),
        serde_json::to_string(&recipe).map_err(|_| Error::TooLarge)?,
    );
    let p = DigestProduct {
        engine_version: ENGINE_VERSION.into(),
        batch_revision: revision,
        inspection_revision: report.batch_revision,
        source_role: role.into(),
        source_revision: report.source_revision,
        geometry_revision: report.geometry_revision,
        options_revision: report.options_revision,
        fragment_index: index,
        molecule,
        summary: summary(index, f)?,
        enzymes: specs(es),
        options: o.clone(),
        projection_findings: findings,
    };
    p.validate()?;
    size(&p, MAX_SOURCE_BYTES)?;
    Ok(p)
}
fn duplex_same(a: &chemistry::DuplexSummary, b: &chemistry::DuplexSummary) -> bool {
    a.model == b.model
        && a.top_length == b.top_length
        && a.bottom_length == b.bottom_length
        && a.bottom_start == b.bottom_start
        && a.topology == b.topology
        && a.ends == b.ends
        && a.nicks == b.nicks
        && a.covalently_closed_in_model == b.covalently_closed_in_model
}
/// Validate borrowed descriptor shapes before any conversion, clone or hash.
fn specs_valid(es: &[EnzymeSpec]) -> Result<(), Error> {
    if es.is_empty()
        || es.len() > 64
        || es.iter().any(|e| {
            e.name.is_empty()
                || e.name.len() > 64
                || e.recognition.is_empty()
                || e.recognition.len() > 64
        })
    {
        return Err(bad("invalid enzyme descriptor bounds"));
    }
    geometry_valid(&enzymes(es))
}
fn version(s: &str) -> bool {
    !s.is_empty() && s.len() <= 128 && s.bytes().all(|b| b.is_ascii_graphic())
}
fn summary_valid(s: &FragmentSummary, n: usize) -> Result<(), Error> {
    summary_valid_for_source(s, n, n)
}
fn summary_valid_for_source(s: &FragmentSummary, n: usize, bottom_n: usize) -> Result<(), Error> {
    let extent = n.max(bottom_n);
    let d = &s.duplex;
    if s.top_start >= n
        || d.top_length == 0
        || d.top_length > n
        || d.bottom_length == 0
        || d.bottom_length > bottom_n
        || d.bottom_start.unsigned_abs() > extent as u64
        || s.bottom_start.unsigned_abs() > 2 * extent as u64
        || d.nicks.len() > 10_000
        || d.model.len() > 256
        || d.ends
            .as_ref()
            .is_some_and(|(a, b)| a.overhang.len() > extent || b.overhang.len() > extent)
    {
        return Err(bad("invalid fragment summary"));
    }
    if (d.topology == Topology::Circular) != d.ends.is_none() {
        return Err(bad("fragment topology/end mismatch"));
    }
    Ok(())
}
impl RestrictionInspection {
    /// Complete nominal recognition coverage, not experimental cleavage.
    /// Exact counts additionally require every relevant site to be certain.
    pub fn recognition_coverage_complete(&self) -> bool {
        self.scan_complete
            && self
                .enzymes
                .iter()
                .all(|enzyme| enzyme.mechanism.has_complete_recognition_definition())
    }

    /// Bounded structural validation only. Historical reports are evidence, never science authority.
    pub fn validate(&self) -> Result<(), Error> {
        self.validate_inner(None)
    }
    /// Documentary conservation against an explicitly supplied actual source
    /// contour. This does not restore private material from the summary.
    pub fn validate_with_source(&self, source: &chemistry::DuplexSummary) -> Result<(), Error> {
        self.validate_inner(Some(source))
    }
    fn validate_inner(&self, source: Option<&chemistry::DuplexSummary>) -> Result<(), Error> {
        if let Some(source) = source {
            crate::cloning::restriction::cut_selection::source_geometry_preflight(self, source)?;
        }
        let bottom_length = source.map_or(self.source_length, |source| source.bottom_length);
        self.options.validate()?;
        specs_valid(&self.enzymes)?;
        if !version(&self.engine_version)
            || !role_valid(&self.source_role)
            || self.source_length == 0
            || self.source_length > collagene_model::MAX_SEQUENCE_LEN
            || ![
                &self.source_revision,
                &self.options_revision,
                &self.geometry_revision,
                &self.batch_revision,
            ]
            .iter()
            .all(|s| hex(s))
            || self.options_revision != hash(&self.options)?
            || self.geometry_revision != hash(&self.enzymes)?
            || self.batch_revision
                != hash(&(
                    &self.engine_version,
                    &self.source_role,
                    &self.source_revision,
                    &self.enzymes,
                    &self.options,
                ))?
            || self.comparisons > self.options.max_comparisons
            || self.sites.len() > self.options.max_sites
            || self.fragments.len() > self.options.max_fragments
            || self.limits.len() > 4
            || self.diagnostics.len() > 16
            || self.diagnostics.iter().any(|s| s.len() > 4096)
        {
            return Err(bad("invalid report shape/bindings"));
        }
        let mut limits = BTreeSet::new();
        if self.limits.iter().any(|l| !limits.insert(*l as u8)) {
            return Err(bad("duplicate limits"));
        }
        for (i, s) in self.sites.iter().enumerate() {
            let e = self
                .enzymes
                .get(s.enzyme_index)
                .ok_or_else(|| bad("site enzyme index"))?;
            if s.index != i
                || s.spans.is_empty()
                || s.spans.len() > 2
                || s.diagnostics.len() > 3
                || s.enzyme != e.name
                || s.recognition_start >= self.source_length
                || s.recognition_length != e.recognition.len()
                || s.recognition_length > self.source_length
                || self.topology == Topology::Linear
                    && s.recognition_start + s.recognition_length > self.source_length
            {
                return Err(bad("invalid recognition evidence"));
            }
            let expected = site(
                &enzymes(std::slice::from_ref(e))[0],
                s.enzyme_index,
                i,
                s.recognition_start,
                s.reverse,
                s.certain,
                self.source_length,
                self.topology,
            );
            if s != &expected {
                return Err(bad("site coordinates/diagnostics disagree with geometry"));
            }
        }
        if !self.scan_complete && self.limits.is_empty()
            || self.scan_complete
                && self
                    .limits
                    .iter()
                    .any(|l| matches!(l, InspectionLimit::Comparisons | InspectionLimit::Sites))
        {
            return Err(bad("scan completeness disagrees with limits"));
        }
        let eligible = self.scan_complete
            && self
                .enzymes
                .iter()
                .all(|enzyme| enzyme.mechanism.require_cuts().is_ok())
            && self.sites.iter().all(|s| {
                s.certain && !s.cuts.is_empty() && s.cuts.iter().all(|cut| cut.bounded.is_some())
            });
        if !eligible && (self.ref_top_lengths.is_some() || self.products_determined) {
            return Err(bad(
                "partial/possible evidence cannot establish products or lengths",
            ));
        }
        if let Some(lengths) = &self.ref_top_lengths {
            if lengths.is_empty()
                || lengths.len() > self.options.max_sites + 1
                || lengths.iter().any(|l| *l == 0 || *l > self.source_length)
                || lengths.iter().sum::<usize>() != self.source_length
            {
                return Err(bad("invalid reference lengths"));
            }
        }
        if self.products_determined {
            if self.fragments.is_empty()
                || !self.limits.is_empty()
                || self.ref_top_lengths.is_none()
            {
                return Err(bad("invalid product completeness"));
            }
            let mut total = 0usize;
            let mut bottom_total = 0usize;
            for (i, s) in self.fragments.iter().enumerate() {
                if s.index != i {
                    return Err(bad("fragment order"));
                }
                summary_valid_for_source(s, self.source_length, bottom_length)?;
                total = total.saturating_add(s.duplex.top_length);
                bottom_total = bottom_total.saturating_add(s.duplex.bottom_length);
            }
            if total != self.source_length || bottom_total != bottom_length {
                return Err(bad("fragment strand accounting"));
            }
        } else if !self.fragments.is_empty() {
            return Err(bad("undetermined product summaries"));
        }
        size(self, self.options.max_report_bytes)?;
        Ok(())
    }
    pub fn validate_bindings_for(
        &self,
        role: &str,
        m: &Molecule,
        es: &[Enzyme],
        o: &InspectionOptions,
    ) -> Result<(), Error> {
        source_preflight(role, m, es, o)?;
        self.validate()?;
        if self.engine_version != ENGINE_VERSION
            || self.source_role != role
            || self.source_revision != m.revision()
            || self.source_length != m.sequence.len()
            || self.topology != m.topology
            || self.enzymes != specs(es)
            || self.options != *o
            || self.batch_revision != batch_revision(role, m, es, o)?
        {
            return Err(bad("stale report/source/options/geometry binding"));
        }
        Ok(())
    }
}
impl DigestProduct {
    /// Shape and producer binding checks only; serialized recipes do not restore physical authority.
    pub fn validate(&self) -> Result<(), Error> {
        self.options.validate()?;
        specs_valid(&self.enzymes)?;
        if !version(&self.engine_version)
            || !role_valid(&self.source_role)
            || self.fragment_index >= self.options.max_fragments
            || self.summary.index != self.fragment_index
            || ![
                &self.source_revision,
                &self.options_revision,
                &self.geometry_revision,
                &self.batch_revision,
                &self.inspection_revision,
            ]
            .iter()
            .all(|s| hex(s))
            || self.options_revision != hash(&self.options)?
            || self.geometry_revision != hash(&self.enzymes)?
            || self.inspection_revision
                != hash(&(
                    &self.engine_version,
                    &self.source_role,
                    &self.source_revision,
                    &self.enzymes,
                    &self.options,
                ))?
            || self.batch_revision
                != hash(&(
                    "restriction-product-1",
                    &self.inspection_revision,
                    self.fragment_index,
                ))?
            || self.projection_findings.len() > 101
            || self.projection_findings.iter().any(|s| s.len() > 8192)
        {
            return Err(bad("invalid product shape/binding"));
        }
        let m = &self.molecule;
        let d = &self.summary.duplex;
        if m.sequence.len() != d.top_length
            || m.topology != d.topology
            || m.sequence.alphabet() != Alphabet::Dna
            || m.original_genbank.is_some()
            || m.metadata.contains_key("embl.original_record")
        {
            return Err(bad("derived product/evidence contradiction"));
        }
        source_preflight(&self.source_role, m, &enzymes(&self.enzymes), &self.options)?;
        summary_valid(&self.summary, collagene_model::MAX_SEQUENCE_LEN)?;
        let metadata = |key: &str, value: &str| m.metadata.get(key).is_some_and(|v| v == value);
        if !metadata("restriction_inspection:engine", &self.engine_version)
            || !metadata(
                "restriction_inspection:batch_revision",
                &self.batch_revision,
            )
            || !metadata(
                "restriction_inspection:source_revision",
                &self.source_revision,
            )
        {
            return Err(bad("product metadata binding"));
        }
        let recipe =
            unverified_recipe(m)?.ok_or_else(|| bad("missing unverified producer recipe"))?;
        if recipe.engine_version != self.engine_version
            || recipe.source_role != self.source_role
            || recipe.source_revision != self.source_revision
            || recipe.geometry_revision != self.geometry_revision
            || recipe.options_revision != self.options_revision
            || recipe.inspection_revision != self.inspection_revision
            || recipe.batch_revision != self.batch_revision
            || recipe.enzymes != self.enzymes
            || recipe.options != self.options
            || recipe.fragment_index != self.fragment_index
        {
            return Err(bad("product recipe binding contradiction"));
        }
        let raw = m
            .metadata
            .get("duplex_model")
            .ok_or_else(|| bad("missing duplex summary"))?;
        let summary: chemistry::DuplexSummary =
            serde_json::from_str(raw).map_err(|_| bad("invalid duplex summary"))?;
        if !duplex_same(&summary, d) {
            return Err(bad("product summary contradiction"));
        }
        size(self, MAX_SOURCE_BYTES)?;
        Ok(())
    }
    pub fn validate_bindings_for(
        &self,
        role: &str,
        m: &Molecule,
        es: &[Enzyme],
        o: &InspectionOptions,
        index: usize,
    ) -> Result<(), Error> {
        source_preflight(role, m, es, o)?;
        self.validate()?;
        summary_valid(&self.summary, m.sequence.len())?;
        if self.engine_version != ENGINE_VERSION
            || self.source_role != role
            || self.source_revision != m.revision()
            || self.fragment_index != index
            || self.enzymes != specs(es)
            || self.options != *o
            || self.batch_revision != product_revision(role, m, es, o, index)?
        {
            return Err(bad("stale product/source/options/geometry binding"));
        }
        Ok(())
    }
}

impl UnverifiedDigestRecipe {
    /// Shape/hash binding only; importing this value does not establish cleavage or chemistry.
    pub fn validate(&self) -> Result<(), Error> {
        self.options.validate()?;
        specs_valid(&self.enzymes)?;
        if self.schema_version != 2
            || !version(&self.engine_version)
            || !role_valid(&self.source_role)
            || self.fragment_index >= self.options.max_fragments
            || ![
                &self.source_revision,
                &self.geometry_revision,
                &self.options_revision,
                &self.inspection_revision,
                &self.batch_revision,
            ]
            .iter()
            .all(|s| hex(s))
            || self.geometry_revision != hash(&self.enzymes)?
            || self.options_revision != hash(&self.options)?
            || self.inspection_revision
                != hash(&(
                    &self.engine_version,
                    &self.source_role,
                    &self.source_revision,
                    &self.enzymes,
                    &self.options,
                ))?
            || self.batch_revision
                != hash(&(
                    "restriction-product-1",
                    &self.inspection_revision,
                    self.fragment_index,
                ))?
        {
            return Err(bad("invalid unverified producer recipe"));
        }
        size(self, MAX_RECIPE_BYTES)?;
        Ok(())
    }
}
/// Read bounded native producer data only. Call `product` with the exact source for fresh science.
pub fn unverified_recipe(m: &Molecule) -> Result<Option<UnverifiedDigestRecipe>, Error> {
    let Some(raw) = m.metadata.get(RECIPE_KEY) else {
        return Ok(None);
    };
    if raw.len() > MAX_RECIPE_BYTES {
        return Err(Error::TooLarge);
    }
    let recipe: UnverifiedDigestRecipe =
        serde_json::from_str(raw).map_err(|_| bad("invalid producer recipe JSON"))?;
    recipe.validate()?;
    Ok(Some(recipe))
}
