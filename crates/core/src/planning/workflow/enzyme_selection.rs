//! Source-bound enzyme choices. Native scanning never substitutes cropped product DNA.
use super::Workflow;
use crate::cloning::restriction::{catalog, inspection, setups::Recipe};
use collagene_model::{Molecule, Topology, restriction::CutPlacement};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DigestCapture {
    pub recipe: Recipe,
    pub context_revision: String,
    pub fragment_index: usize,
    pub top_start: usize,
    pub top_length: usize,
    pub bottom_start: i64,
    pub bottom_length: usize,
}
#[cfg(all(test, not(target_arch = "wasm32")))]
thread_local! {
    static CAPTURE_INSPECTIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}
#[cfg(all(test, not(target_arch = "wasm32")))]
pub(super) fn take_capture_inspection_count() -> usize {
    CAPTURE_INSPECTIONS.with(|count| count.replace(0))
}
impl DigestCapture {
    pub fn validate_source(&self, source: &Molecule) -> Result<(), String> {
        self.recipe.validate().map_err(|e| e.to_string())?;
        if source.revision() != self.recipe.source.revision
            || self.top_length == 0
            || self.bottom_length == 0
            || self.top_length > source.sequence.len()
            || self.top_start >= source.sequence.len()
            || self.fragment_index > 10_000
            || self.context_revision.len() != 64
            || !self.context_revision.bytes().all(|b| b.is_ascii_hexdigit())
        {
            return Err("Digest capture differs from its original source.".into());
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn inspect_source(
        &self,
        source: &Molecule,
    ) -> Result<crate::material::derivation::digest::DigestPreview, String> {
        self.validate_source(source)?;
        #[cfg(test)]
        CAPTURE_INSPECTIONS.with(|count| count.set(count.get() + 1));
        self.recipe
            .inspect(source)
            .map_err(|error| error.to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn validate_inspection(
        &self,
        preview: &crate::material::derivation::digest::DigestPreview,
    ) -> Result<(), String> {
        let fragment = preview
            .inspection
            .fragments
            .get(self.fragment_index)
            .ok_or("Selected digest fragment is unavailable.")?;
        if preview.context_revision != self.context_revision
            || !preview.inspection.scan_complete
            || !preview.inspection.products_determined
            || preview.incomplete
            || fragment.index != self.fragment_index
            || fragment.duplex.topology != Topology::Linear
            || (
                fragment.top_start,
                fragment.duplex.top_length,
                fragment.bottom_start,
                fragment.duplex.bottom_length,
            ) != (
                self.top_start,
                self.top_length,
                self.bottom_start,
                self.bottom_length,
            )
        {
            return Err("Digest source, settings or selected strand geometry changed.".into());
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Settings {
    /// Empty selects the installed catalog; explicit IDs preserve user filtering.
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 1024>")]
    pub enzyme_ids: Vec<String>,
    pub unique_only: bool,
    pub max_distance: usize,
    pub max_sites: usize,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            enzyme_ids: vec![],
            unique_only: false,
            max_distance: 100,
            max_sites: 128,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PairedCut {
    pub top: i64,
    pub bottom: i64,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Site {
    pub enzyme_id: String,
    pub enzyme: String,
    pub recognition_start: usize,
    pub recognition_length: usize,
    pub reverse: bool,
    pub certain: bool,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, CutPlacement, 8>")]
    pub cuts: Vec<CutPlacement>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PairedCut, 8>")]
    pub projected_cuts: Vec<PairedCut>,
    /// Recognition start in the placed component's oriented coordinate system.
    pub position: i64,
    /// Signed displacement of the nearest actual paired cut from each boundary.
    pub distance_5: Option<i64>,
    pub distance_3: Option<i64>,
    /// Distinct paired breaks across the entire original source, not local sites.
    pub paired_breaks: usize,
    /// False for ambiguous recognition, unsupported mechanisms or partial scans.
    pub unique_count_complete: bool,
}
/// A physical cut identity in the original source, independent of shortlist order.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum EndChoice {
    SourceStart,
    SourceEnd,
    Cut {
        enzyme_id: String,
        recognition_start: usize,
        reverse: bool,
        cut_index: usize,
    },
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EndSelection {
    pub five: EndChoice,
    pub three: EndChoice,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResolvedFragment {
    pub enzymes: Vec<String>,
    pub fragment_index: usize,
    /// Original-source span of the placed strand; circular end may be unwrapped.
    pub start: usize,
    pub end: usize,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub request_fingerprint: String,
    pub component: String,
    pub source_revision: String,
    pub source_length: usize,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Site, 512>")]
    pub sites: Vec<Site>,
    pub truncated: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub selected_fragment: Option<ResolvedFragment>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub selection_error: Option<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub component: String,
    pub source: Molecule,
    pub binding: crate::material::lineage::EventBinding,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
    pub settings: Settings,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub selected_ends: Option<EndSelection>,
}
impl Request {
    pub fn from_workflow(
        workflow: &Workflow,
        component: &str,
        reverse: bool,
        settings: Settings,
    ) -> Result<Self, String> {
        let part = workflow.component(component)?;
        let source = workflow
            .plan
            .inputs
            .iter()
            .find(|p| p.id == component)
            .ok_or("Component source is missing.")?
            .molecule
            .clone();
        let request = Self {
            component: component.into(),
            binding: crate::material::lineage::EventBinding {
                document_id: part.document.clone(),
                event_id: part.event.clone(),
                revision: source.revision(),
            },
            source,
            start: part.start,
            end: part.end,
            reverse,
            settings,
            selected_ends: None,
        };
        request.validate()?;
        Ok(request)
    }
    pub fn validate(&self) -> Result<(), String> {
        collagene_model::bounds::model_preflight(&[&self.source]).map_err(|e| e.to_string())?;
        self.source.validate().map_err(|e| e.to_string())?;
        let n = self.source.sequence.len();
        if n > 500_000
            || self.start >= n
            || self.start >= self.end
            || self.end - self.start > n
            || self.source.topology == Topology::Linear && self.end > n
            || self.component.is_empty()
            || self.component.len() > 256
            || self
                .settings
                .enzyme_ids
                .iter()
                .any(|id| id.is_empty() || id.len() > 96 || id.chars().any(char::is_control))
            || self.settings.enzyme_ids.len() > 1024
            || self.settings.max_distance > 10_000
            || self.settings.max_sites == 0
            || self.settings.max_sites > 512
            || self.binding.revision != self.source.revision()
        {
            return Err("Enzyme shortlist source, range or limits are invalid.".into());
        }
        if let Some(selected) = &self.selected_ends {
            for choice in [&selected.five, &selected.three] {
                match choice {
                    EndChoice::Cut {
                        enzyme_id,
                        recognition_start,
                        cut_index,
                        ..
                    } if enzyme_id.is_empty()
                        || enzyme_id.len() > 96
                        || *recognition_start >= n
                        || *cut_index >= 8 =>
                    {
                        return Err("Selected cut is outside this source.".into());
                    }
                    EndChoice::SourceStart | EndChoice::SourceEnd
                        if self.source.topology != Topology::Linear =>
                    {
                        return Err("A circular source has no free end.".into());
                    }
                    _ => (),
                }
            }
        }
        crate::cloning::restriction::history::source_role(&self.binding)
            .map_err(|e| e.to_string())?;
        Ok(())
    }
    pub fn fingerprint(&self) -> Result<String, String> {
        self.validate()?;
        crate::encoding::bounded_json::hash(&(
            "workflow-enzyme-selection-2",
            &self.component,
            &self.binding,
            self.start,
            self.end,
            self.reverse,
            &self.settings,
            &self.selected_ends,
        ))
        .map_err(|e| e.to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Report, String> {
        if self.selected_ends.is_none() {
            return scan(self);
        }
        // Resolving a pair must not rescan and recount the whole enzyme catalog.
        self.validate()?;
        let mut report = Report::empty(self)?;
        match resolve_ends(self) {
            Ok(fragment) => report.selected_fragment = Some(fragment),
            Err(error) => report.selection_error = Some(error),
        }
        report.validate_receipt_for(self)?;
        Ok(report)
    }
}
impl Report {
    fn empty(request: &Request) -> Result<Self, String> {
        Ok(Self {
            request_fingerprint: request.fingerprint()?,
            component: request.component.clone(),
            source_revision: request.source.revision(),
            source_length: request.source.sequence.len(),
            start: request.start,
            end: request.end,
            reverse: request.reverse,
            sites: vec![],
            truncated: false,
            selected_fragment: None,
            selection_error: None,
        })
    }

    /// Cheap response binding; authoritative scanning occurs only in the native owner.
    pub fn validate_receipt_for(&self, request: &Request) -> Result<(), String> {
        if self.request_fingerprint != request.fingerprint()?
            || self.component != request.component
            || self.source_revision != request.binding.revision
            || self.source_length != request.source.sequence.len()
            || self.start != request.start
            || self.end != request.end
            || self.reverse != request.reverse
            || self.sites.len() > request.settings.max_sites
        {
            return Err("Enzyme shortlist no longer matches this component.".into());
        }
        if request.selected_ends.is_some()
            && self.selected_fragment.is_some() == self.selection_error.is_some()
            || self.selected_fragment.is_some() && self.selection_error.is_some()
            || request.selected_ends.is_none()
                && (self.selected_fragment.is_some() || self.selection_error.is_some())
            || self
                .selection_error
                .as_ref()
                .is_some_and(|error| error.is_empty() || error.len() > 512)
        {
            return Err("Invalid cut-selection response.".into());
        }
        if let Some(fragment) = &self.selected_fragment {
            let n = request.source.sequence.len();
            let mut selected_ids = request
                .selected_ends
                .as_ref()
                .into_iter()
                .flat_map(|ends| [&ends.five, &ends.three])
                .filter_map(|end| match end {
                    EndChoice::Cut { enzyme_id, .. } => Some(enzyme_id.clone()),
                    _ => None,
                })
                .collect::<Vec<_>>();
            selected_ids.sort();
            selected_ids.dedup();
            if fragment.enzymes != selected_ids
                || fragment.enzymes.is_empty()
                || fragment.enzymes.len() > 2
                || fragment.fragment_index >= 128
                || fragment.start >= n
                || fragment.start >= fragment.end
                || fragment.end - fragment.start > n
                || request.source.topology == Topology::Linear && fragment.end > n
            {
                return Err("Invalid selected fragment geometry.".into());
            }
        }
        let halo = request.source.sequence.len() as i64 * 2
            + i64::from(collagene_model::restriction::MAX_RELATIVE_BOUNDARY)
            + 64;
        let within = |position: i64| (-halo..=halo).contains(&position);
        for site in &self.sites {
            if site.enzyme_id.is_empty()
                || site.enzyme_id.len() > 96
                || site.enzyme.len() > 64
                || site.recognition_start >= request.source.sequence.len()
                || site.recognition_length == 0
                || site.recognition_length > 64
                || !within(site.position)
                || site.distance_5.is_some_and(|p| !within(p))
                || site.distance_3.is_some_and(|p| !within(p))
                || site
                    .projected_cuts
                    .iter()
                    .any(|cut| !within(cut.top) || !within(cut.bottom))
                || site.paired_breaks > 80_000
                || site.cuts.len() > 8
                || site.projected_cuts.len() > 8
            {
                return Err("Enzyme shortlist contains invalid site geometry.".into());
            }
            for cut in &site.cuts {
                cut.validate_shape(request.source.sequence.len())
                    .map_err(|e| e.to_string())?;
            }
        }
        Ok(())
    }
}

/// Signed displacement to an individual displayed end. Circular ends independently
/// use their nearest image, so one cut can serve both ends of a full-circle input.
pub fn endpoint_distance(
    position: i64,
    endpoint: i64,
    source_length: usize,
    circular: bool,
) -> i64 {
    let distance = position - endpoint;
    if !circular || source_length == 0 {
        return distance;
    }
    let length = source_length as i64;
    let remainder = distance.rem_euclid(length);
    if remainder > length / 2 {
        remainder - length
    } else {
        remainder
    }
}

/// Pick the circular image closest to the selected interval, preserving signed distances.
fn coordinate(boundary: i64, start: usize, end: usize, n: usize, circular: bool) -> i64 {
    let x = boundary - start as i64;
    if !circular {
        return x;
    }
    let length = (end - start) as i64;
    [-1, 0, 1, 2]
        .into_iter()
        .map(|turn| x + turn * n as i64)
        .min_by_key(|at| {
            if *at < 0 {
                -*at
            } else if *at > length {
                *at - length
            } else {
                0
            }
        })
        .unwrap_or(x)
}
fn oriented(
    boundary: i64,
    start: usize,
    end: usize,
    n: usize,
    circular: bool,
    reverse: bool,
) -> i64 {
    let at = coordinate(boundary, start, end, n, circular);
    if reverse {
        (end - start) as i64 - at
    } else {
        at
    }
}

fn candidate_windows(request: &Request) -> Vec<(usize, usize)> {
    // Relative cuts are bounded by MAX_RELATIVE_BOUNDARY; recognition itself
    // may add another 64 bases when the enzyme is encountered on the other strand.
    let halo = request.settings.max_distance
        + collagene_model::restriction::MAX_RELATIVE_BOUNDARY as usize
        + 64;
    let n = request.source.sequence.len();
    let mut windows = Vec::new();
    for boundary in [request.start, request.end] {
        if request.source.topology == Topology::Circular {
            if halo.saturating_mul(2) >= n {
                return vec![(0, n)];
            }
            let center = boundary % n;
            if center < halo {
                windows.push((0, center + halo));
                windows.push((n - (halo - center), n));
            } else if center + halo > n {
                windows.push((center - halo, n));
                windows.push((0, center + halo - n));
            } else {
                windows.push((center - halo, center + halo));
            }
        } else {
            windows.push((
                boundary.saturating_sub(halo),
                boundary.saturating_add(halo).min(n),
            ));
        }
    }
    windows.retain(|(a, b)| a < b);
    windows.sort_unstable();
    let mut merged: Vec<(usize, usize)> = Vec::new();
    for (a, b) in windows {
        if let Some(last) = merged.last_mut().filter(|last| last.1 >= a) {
            last.1 = last.1.max(b);
        } else {
            merged.push((a, b));
        }
    }
    merged
}
fn distance_rank(site: &Site) -> (i64, &str, i64) {
    (
        site.distance_5
            .into_iter()
            .chain(site.distance_3)
            .map(i64::abs)
            .min()
            .unwrap_or(i64::MAX),
        &site.enzyme,
        site.position,
    )
}
#[cfg(not(target_arch = "wasm32"))]
fn scan(request: &Request) -> Result<Report, String> {
    use catalog::catalog::browsing::SelectionCatalog;
    use std::collections::BTreeSet;
    request.validate()?;
    let settings = &request.settings;
    let source = &request.source;
    let catalog = catalog::browsing_catalog().map_err(|e| e.to_string())?;
    let ids = if settings.enzyme_ids.is_empty() {
        catalog
            .enzymes()
            .iter()
            .map(|e| e.id.clone())
            .collect::<Vec<_>>()
    } else {
        settings.enzyme_ids.clone()
    };
    if ids.iter().collect::<BTreeSet<_>>().len() != ids.len() {
        return Err("Select distinct enzymes.".into());
    }
    let mut result = Report::empty(request)?;
    let windows = candidate_windows(request);
    let mut remaining = 100_000_000u64;
    // First discover *all* nearby candidates. Catalog order must never silently
    // hide a closer enzyme behind unrelated long whole-source scans.
    for chunk in ids.chunks(64) {
        if remaining == 0 {
            return Err(
                "Too many nearby sites. Reduce the distance or choose fewer enzymes.".into(),
            );
        }
        let selection = catalog::select(&catalog, chunk).map_err(|e| e.to_string())?;
        let enzymes = selection
            .recognition_enzymes(&catalog)
            .map_err(|e| e.to_string())?;
        let options = inspection::InspectionOptions {
            max_comparisons: remaining,
            ..Default::default()
        };
        let (sites, complete, comparisons) =
            inspection::scan_windows(&request.component, source, &enzymes, &options, &windows)
                .map_err(|e| e.to_string())?;
        remaining = remaining.saturating_sub(comparisons);
        if !complete {
            return Err(
                "Too many nearby sites. Reduce the distance or choose fewer enzymes.".into(),
            );
        }
        for site in sites {
            let selected = &selection.enzymes[site.enzyme_index];
            let convert = |at| {
                oriented(
                    at,
                    request.start,
                    request.end,
                    source.sequence.len(),
                    source.topology == Topology::Circular,
                    request.reverse,
                )
            };
            let length = (request.end - request.start) as i64;
            let projected_cuts = site
                .cuts
                .iter()
                .filter_map(|c| c.require_pair().ok())
                .map(|(raw, bounded)| {
                    let anchor = if request.reverse {
                        bounded.bottom
                    } else {
                        bounded.top
                    };
                    let top = convert(i64::from(anchor));
                    // Keep the paired stagger continuous when either strand
                    // crosses coordinate zero; never independently wrap bonds.
                    PairedCut {
                        top,
                        bottom: top + i64::from(raw.bottom) - i64::from(raw.top),
                    }
                })
                .collect::<Vec<_>>();
            let distance_5 = projected_cuts
                .iter()
                .map(|p| {
                    endpoint_distance(
                        p.top,
                        0,
                        source.sequence.len(),
                        source.topology == Topology::Circular,
                    )
                })
                .min_by_key(|p| p.abs());
            let distance_3 = projected_cuts
                .iter()
                .map(|p| {
                    endpoint_distance(
                        p.top,
                        length,
                        source.sequence.len(),
                        source.topology == Topology::Circular,
                    )
                })
                .min_by_key(|p| p.abs());
            if distance_5
                .into_iter()
                .chain(distance_3)
                .all(|d| d.unsigned_abs() > settings.max_distance as u64)
            {
                continue;
            }
            let position = convert(
                site.recognition_start as i64
                    + if request.reverse {
                        site.recognition_length as i64
                    } else {
                        0
                    },
            );
            result.sites.push(Site {
                enzyme_id: selected.id.clone(),
                enzyme: site.enzyme,
                recognition_start: site.recognition_start,
                recognition_length: site.recognition_length,
                reverse: site.reverse ^ request.reverse,
                certain: site.certain,
                cuts: site.cuts,
                projected_cuts,
                position,
                distance_5,
                distance_3,
                paired_breaks: 0,
                unique_count_complete: false,
            });
        }
        if result.sites.len() > 4096 {
            return Err(
                "Too many nearby sites. Reduce the distance or choose fewer enzymes.".into(),
            );
        }
    }
    result
        .sites
        .sort_by(|a, b| distance_rank(a).cmp(&distance_rank(b)));
    let mut counted = BTreeSet::new();
    let ordered_ids = result
        .sites
        .iter()
        .filter_map(|s| {
            counted
                .insert(s.enzyme_id.clone())
                .then_some(s.enzyme_id.clone())
        })
        .collect::<Vec<_>>();
    for id in ordered_ids {
        if remaining == 0 {
            result.truncated = true;
            break;
        }
        let selection = catalog::select(&catalog, &[id.clone()]).map_err(|e| e.to_string())?;
        let enzymes = selection
            .recognition_enzymes(&catalog)
            .map_err(|e| e.to_string())?;
        let options = inspection::InspectionOptions {
            max_comparisons: remaining,
            ..Default::default()
        };
        let report = inspection::scan(&request.component, source, &enzymes, &options)
            .map_err(|e| e.to_string())?;
        remaining = remaining.saturating_sub(report.comparisons);
        let selected = &selection.enzymes[0];
        let complete = report.scan_complete
            && selected
                .enzyme
                .mechanism
                .has_complete_recognition_definition()
            && selected.requirement == catalog::catalog::CleavageRequirement::None
            && report
                .sites
                .iter()
                .all(|s| s.certain && s.diagnostics.is_empty());
        let breaks = report
            .sites
            .iter()
            .flat_map(|s| &s.cuts)
            .filter_map(|c| c.require_pair().ok().map(|(_, p)| (p.top, p.bottom)))
            .collect::<BTreeSet<_>>();
        for site in result.sites.iter_mut().filter(|s| s.enzyme_id == id) {
            site.paired_breaks = breaks.len();
            site.unique_count_complete = complete;
        }
        result.truncated |= !report.scan_complete;
    }
    if settings.unique_only {
        result
            .sites
            .retain(|s| s.unique_count_complete && s.paired_breaks == 1);
    }
    if result.sites.len() > settings.max_sites {
        result.sites.truncate(settings.max_sites);
        result.truncated = true;
    }
    result.validate_receipt_for(request)?;
    Ok(result)
}

/// Resolve the two explicit endpoints through the existing native digest owner.
/// This proposes a source recipe; workflow reconstruction remains the authority for
/// inherited material and final assembly chemistry.
#[cfg(not(target_arch = "wasm32"))]
fn resolve_ends(request: &Request) -> Result<ResolvedFragment, String> {
    use crate::cloning::restriction::cut_selection::{self, Boundary, Choice};
    let selected = request.selected_ends.as_ref().ok_or("Choose both cuts.")?;
    let mut ids = [&selected.five, &selected.three]
        .into_iter()
        .filter_map(|end| {
            if let EndChoice::Cut { enzyme_id, .. } = end {
                Some(enzyme_id.clone())
            } else {
                None
            }
        })
        .collect::<Vec<_>>();
    ids.sort();
    ids.dedup();
    if ids.is_empty() {
        return Err("Choose at least one restriction cut.".into());
    }
    let catalog = catalog::builtin_catalog().map_err(|error| error.to_string())?;
    let selection = catalog::select(&catalog, &ids).map_err(|error| error.to_string())?;
    let enzymes = selection
        .assumed_cleavage_enzymes(&catalog)
        .map_err(|error| error.to_string())?;
    let options = inspection::InspectionOptions {
        max_fragments: 128,
        ..Default::default()
    };
    let report = inspection::inspect(&request.component, &request.source, &enzymes, &options)
        .map_err(|_| "These cuts could not be calculated.".to_owned())?;
    let boundary = |choice: &EndChoice, five: bool| -> Result<Boundary, String> {
        match choice {
            EndChoice::SourceStart => Ok(Boundary::SourceStart),
            EndChoice::SourceEnd => Ok(Boundary::SourceEnd),
            EndChoice::Cut {
                enzyme_id,
                recognition_start,
                reverse,
                cut_index,
            } => {
                let enzyme_index = selection
                    .enzymes
                    .iter()
                    .position(|enzyme| &enzyme.id == enzyme_id)
                    .ok_or("Selected enzyme is unavailable.")?;
                let site = report
                    .sites
                    .iter()
                    .find(|site| {
                        site.enzyme_index == enzyme_index
                            && site.recognition_start == *recognition_start
                            && site.reverse == *reverse
                    })
                    .ok_or("Selected site is no longer available.")?;
                let cut = site
                    .cuts
                    .get(*cut_index)
                    .ok_or("Selected cut is unavailable.")?;
                let (_, placed) = cut
                    .require_pair()
                    .map_err(|_| "This site has no determined paired cut.")?;
                let anchor = if request.reverse {
                    placed.bottom
                } else {
                    placed.top
                };
                let position = oriented(
                    i64::from(anchor),
                    request.start,
                    request.end,
                    request.source.sequence.len(),
                    request.source.topology == Topology::Circular,
                    request.reverse,
                );
                let distance = endpoint_distance(
                    position,
                    if five {
                        0
                    } else {
                        (request.end - request.start) as i64
                    },
                    request.source.sequence.len(),
                    request.source.topology == Topology::Circular,
                );
                if distance.unsigned_abs() > 5000 {
                    return Err("Selected cut is more than 5 kb from this end.".into());
                }
                Ok(Boundary::Cut {
                    site_index: site.index,
                    cut_index: *cut_index,
                })
            }
        }
    };
    let choice = Choice {
        first: boundary(&selected.five, true)?,
        second: boundary(&selected.three, false)?,
        complement: request.reverse && request.source.topology == Topology::Circular,
    };
    if request.source.topology == Topology::Linear {
        let anchor = |boundary: &Boundary| -> Result<i64, String> {
            match boundary {
                Boundary::SourceStart => Ok(0),
                Boundary::SourceEnd => Ok(request.source.sequence.len() as i64),
                Boundary::Cut {
                    site_index,
                    cut_index,
                } => {
                    let (_, placed) = report.sites[*site_index].cuts[*cut_index]
                        .require_pair()
                        .map_err(|error| error.to_string())?;
                    Ok(i64::from(if request.reverse {
                        placed.bottom
                    } else {
                        placed.top
                    }))
                }
            }
        };
        let five = anchor(&choice.first)?;
        let three = anchor(&choice.second)?;
        if if request.reverse {
            five <= three
        } else {
            five >= three
        } {
            return Err("The 5′ cut must precede the 3′ cut in this orientation.".into());
        }
    }
    let substrate = crate::chemistry::Duplex::from_molecule(&request.source)
        .map_err(|error| error.to_string())?;
    let summary = substrate.summary().map_err(|error| error.to_string())?;
    let fragment = cut_selection::selected_fragment_raw_with_source(&report, &choice, &summary)
        .map_err(|_| "These cuts do not produce one intact fragment.".to_owned())?;
    let (start, length) = if request.reverse {
        (fragment.bottom_start, fragment.duplex.bottom_length)
    } else {
        (fragment.top_start as i64, fragment.duplex.top_length)
    };
    let n = request.source.sequence.len();
    let start = if request.source.topology == Topology::Circular {
        start.rem_euclid(n as i64) as usize
    } else {
        usize::try_from(start).map_err(|_| "Selected fragment extends outside the source.")?
    };
    Ok(ResolvedFragment {
        enzymes: ids,
        fragment_index: fragment.index,
        start,
        end: start.checked_add(length).ok_or("Fragment is too large.")?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(not(target_arch = "wasm32"))]
    fn captured_source(source: &Molecule, range: (usize, usize)) -> Workflow {
        let history =
            crate::documents::history::DocumentHistory::new("source-document", source.clone())
                .unwrap();
        let binding = history.binding();
        let mut workflow = Workflow::new("Digest".into());
        workflow
            .capture(
                source,
                binding.document_id,
                binding.event_id,
                Some(range),
                false,
            )
            .unwrap();
        workflow
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn eco_site(start: usize) -> EndChoice {
        EndChoice::Cut {
            enzyme_id: "ecori".into(),
            recognition_start: start,
            reverse: false,
            cut_index: 0,
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn selected_pair_resolves_actual_fragment_and_reverse_bottom_span() {
        let source =
            Molecule::dna("Two cuts", "AAAAGAATTCAAAAAGAATTCAAAA", Topology::Linear).unwrap();
        let workflow = captured_source(&source, (3, 22));
        let mut forward =
            Request::from_workflow(&workflow, "component-1", false, Settings::default()).unwrap();
        forward.selected_ends = Some(EndSelection {
            five: eco_site(4),
            three: eco_site(15),
        });
        let report = forward.execute().unwrap();
        report.validate_receipt_for(&forward).unwrap();
        let fragment = report.selected_fragment.unwrap();
        assert_eq!((fragment.start, fragment.end), (5, 16));
        assert_eq!(fragment.enzymes, vec!["ecori"]);
        let mut wrong_order = forward.clone();
        wrong_order.selected_ends = Some(EndSelection {
            five: eco_site(15),
            three: eco_site(4),
        });
        assert!(
            wrong_order
                .execute()
                .unwrap()
                .selection_error
                .unwrap()
                .contains("5′ cut")
        );
        let mut reverse = forward.clone();
        reverse.reverse = true;
        reverse.selected_ends = Some(EndSelection {
            five: eco_site(15),
            three: eco_site(4),
        });
        let reversed = reverse.execute().unwrap().selected_fragment.unwrap();
        assert_eq!((reversed.start, reversed.end), (9, 20));
        assert_eq!(reversed.fragment_index, fragment.fragment_index);
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn internal_selected_enzyme_cut_rejects_pair_instead_of_joining_fragments() {
        let source = Molecule::dna(
            "Three cuts",
            "AAAAGAATTCAAAAAGAATTCAAAAAGAATTCAAAA",
            Topology::Linear,
        )
        .unwrap();
        let workflow = captured_source(&source, (3, 32));
        let mut request =
            Request::from_workflow(&workflow, "component-1", false, Settings::default()).unwrap();
        request.selected_ends = Some(EndSelection {
            five: eco_site(4),
            three: eco_site(26),
        });
        let report = request.execute().unwrap();
        assert!(report.selected_fragment.is_none());
        assert!(
            report
                .selection_error
                .unwrap()
                .contains("one intact fragment")
        );
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn same_cut_pair_opens_circle_and_end_limit_is_enforced() {
        let source = Molecule::dna("One cut", "AAAAGAATTCAAAA", Topology::Circular).unwrap();
        let workflow = captured_source(&source, (0, source.sequence.len()));
        let mut request =
            Request::from_workflow(&workflow, "component-1", false, Settings::default()).unwrap();
        request.selected_ends = Some(EndSelection {
            five: eco_site(4),
            three: eco_site(4),
        });
        let report = request.execute().unwrap();
        let fragment = report.selected_fragment.unwrap();
        assert_eq!(fragment.end - fragment.start, source.sequence.len());
        let source = Molecule::dna(
            "Distant cut",
            &format!("AAAAGAATTC{}", "A".repeat(7000)),
            Topology::Linear,
        )
        .unwrap();
        let workflow = captured_source(&source, (6000, 6010));
        let mut request =
            Request::from_workflow(&workflow, "component-1", false, Settings::default()).unwrap();
        request.selected_ends = Some(EndSelection {
            five: eco_site(4),
            three: EndChoice::SourceEnd,
        });
        let report = request.execute().unwrap();
        assert!(report.selected_fragment.is_none());
        assert!(report.selection_error.unwrap().contains("5 kb"));
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn long_circle_exposes_one_cut_at_both_nearest_end_images() {
        let source = Molecule::dna(
            "Long circle",
            &format!("AAAAGAATTC{}", "A".repeat(14000)),
            Topology::Circular,
        )
        .unwrap();
        let workflow = captured_source(&source, (0, source.sequence.len()));
        let mut request = Request::from_workflow(
            &workflow,
            "component-1",
            false,
            Settings {
                enzyme_ids: vec!["ecori".into()],
                max_distance: 5000,
                ..Default::default()
            },
        )
        .unwrap();
        let sites = request.execute().unwrap();
        assert_eq!(sites.sites.len(), 1);
        assert_eq!(sites.sites[0].distance_5, Some(5));
        assert_eq!(sites.sites[0].distance_3, Some(5));
        request.selected_ends = Some(EndSelection {
            five: eco_site(4),
            three: eco_site(4),
        });
        let report = request.execute().unwrap();
        let fragment = report.selected_fragment.as_ref().unwrap();
        assert_eq!(fragment.end - fragment.start, source.sequence.len());
        let mut invalid = report.clone();
        invalid.selected_fragment = None;
        assert!(invalid.validate_receipt_for(&request).is_err());
        let mut invalid = report.clone();
        invalid.selected_fragment.as_mut().unwrap().enzymes = vec!["bamhi".into()];
        assert!(invalid.validate_receipt_for(&request).is_err());
        request.reverse = true;
        let fragment = request.execute().unwrap().selected_fragment.unwrap();
        assert_eq!(fragment.end - fragment.start, source.sequence.len());
    }
    #[test]
    fn signed_wrapped_boundary_distances_reverse_with_the_component() {
        assert_eq!(coordinate(2, 90, 110, 100, true), 12);
        assert_eq!(oriented(2, 90, 110, 100, true, true), 8);
        assert_eq!(coordinate(88, 90, 110, 100, true), -2);
        assert_eq!(oriented(12, 90, 110, 100, true, true), -2);
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn unique_filter_counts_the_entire_original_source() {
        let source =
            Molecule::dna("Two cuts", "AAAAGAATTCAAAAAGAATTCAAAA", Topology::Linear).unwrap();
        let workflow = captured_source(&source, (3, 12));
        let mut request = Request::from_workflow(
            &workflow,
            "component-1",
            false,
            Settings {
                enzyme_ids: vec!["ecori".into()],
                unique_only: false,
                max_distance: 100,
                max_sites: 128,
            },
        )
        .unwrap();
        let report = request.execute().unwrap();
        assert_eq!(report.sites.len(), 2);
        assert!(
            report
                .sites
                .iter()
                .all(|s| s.paired_breaks == 2 && s.unique_count_complete)
        );
        request.settings.unique_only = true;
        assert!(request.execute().unwrap().sites.is_empty());
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn reverse_uses_original_bottom_cut_and_swaps_boundary_distances() {
        let source = Molecule::dna("Cut", "AAAAGAATTCAAAA", Topology::Linear).unwrap();
        let workflow = captured_source(&source, (3, 12));
        let settings = Settings {
            enzyme_ids: vec!["ecori".into()],
            ..Default::default()
        };
        let forward = Request::from_workflow(&workflow, "component-1", false, settings.clone())
            .unwrap()
            .execute()
            .unwrap();
        let reverse = Request::from_workflow(&workflow, "component-1", true, settings)
            .unwrap()
            .execute()
            .unwrap();
        assert_eq!(forward.sites[0].projected_cuts[0].top, 2);
        assert_eq!(forward.sites[0].projected_cuts[0].bottom, 6);
        assert_eq!(reverse.sites[0].projected_cuts[0].top, 3);
        assert_eq!(reverse.sites[0].projected_cuts[0].bottom, 7);
        let mut changed =
            Request::from_workflow(&workflow, "component-1", false, Settings::default()).unwrap();
        changed.end -= 1;
        assert!(forward.validate_receipt_for(&changed).is_err());
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn circular_recognition_and_both_strands_cross_zero_without_losing_stagger() {
        let mut bases = vec![b'C'; 30];
        for (index, base) in b"GAATTC".iter().enumerate() {
            bases[(27 + index) % 30] = *base;
        }
        let source = Molecule::dna(
            "Wrapped cut",
            std::str::from_utf8(&bases).unwrap(),
            Topology::Circular,
        )
        .unwrap();
        let workflow = captured_source(&source, (25, 34));
        let settings = Settings {
            enzyme_ids: vec!["ecori".into()],
            unique_only: true,
            ..Default::default()
        };
        let forward = Request::from_workflow(&workflow, "component-1", false, settings.clone())
            .unwrap()
            .execute()
            .unwrap();
        let reverse = Request::from_workflow(&workflow, "component-1", true, settings)
            .unwrap()
            .execute()
            .unwrap();
        assert_eq!(forward.sites.len(), 1);
        assert_eq!(
            (
                forward.sites[0].projected_cuts[0].top,
                forward.sites[0].projected_cuts[0].bottom
            ),
            (3, 7)
        );
        assert_eq!(
            (
                reverse.sites[0].projected_cuts[0].top,
                reverse.sites[0].projected_cuts[0].bottom
            ),
            (2, 6)
        );
        assert!(forward.sites[0].unique_count_complete);
        assert_eq!(forward.sites[0].paired_breaks, 1);
    }
}
