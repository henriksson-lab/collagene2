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
    pub fn validate_native(&self, source: &Molecule) -> Result<(), String> {
        self.validate_source(source)?;
        let preview = self.recipe.inspect(source).map_err(|e| e.to_string())?;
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
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub request_fingerprint: String,
    pub component: String,
    pub source_revision: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Site, 512>")]
    pub sites: Vec<Site>,
    pub truncated: bool,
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
        crate::cloning::restriction::history::source_role(&self.binding)
            .map_err(|e| e.to_string())?;
        Ok(())
    }
    pub fn fingerprint(&self) -> Result<String, String> {
        self.validate()?;
        crate::encoding::bounded_json::hash(&(
            "workflow-enzyme-selection-1",
            &self.component,
            &self.binding,
            self.start,
            self.end,
            self.reverse,
            &self.settings,
        ))
        .map_err(|e| e.to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Report, String> {
        scan(self)
    }
}
impl Report {
    /// Cheap response binding; authoritative scanning occurs only in the native owner.
    pub fn validate_receipt_for(&self, request: &Request) -> Result<(), String> {
        if self.request_fingerprint != request.fingerprint()?
            || self.component != request.component
            || self.source_revision != request.binding.revision
            || self.start != request.start
            || self.end != request.end
            || self.reverse != request.reverse
            || self.sites.len() > request.settings.max_sites
        {
            return Err("Enzyme shortlist no longer matches this component.".into());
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
    let mut result = Report {
        request_fingerprint: request.fingerprint()?,
        component: request.component.clone(),
        source_revision: source.revision(),
        start: request.start,
        end: request.end,
        reverse: request.reverse,
        sites: vec![],
        truncated: false,
    };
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
            let distance_5 = projected_cuts.iter().map(|p| p.top).min_by_key(|p| p.abs());
            let distance_3 = projected_cuts
                .iter()
                .map(|p| p.top - length)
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
