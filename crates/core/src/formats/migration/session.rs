use super::*;
use crate::{
    documents::workspace::Workspace,
    formats::{
        original,
        sequence::{self, ImportReport},
    },
    material::lineage,
};
use std::collections::BTreeSet;

#[cfg(not(target_arch = "wasm32"))]
pub struct Session {
    pub(crate) context: String,
    pub(crate) workspace_pin: String,
    pub(crate) entries: Vec<Entry>,
    pub(crate) rows: Vec<Row>,
    pub(crate) reports: Vec<Option<ImportReport>>,
    pub(crate) limits: Limits,
    source_bytes: usize,
    retained_bytes: usize,
    parse_bytes: usize,
}
/// Borrowed admission before retaining source copies. Relative names are display
/// metadata only. One job shares its source, retained-result and parser ledger.
pub fn preflight(
    workspace: &Workspace,
    entries: &[Entry],
    limits: &Limits,
) -> Result<String, Error> {
    limits.validate()?;
    if entries.is_empty() || entries.len() > limits.max_entries {
        return Err(Error::TooLarge);
    }
    let pin = lineage::workspace_receipt_fingerprint(workspace)?;
    let mut ids = BTreeSet::new();
    let mut names = BTreeSet::new();
    let mut bytes = 0usize;
    let mut roster = Vec::new();
    for entry in entries {
        if !token(&entry.id, 128)
            || !model::valid_name(&entry.relative_name)
            || !ids.insert(&entry.id)
            || !names.insert(&entry.relative_name)
        {
            return Err(bad("entry IDs and relative names must be unique"));
        }
        if entry.bytes.is_empty() || entry.bytes.len() > sequence::MAX_IMPORT_BYTES {
            return Err(Error::TooLarge);
        }
        bytes = bytes
            .checked_add(entry.bytes.len())
            .filter(|n| *n <= limits.max_source_bytes)
            .ok_or(Error::TooLarge)?;
        roster.push((
            &entry.id,
            &entry.relative_name,
            entry.bytes.len(),
            blake3::hash(&entry.bytes).to_hex().to_string(),
        ));
    }
    bounded_json::preflight(&roster, limits.max_report_bytes)?;
    hash(&(&pin, limits, roster))
}
#[cfg(not(target_arch = "wasm32"))]
impl Session {
    pub fn begin(
        workspace: &Workspace,
        entries: Vec<Entry>,
        limits: Limits,
    ) -> Result<Self, Error> {
        workspace.validate()?;
        let context = preflight(workspace, &entries, &limits)?;
        let workspace_pin = lineage::workspace_fingerprint(workspace)?;
        let source_bytes = entries.iter().map(|e| e.bytes.len()).sum();
        let rows = entries
            .iter()
            .enumerate()
            .map(|(index, e)| {
                let source_hash = blake3::hash(&e.bytes).to_hex().to_string();
                let entry_revision = hash(&(
                    &context,
                    index,
                    &source_hash,
                    Option::<Profile>::None,
                    State::Pending,
                ))?;
                Ok(Row {
                    index,
                    id: e.id.clone(),
                    relative_name: e.relative_name.clone(),
                    source_hash,
                    source_bytes: e.bytes.len(),
                    entry_revision,
                    profile: None,
                    state: State::Pending,
                    record_count: 0,
                    warnings: vec![],
                })
            })
            .collect::<Result<Vec<_>, Error>>()?;
        bounded_json::preflight(&rows, limits.max_report_bytes)?;
        let reports = (0..entries.len()).map(|_| None).collect();
        Ok(Self {
            context,
            workspace_pin,
            entries,
            rows,
            reports,
            limits,
            source_bytes,
            retained_bytes: 0,
            parse_bytes: 0,
        })
    }
    pub fn context_revision(&self) -> &str {
        &self.context
    }
    pub fn reservation_bytes(&self) -> Result<usize, Error> {
        self.source_bytes
            .checked_add(self.limits.max_retained_bytes)
            .and_then(|n| n.checked_add(self.limits.max_report_bytes))
            .ok_or(Error::TooLarge)
    }
    pub fn progress(&self) -> Progress {
        let next_index = self
            .rows
            .iter()
            .position(|r| r.state == State::Pending)
            .unwrap_or(self.rows.len());
        Progress {
            context_revision: self.context.clone(),
            total_entries: self.rows.len(),
            next_index,
            finished: next_index == self.rows.len(),
            source_bytes: self.source_bytes,
            retained_bytes: self.retained_bytes,
            parse_bytes: self.parse_bytes,
        }
    }
    fn check(&self, context: &str, index: usize) -> Result<(), Error> {
        if context != self.context || index >= self.rows.len() {
            return Err(bad("entry belongs to another import job"));
        }
        Ok(())
    }
    pub fn inspect(&self, context: &str, index: usize) -> Result<Inspection, Error> {
        self.check(context, index)?;
        let value = Inspection {
            context_revision: self.context.clone(),
            row: self.rows[index].clone(),
            records: self.reports[index]
                .as_ref()
                .map(|r| {
                    r.molecules
                        .iter()
                        .enumerate()
                        .map(|(i, m)| model::record(i, m, &self.rows[index].relative_name))
                        .collect::<Result<Vec<_>, Error>>()
                })
                .transpose()?
                .unwrap_or_default(),
        };
        bounded_json::preflight(&value, self.limits.max_report_bytes)?;
        Ok(value)
    }
    pub fn advance(
        &mut self,
        context: &str,
        index: usize,
        profile: Profile,
    ) -> Result<Progress, Error> {
        self.check(context, index)?;
        let entry = &self.entries[index];
        self.parse_bytes = self
            .parse_bytes
            .checked_add(entry.bytes.len())
            .filter(|n| *n <= self.limits.max_parse_bytes)
            .ok_or(Error::TooLarge)?;
        let old_bytes = self.reports[index]
            .as_ref()
            .map(|r| bounded_json::size(r, self.limits.max_retained_bytes))
            .transpose()?
            .unwrap_or(0);
        let mut row = self.rows[index].clone();
        row.profile = Some(profile.clone());
        row.record_count = 0;
        row.warnings.clear();
        let parsed = parse(entry, &profile).and_then(|report| {
            if let Some(report) = &report {
                report.validate_bounds()?;
            }
            Ok(report)
        });
        let mut retained = None;
        match parsed {
            Ok(Some(report)) => {
                let bytes = bounded_json::size(&report, self.limits.max_retained_bytes);
                match bytes.and_then(|n| {
                    self.retained_bytes
                        .checked_sub(old_bytes)
                        .and_then(|v| v.checked_add(n))
                        .filter(|v| *v <= self.limits.max_retained_bytes)
                        .ok_or(Error::TooLarge)
                        .map(|total| (n, total))
                }) {
                    Ok((_, _)) => {
                        row.state = State::Ready;
                        row.record_count = report.molecules.len();
                        row.warnings = report
                            .warnings
                            .iter()
                            .take(127)
                            .map(|w| clip(w, 8192))
                            .collect();
                        if report.warnings.len() > 127 {
                            row.warnings.push(
                                "More source warnings are retained in the reviewed parser report."
                                    .into(),
                            );
                        }
                        retained = Some(report);
                    }
                    Err(_) => {
                        row.state = State::NotEvaluatedLimit;
                        row.warnings
                            .push("Parsed records exceed the remaining batch memory limit.".into());
                    }
                }
            }
            Ok(None) => {
                row.state = State::NeedsOptions;
                row.warnings.push(
                    "Choose the sequence alphabet or import profile before reviewing this file."
                        .into(),
                );
            }
            Err(error) => {
                row.state = match error {
                    Error::TooLarge => State::NotEvaluatedLimit,
                    Error::Unsupported(_) => State::Unsupported,
                    _ => State::Invalid,
                };
                row.warnings.push(clip(&error.to_string(), 8192));
            }
        }
        row.entry_revision = hash(&(
            &self.context,
            index,
            &row.source_hash,
            &profile,
            &row.state,
            row.record_count,
            &row.warnings,
        ))?;
        row.validate()?;
        let new_size = retained
            .as_ref()
            .map(|r| bounded_json::size(r, self.limits.max_retained_bytes))
            .transpose()?
            .unwrap_or(0);
        // Admission of the complete summary roster before committing the changed row.
        let rows = self
            .rows
            .iter()
            .enumerate()
            .map(|(i, r)| if i == index { &row } else { r })
            .collect::<Vec<_>>();
        bounded_json::preflight(&rows, self.limits.max_report_bytes)?;
        self.retained_bytes = self.retained_bytes - old_bytes + new_size;
        self.rows[index] = row;
        self.reports[index] = retained;
        Ok(self.progress())
    }
}
#[cfg(not(target_arch = "wasm32"))]
fn clip(value: &str, max: usize) -> String {
    let mut end = value.len().min(max);
    while !value.is_char_boundary(end) {
        end -= 1;
    }
    value[..end].to_owned()
}
#[cfg(not(target_arch = "wasm32"))]
fn parse(entry: &Entry, profile: &Profile) -> Result<Option<ImportReport>, Error> {
    let bytes = &entry.bytes;
    if bytes.starts_with(b"\x1aSES") {
        return Err(Error::Unsupported(
            "Clone Manager native records are not supported. Import an annotated exchange file."
                .into(),
        ));
    }
    let report = match profile {
        Profile::Detect => {
            let text = std::str::from_utf8(bytes).ok();
            if crate::formats::snapgene::needs_topology_declaration(bytes)?
                || sequence::gcg::is_gcg(bytes)
                || text.is_some_and(|s| {
                    s.trim_start_matches('\u{feff}')
                        .trim_start()
                        .starts_with('>')
                })
                || (original::is_collagene_xml(bytes)
                    && original::collagene_lower_strand::needs_lower_only_review(bytes)?)
            {
                return Ok(None);
            }
            if original::is_xdna(bytes) {
                original::import_xdna(bytes, &entry.relative_name)?
            } else {
                sequence::import_bytes(bytes)?
            }
        }
        Profile::SnapGene { topology } => {
            crate::formats::snapgene::import_with_topology(bytes, Some(*topology))?
        }
        Profile::BenchlingApiV2 => crate::formats::benchling::import_api_v2(bytes)?,
        Profile::Fasta { alphabet } => {
            let text = std::str::from_utf8(bytes).map_err(|_| bad("FASTA must be UTF-8"))?;
            sequence::import_fasta_with_alphabet(text, *alphabet)?
        }
        Profile::Gcg { alphabet } => sequence::gcg::import_gcg(
            bytes,
            &sequence::gcg::ImportOptions {
                alphabet: *alphabet,
                fallback_name: entry.relative_name.clone(),
            },
        )?,
        Profile::CollageneXml { allow_lower_only } => {
            original::collagene_lower_strand::import_with_policy(
                bytes,
                if *allow_lower_only {
                    original::collagene_lower_strand::ReferencePolicy::AllowLowerOnly
                } else {
                    original::collagene_lower_strand::ReferencePolicy::UpperOnly
                },
            )?
        }
    };
    if report.molecules.is_empty() {
        return Err(bad("file returned no sequence records"));
    }
    Ok(Some(report))
}
