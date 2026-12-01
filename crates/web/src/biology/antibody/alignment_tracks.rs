//! Bounded, independently configured tracks for exact retained alignment rows.
use collagene_core::{formats::alignment::AlignmentDocument, protein::antibody_alignment as a};
use std::{collections::BTreeMap, sync::Arc};

pub const MAX_ROWS: usize = 32;
pub const MAX_TRACK_RESIDUES: usize = 128_000;

#[derive(Clone)]
pub struct RowTrack {
    pub report: Arc<a::Report>,
    pub candidate: usize,
    pub visible: bool,
}

/// Only locally checked reports enter this transient display collection. Each
/// report retains its own reference/options/region choice; focus is not identity.
#[derive(Clone, Default)]
pub struct AlignmentTracks {
    epoch: u64,
    revision: String,
    rows: BTreeMap<String, RowTrack>,
    pub visible: bool,
}

impl AlignmentTracks {
    pub fn reset(&mut self, epoch: u64, revision: &str) {
        self.epoch = epoch;
        self.revision = revision.into();
        self.rows.clear();
        self.visible = true;
    }

    pub fn retain(
        &mut self,
        epoch: u64,
        doc: &AlignmentDocument,
        report: Arc<a::Report>,
        candidate: usize,
    ) -> Result<(), String> {
        if epoch != self.epoch || report.source.alignment_revision != self.revision {
            return Err("Alignment or workspace changed; analyze this row again.".into());
        }
        if !report.analysis.tracks.is_empty() && candidate >= report.analysis.tracks.len() {
            return Err("Choose an existing conditional candidate.".into());
        }
        let replacing = self.rows.get(&report.source.row_id);
        if replacing.is_none() && self.rows.len() >= MAX_ROWS {
            return Err(format!(
                "At most {MAX_ROWS} row analyses can be retained; remove one first."
            ));
        }
        let mut residues = 0usize;
        for r in self
            .rows
            .values()
            .map(|row| row.report.as_ref())
            .filter(|r| r.source.row_id != report.source.row_id)
            .chain(std::iter::once(report.as_ref()))
        {
            for track in &r.analysis.tracks {
                residues = residues
                    .checked_add(track.residues.len())
                    .ok_or("Retained row tracks exceed the display limit.")?;
                if residues > MAX_TRACK_RESIDUES {
                    return Err(
                        "Retained row tracks exceed 128,000 residues; remove an analysis first."
                            .into(),
                    );
                }
            }
        }
        let evidence = &report.analysis.evidence;
        report
            .validate_receipt_source(
                doc,
                &report.source,
                &evidence.options,
                &evidence.limits,
                &report.analysis.selection,
            )
            .map_err(|e| e.to_string())?;
        let visible = replacing.is_none_or(|row| row.visible);
        self.rows.insert(
            report.source.row_id.clone(),
            RowTrack {
                report,
                candidate,
                visible,
            },
        );
        Ok(())
    }

    pub fn rows(&self) -> impl Iterator<Item = (&String, &RowTrack)> {
        self.rows.iter()
    }
    pub fn row(&self, id: &str) -> Option<&RowTrack> {
        self.rows.get(id)
    }
    pub fn remove(&mut self, id: &str) {
        self.rows.remove(id);
    }
    pub fn set_visible(&mut self, id: &str, visible: bool) {
        if let Some(row) = self.rows.get_mut(id) {
            row.visible = visible;
        }
    }
    pub fn select(&mut self, id: &str, candidate: usize) -> Result<(), String> {
        let row = self
            .rows
            .get_mut(id)
            .ok_or("The retained row was removed.")?;
        if candidate >= row.report.analysis.tracks.len() {
            return Err("Choose an existing conditional candidate.".into());
        }
        row.candidate = candidate;
        Ok(())
    }
    pub fn displayed(&self, epoch: u64, revision: &str, id: &str) -> Option<&RowTrack> {
        if !self.visible || self.epoch != epoch || self.revision != revision {
            return None;
        }
        self.rows.get(id).filter(|row| row.visible)
    }
    pub fn has_visible(&self) -> bool {
        self.visible
            && self
                .rows
                .values()
                .any(|row| row.visible && !row.report.analysis.tracks.is_empty())
    }
    pub fn export_visible(
        &self,
        epoch: u64,
        revision: &str,
        doc: &AlignmentDocument,
        request: collagene_core::protein::antibody_export::Request,
    ) -> Result<collagene_core::protein::antibody_export::Exported, String> {
        let rows = doc
            .rows
            .iter()
            .filter_map(|row| self.displayed(epoch, revision, &row.id))
            .map(|row| (row.report.as_ref(), row.candidate))
            .collect::<Vec<_>>();
        collagene_core::protein::antibody_export::alignment_rows_receipt(
            doc,
            &rows,
            request.scope,
            request.format,
        )
        .map_err(|e| e.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::{
        antibody_numbering::{domain_tracks as t, v_mapping::ReferenceSelection},
        formats::alignment::{AlignmentFormat, import_alignment},
    };
    use collagene_model::Alphabet;

    #[test]
    fn simultaneous_rows_keep_exact_gap_maps_visibility_and_workspace_identity() {
        let sequence = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVWGQGTLVTVSS";
        let doc = import_alignment(
            format!(">left\n--{sequence}--\n>right\n{sequence}----\n").as_bytes(),
            AlignmentFormat::AlignedFasta,
            Alphabet::Protein,
            "Independent aligned rows",
        )
        .unwrap();
        let (options, limits) =
            super::super::antibody_model::preset(ReferenceSelection::human_all(), 300, 1, 60, 4);
        let selection = t::Selection {
            numbering_scheme: t::NumberingScheme::Imgt,
            region_definition: t::RegionDefinition::Imgt,
        };
        let analyze = |index: usize| {
            let source = a::source(&doc, &doc.rows[index].id).unwrap();
            Arc::new(
                a::analyze(&doc, &source, &options, &limits, &selection, &mut || false).unwrap(),
            )
        };
        let left = analyze(0);
        let right = analyze(1);
        assert!(!left.analysis.tracks.is_empty());
        let revision = left.source.alignment_revision.clone();
        let mut tracks = AlignmentTracks::default();
        tracks.reset(11, &revision);
        tracks.retain(11, &doc, left.clone(), 0).unwrap();
        tracks.retain(11, &doc, right.clone(), 0).unwrap();
        assert_eq!(tracks.rows().count(), 2);
        let at = |tracks: &AlignmentTracks, id: &str, column| {
            tracks
                .displayed(11, &revision, id)
                .unwrap()
                .report
                .at_column(0, column)
                .map(|r| r.source_index)
        };
        assert_eq!(at(&tracks, &doc.rows[0].id, 0), None);
        assert_eq!(at(&tracks, &doc.rows[1].id, 0), Some(0));
        assert_eq!(at(&tracks, &doc.rows[0].id, 2), Some(0));
        assert_eq!(at(&tracks, &doc.rows[1].id, 2), Some(2));
        tracks.set_visible(&doc.rows[0].id, false);
        assert!(tracks.displayed(11, &revision, &doc.rows[0].id).is_none());
        assert!(tracks.displayed(11, &revision, &doc.rows[1].id).is_some());
        assert!(tracks.displayed(12, &revision, &doc.rows[1].id).is_none());
        assert!(
            tracks
                .displayed(11, &"f".repeat(64), &doc.rows[1].id)
                .is_none()
        );
        tracks.visible = false;
        assert!(!tracks.has_visible());
        assert!(tracks.displayed(11, &revision, &doc.rows[1].id).is_none());
        tracks.visible = true;
        assert!(tracks.has_visible());
        assert!(tracks.retain(12, &doc, right.clone(), 0).is_err());
        assert!(tracks.select(&doc.rows[1].id, usize::MAX).is_err());
        let mut forged = (*right).clone();
        forged.residue_columns[0] = 1;
        assert!(tracks.retain(11, &doc, Arc::new(forged), 0).is_err());
        assert!(Arc::ptr_eq(
            &tracks.row(&doc.rows[1].id).unwrap().report,
            &right
        ));
        let mut oversized = (*right).clone();
        let residue = oversized.analysis.tracks[0].residues[0].clone();
        oversized.analysis.tracks[0].residues = vec![residue; MAX_TRACK_RESIDUES + 1];
        assert!(
            tracks
                .retain(11, &doc, Arc::new(oversized), 0)
                .unwrap_err()
                .contains("128,000")
        );
        assert_eq!(tracks.rows().count(), 2);
        tracks.remove(&doc.rows[0].id);
        assert_eq!(tracks.rows().count(), 1);
        tracks.reset(12, &revision);
        assert_eq!(tracks.rows().count(), 0);
    }
}
