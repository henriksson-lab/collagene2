use crate::biology::codon_preferences::Preferences;
use collagene_core::{
    documents::workspace::Workspace,
    material::lineage::EventBinding,
    protein::design as native,
    sequence::codon_design::{self, hosts},
};
use collagene_model::Alphabet;
use std::collections::BTreeSet;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Choice {
    pub id: String,
    pub event: EventBinding,
    pub name: String,
    pub length: usize,
}
pub fn choices(workspace: &Workspace) -> Result<Vec<Choice>, String> {
    workspace.validate_receipt().map_err(|e| e.to_string())?;
    Ok(workspace
        .documents
        .iter()
        .enumerate()
        .filter_map(|(i, doc)| {
            let source = workspace.revisions.get(&doc.head)?;
            if source.sequence.alphabet() != Alphabet::Protein {
                return None;
            }
            Some(Choice {
                id: format!("source-{i}"),
                event: EventBinding {
                    document_id: doc.id.clone(),
                    event_id: doc.head_event.clone()?,
                    revision: doc.head.clone(),
                },
                name: source.name.clone(),
                length: source.sequence.len(),
            })
        })
        .collect())
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Row {
    pub id: usize,
    pub source: String,
    pub start: String,
    pub end: String,
    pub linker: String,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Variant {
    pub id: usize,
    pub name: String,
    pub code: String,
    pub preferences: Preferences,
    pub forbidden: String,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Draft {
    pub name: String,
    pub rows: Vec<Row>,
    pub variants: Vec<Variant>,
    pub terminal_stop: bool,
}
impl Row {
    pub fn new(id: usize, choice: &Choice) -> Self {
        Self {
            id,
            source: choice.id.clone(),
            start: "1".into(),
            end: choice.length.to_string(),
            linker: String::new(),
        }
    }
}
impl Variant {
    pub fn new(id: usize) -> Self {
        Self {
            id,
            name: format!("Coding variant {id}"),
            code: "1".into(),
            preferences: Preferences::default(),
            forbidden: String::new(),
        }
    }
}
impl Draft {
    pub fn new(
        choices: &[Choice],
        active: &EventBinding,
        selection: Option<(usize, usize)>,
    ) -> Result<Self, String> {
        let choice = choices
            .iter()
            .find(|c| &c.event == active)
            .or(choices.first())
            .ok_or("Open a protein source first.")?;
        let mut row = Row::new(1, choice);
        if &choice.event == active {
            if let Some((start, end)) = selection.filter(|(a, b)| a < b && *b <= choice.length) {
                row.start = (start + 1).to_string();
                row.end = end.to_string();
            }
        }
        Ok(Self {
            name: "Declared protein design".into(),
            rows: vec![row],
            variants: vec![Variant::new(1)],
            terminal_stop: false,
        })
    }
    pub fn request(
        &self,
        choices: &[Choice],
        catalogue: &[hosts::Summary],
    ) -> Result<native::Request, String> {
        if self.rows.is_empty() || self.rows.len() > 64 || self.variants.len() > 4 {
            return Err("Use1..64 source occurrences and at most4 coding variants.".into());
        }
        let mut sources = Vec::new();
        let mut seen = BTreeSet::new();
        let mut segments = Vec::new();
        for row in &self.rows {
            let choice = choices
                .iter()
                .find(|c| c.id == row.source)
                .ok_or("Source selection unavailable.")?;
            if seen.insert(&choice.id) {
                sources.push(native::Source {
                    id: choice.id.clone(),
                    event: choice.event.clone(),
                });
            }
            let start = row
                .start
                .trim()
                .parse::<usize>()
                .ok()
                .and_then(|n| n.checked_sub(1))
                .ok_or("Start must be a1-based amino-acid number.")?;
            let end = row
                .end
                .trim()
                .parse::<usize>()
                .map_err(|_| "End must be a1-based inclusive amino-acid number.")?;
            segments.push(native::Segment {
                id: format!("occurrence-{}", row.id),
                kind: native::SegmentKind::Source {
                    source_id: choice.id.clone(),
                    start,
                    end,
                },
            });
            if !row.linker.trim().is_empty() {
                segments.push(native::Segment {
                    id: format!("linker-{}", row.id),
                    kind: native::SegmentKind::Linker {
                        sequence: row.linker.trim().to_ascii_uppercase(),
                    },
                });
            }
        }
        let variants = self
            .variants
            .iter()
            .map(|variant| {
                let code = variant
                    .code
                    .parse::<u8>()
                    .map_err(|_| "Choose a supported ordinary genetic code.")?;
                let preferences = variant.preferences.build(code, catalogue)?;
                let forbidden_motifs = variant
                    .forbidden
                    .split_whitespace()
                    .map(str::to_ascii_uppercase)
                    .collect();
                Ok(native::Variant {
                    id: variant.name.clone(),
                    options: codon_design::DesignOptions {
                        genetic_code: code,
                        preferences,
                        forbidden_motifs,
                        beam_width: 128,
                        max_work: 20_000_000,
                        ..Default::default()
                    },
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let request = native::Request {
            name: self.name.clone(),
            sources,
            segments,
            terminal_stop: self.terminal_stop,
            variants,
            limits: Default::default(),
        };
        request.validate().map_err(|e| e.to_string())?;
        Ok(request)
    }
}

/// Reactive invalidation over canonical content-addressed owners. Scientific
/// actions still validate and compare the complete native workspace fingerprint.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WorkspaceIdentity {
    name: String,
    active_document: Option<String>,
    documents: Vec<DocumentIdentity>,
    candidates: Vec<String>,
    active_candidate: Option<String>,
    attachments: Vec<(String, String, String, String)>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
struct DocumentIdentity {
    head: EventBinding,
    undo: Vec<String>,
    redo: Vec<String>,
    retained_events: Vec<(String, String)>,
}
impl WorkspaceIdentity {
    pub fn capture(
        documents: &[collagene_core::documents::history::DocumentHistory],
        active: usize,
        current: Option<&collagene_core::documents::transfer::Candidate>,
        candidates: &[collagene_core::documents::transfer::Candidate],
        attachments: &std::collections::BTreeMap<
            String,
            collagene_core::documents::workspace::WorkspaceAttachment,
        >,
        name: &str,
    ) -> Self {
        let mut candidate_revisions = Vec::new();
        for candidate in candidates.iter().chain(current) {
            if !candidate_revisions.contains(&candidate.plan_revision) {
                candidate_revisions.push(candidate.plan_revision.clone());
            }
        }
        Self {
            name: name.into(),
            active_document: documents.get(active).map(|document| document.id.clone()),
            documents: documents
                .iter()
                .map(|document| {
                    let (undo, redo) = document.navigation_event_ids();
                    DocumentIdentity {
                        head: document.binding(),
                        undo,
                        redo,
                        retained_events: document
                            .retained_events()
                            .map(|event| (event.id.clone(), event.revision.clone()))
                            .collect(),
                    }
                })
                .collect(),
            candidates: candidate_revisions,
            active_candidate: current.map(|candidate| candidate.plan_revision.clone()),
            attachments: attachments
                .iter()
                .map(|(hash, attachment)| {
                    (
                        hash.clone(),
                        attachment.kind.clone(),
                        attachment.name.clone(),
                        attachment.media_type.clone(),
                    )
                })
                .collect(),
        }
    }
}
