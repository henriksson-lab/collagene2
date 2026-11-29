use crate::sources::array_references::{ReferenceCapture, SourceBinding, source_id};
use collagene_core::material::lineage::EventBinding;
use collagene_core::{
    encoding::bounded_json,
    sequence::{
        crispr::{ReferenceBorrow, ReferenceInput, arrays as native},
        template::GuideBinding,
    },
};
use serde::Serialize;
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Occurrence {
    pub id: String,
    pub source: EventBinding,
    pub source_label: String,
    pub guide: GuideBinding,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Draft {
    pub occurrences: Vec<Occurrence>,
    pub next_id: usize,
    pub profile_id: String,
    pub max_work: String,
}
impl Default for Draft {
    fn default() -> Self {
        Self {
            occurrences: vec![],
            next_id: 1,
            profile_id: String::new(),
            max_work: "20000000".into(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stamp {
    pub epoch: u64,
    pub draft: Draft,
}
impl Stamp {
    pub fn validate(&self, current: &Self) -> Result<(), String> {
        if self != current {
            Err("Ordered guides, settings or workspace changed. Assess again.".into())
        } else {
            Ok(())
        }
    }
}
#[derive(Serialize)]
struct BorrowedOccurrence<'a> {
    id: &'a str,
    document_id: &'a str,
    event_id: &'a str,
    revision: &'a str,
    label: &'a str,
    guide: &'a GuideBinding,
}
impl Draft {
    fn preflight(&self) -> Result<(), String> {
        if self.occurrences.len() > native::MAX_GUIDES
            || self.profile_id.len() > 128
            || self.max_work.len() > 20
        {
            return Err("Array draft exceeds its bound.".into());
        }
        let borrowed = self
            .occurrences
            .iter()
            .map(|row| BorrowedOccurrence {
                id: &row.id,
                document_id: &row.source.document_id,
                event_id: &row.source.event_id,
                revision: &row.source.revision,
                label: &row.source_label,
                guide: &row.guide,
            })
            .collect::<Vec<_>>();
        bounded_json::preflight(
            &(&borrowed, &self.profile_id, &self.max_work),
            native::MAX_REQUEST_BYTES,
        )
        .map_err(|error| error.to_string())?;
        Ok(())
    }
    pub fn push(
        &mut self,
        source: EventBinding,
        label: String,
        guide: GuideBinding,
    ) -> Result<(), String> {
        self.preflight()?;
        if self.occurrences.len() >= native::MAX_GUIDES || label.len() > 1024 {
            return Err("At most 64 bounded guide occurrences are supported.".into());
        }
        source_id(&source)?;
        let next = self
            .next_id
            .checked_add(1)
            .ok_or("Occurrence counter overflow.")?;
        let id = format!("guide-occurrence-{}", self.next_id);
        // Admit the proposed aggregate before storing the candidate copy.
        let existing = self
            .occurrences
            .iter()
            .map(|row| BorrowedOccurrence {
                id: &row.id,
                document_id: &row.source.document_id,
                event_id: &row.source.event_id,
                revision: &row.source.revision,
                label: &row.source_label,
                guide: &row.guide,
            })
            .collect::<Vec<_>>();
        let proposed = BorrowedOccurrence {
            id: &id,
            document_id: &source.document_id,
            event_id: &source.event_id,
            revision: &source.revision,
            label: &label,
            guide: &guide,
        };
        bounded_json::preflight(
            &(&existing, &proposed, &self.profile_id, &self.max_work),
            native::MAX_REQUEST_BYTES,
        )
        .map_err(|error| error.to_string())?;
        self.occurrences.push(Occurrence {
            id,
            source,
            source_label: label,
            guide,
        });
        self.next_id = next;
        Ok(())
    }
    pub fn move_to(&mut self, from: usize, to: usize) -> Result<(), String> {
        if from >= self.occurrences.len() || to >= self.occurrences.len() {
            return Err("Choose an existing occurrence.".into());
        }
        let row = self.occurrences.remove(from);
        self.occurrences.insert(to, row);
        Ok(())
    }
    pub fn bindings(&self) -> Result<Vec<SourceBinding>, String> {
        self.preflight()?;
        let mut sources: Vec<SourceBinding> = vec![];
        for row in &self.occurrences {
            let id = source_id(&row.source)?;
            if let Some(existing) = sources.iter().find(|source| source.id == id) {
                if existing.event != row.source {
                    return Err("Source identity collision.".into());
                }
            } else {
                sources.push(SourceBinding {
                    id,
                    event: row.source.clone(),
                });
            }
        }
        Ok(sources)
    }
    pub fn capture(&self, profiles: &[native::Profile]) -> Result<ReferenceCapture, String> {
        self.preflight()?;
        let profile = profiles
            .iter()
            .find(|profile| profile.pin.id == self.profile_id)
            .ok_or("Choose the exact array profile.")?;
        if self.max_work.is_empty() || !self.max_work.bytes().all(|byte| byte.is_ascii_digit()) {
            return Err("Enter a bounded work limit.".into());
        }
        let request = native::Request {
            profile: profile.pin.clone(),
            guides: self
                .occurrences
                .iter()
                .map(|row| {
                    Ok(native::BoundGuide {
                        occurrence_id: row.id.clone(),
                        source_id: source_id(&row.source)?,
                        source_revision: row.source.revision.clone(),
                        guide: row.guide.clone(),
                    })
                })
                .collect::<Result<_, String>>()?,
            limits: native::Limits {
                max_work: self.max_work.parse().map_err(|_| "Work limit overflow.")?,
                max_report_bytes: native::MAX_REPORT_BYTES,
            },
        };
        request
            .validate_shape()
            .map_err(|error| error.to_string())?;
        Ok(ReferenceCapture {
            sources: self.bindings()?,
            request,
        })
    }
}
pub fn borrowed(sources: &[ReferenceInput]) -> Vec<ReferenceBorrow<'_>> {
    sources
        .iter()
        .map(|source| ReferenceBorrow {
            id: &source.id,
            molecule: &source.molecule,
            build: source.build.as_deref(),
            accession: source.accession.as_deref(),
        })
        .collect()
}
