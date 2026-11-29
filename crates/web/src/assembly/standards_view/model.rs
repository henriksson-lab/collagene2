//! Editable documentary descriptors; source DNA is captured only on assessment.
use collagene_assembly_standards::{assessment::Limits, input};
use collagene_core::cloning::assembly::standards as native;
use collagene_model::Molecule;

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct ItemDraft {
    pub id: String,
    pub slot: String,
    pub start: String,
    pub length: String,
    pub reverse: bool,
    pub body_start: String,
    pub body_end: String,
}
impl ItemDraft {
    pub fn new(id: String, length: usize) -> Self {
        Self {
            id,
            slot: String::new(),
            start: "0".into(),
            length: length.to_string(),
            reverse: false,
            body_start: String::new(),
            body_end: String::new(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct ContextDraft {
    pub class_id: String,
    pub whole_axis: bool,
    pub start: String,
    pub length: String,
    pub reverse: bool,
    pub members: String,
}
impl Default for ContextDraft {
    fn default() -> Self {
        Self {
            class_id: String::new(),
            whole_axis: false,
            start: "0".into(),
            length: String::new(),
            reverse: false,
            members: String::new(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Draft {
    pub profile: String,
    pub phase: String,
    pub items: Vec<ItemDraft>,
    pub contexts: Vec<ContextDraft>,
    pub comparisons: String,
    pub next_id: usize,
}
impl Draft {
    pub fn new(length: usize) -> Self {
        Self {
            profile: String::new(),
            phase: String::new(),
            items: vec![ItemDraft::new("part-1".into(), length)],
            contexts: Vec::new(),
            comparisons: "8000000".into(),
            next_id: 2,
        }
    }
    pub fn request(
        &self,
        molecule: Molecule,
        profiles: &[native::ProfileSummary],
    ) -> Result<native::Request, String> {
        if self.items.len() > 128
            || self.contexts.len() > 16
            || self.profile.len() > 128
            || self.phase.len() > 128
            || self.comparisons.len() > 20
        {
            return Err("Format declaration exceeds its bounds.".into());
        }
        let profile = profiles
            .iter()
            .find(|p| p.profile_id == self.profile)
            .ok_or("Choose an installed profile.")?;
        if !profile.definition.phases.iter().any(|p| p.id == self.phase) {
            return Err("Choose an explicit profile phase.".into());
        }
        let items = self
            .items
            .iter()
            .map(|row| {
                if row.id.len() > 128 || row.slot.len() > 96 {
                    return Err("Part text exceeds its bound.".into());
                }
                Ok(input::Item {
                    id: row.id.clone(),
                    slot: row.slot.clone(),
                    axis_id: "active-source".into(),
                    interval: input::Span {
                        start: number(&row.start)?,
                        length: number(&row.length)?,
                    },
                    reverse: row.reverse,
                    body_start: number(&row.body_start)?,
                    body_end: number(&row.body_end)?,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let contexts = self
            .contexts
            .iter()
            .map(|context| {
                if context.class_id.len() > 128 || context.members.len() > 16_512 {
                    return Err("Context text exceeds its bound.".into());
                }
                // Bound even inactive numeric strings, including whole-axis contexts.
                if context.start.len() > 20 || context.length.len() > 20 {
                    return Err("Context interval exceeds its bound.".into());
                }
                let interval = if context.whole_axis {
                    input::Span {
                        start: 0,
                        length: molecule.sequence.len(),
                    }
                } else {
                    input::Span {
                        start: number(&context.start)?,
                        length: number(&context.length)?,
                    }
                };
                let members = context
                    .members
                    .split(',')
                    .map(str::trim)
                    .filter(|id| !id.is_empty())
                    .map(str::to_owned)
                    .collect::<Vec<_>>();
                if members.len() > 128 || members.iter().any(|id| id.len() > 128) {
                    return Err("Context membership exceeds its bound.".into());
                }
                Ok(input::Context {
                    class_id: context.class_id.clone(),
                    axis_id: "active-source".into(),
                    interval,
                    reverse: context.reverse,
                    members,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let request = native::Request {
            profile_id: profile.profile_id.clone(),
            profile_identity: profile.profile_identity.clone(),
            phase_id: self.phase.clone(),
            axes: vec![native::SourceAxis {
                id: "active-source".into(),
                molecule,
            }],
            items,
            contexts,
            limits: Limits {
                max_comparisons: number(&self.comparisons)?,
                ..Default::default()
            },
        };
        request.validate().map_err(|e| e.to_string())?;
        Ok(request)
    }
}
fn number(value: &str) -> Result<usize, String> {
    if value.is_empty() || value.len() > 20 || !value.bytes().all(|b| b.is_ascii_digit()) {
        return Err("Enter explicit nonnegative whole-number coordinates and limits.".into());
    }
    value
        .parse()
        .map_err(|_| "Number exceeds the supported range.".into())
}
