//! Presentation choices over native graph receipts; no contour/chemistry solver.
use crate::sources::identity::SourceInfo;
use collagene_core::cloning::topo::{graph_history as graph, physical as p};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Draft {
    pub graph: Option<graph::Selection>,
    pub component: Option<usize>,
    pub anchor: Option<usize>,
    pub offset: String,
    pub name: String,
    pub options: p::projection::Options,
}
impl Default for Draft {
    fn default() -> Self {
        Self {
            graph: None,
            component: None,
            anchor: None,
            offset: "0".into(),
            name: "Saved graph component".into(),
            options: Default::default(),
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Anchor {
    pub strand: usize,
    pub start: usize,
    pub end: usize,
    pub label: String,
}
/// These are actual source-placement intervals in the selected native component.
/// No DNA/name match chooses a strand, component, orientation or origin.
pub(crate) fn anchors(
    inspection: &graph::Inspection,
    component: usize,
) -> Result<Vec<Anchor>, String> {
    let actual = &inspection.report.physical.product;
    let component = actual
        .components
        .get(component)
        .ok_or("Choose a retained component.")?;
    let mut anchors = vec![];
    for chain in &component.chains {
        let chain = actual
            .chains
            .get(*chain)
            .ok_or("Native graph chain is unavailable.")?;
        for placement in &chain.sources {
            if anchors.len() == 8192 {
                return Err("This component exceeds the source-placement display bound.".into());
            }
            let strand = inspection
                .report
                .preparation
                .substrates
                .strands
                .get(placement.source_strand)
                .ok_or("Native source strand is unavailable.")?;
            if placement.start >= placement.end || placement.end > strand.sequence.len() {
                return Err("Native source placement is outside its retained strand.".into());
            }
            anchors.push(Anchor {
                strand: placement.source_strand,
                start: placement.start,
                end: placement.end,
                label: format!(
                    "{} · source bases {}–{}",
                    strand.id,
                    placement.start + 1,
                    placement.end
                ),
            });
        }
    }
    Ok(anchors)
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Choice {
    pub graph: graph::Selection,
    pub selection: p::projection::Selection,
    pub options: p::projection::Options,
    pub name: String,
}
impl Draft {
    pub fn choice(&self, inspection: &graph::Inspection) -> Result<Choice, String> {
        if self.name.is_empty()
            || self.name.len() > 256
            || self.name.trim() != self.name
            || self.name.chars().any(char::is_control)
            || self.offset.is_empty()
            || self.offset.len() > 16
            || !self.offset.bytes().all(|byte| byte.is_ascii_digit())
        {
            return Err("Enter a product name and a bounded whole-number source offset.".into());
        }
        if self.graph.as_ref() != Some(&inspection.selection) {
            return Err("Inspect the exact selected saved graph again.".into());
        }
        let component = self.component.ok_or("Choose a component explicitly.")?;
        let anchors = anchors(inspection, component)?;
        let anchor = anchors
            .get(
                self.anchor
                    .ok_or("Choose a source strand interval for orientation.")?,
            )
            .ok_or("Choose a current source strand interval.")?;
        let offset = self
            .offset
            .parse::<usize>()
            .map_err(|_| "Enter a whole-number source offset.")?;
        if offset >= anchor.end - anchor.start {
            return Err("The offset is outside the chosen source interval.".into());
        }
        Ok(Choice {
            graph: inspection.selection.clone(),
            selection: p::projection::Selection {
                source_batch_revision: inspection.report.physical.batch_revision.clone(),
                component,
                reference_seed: p::Call {
                    strand: anchor.strand,
                    index: anchor.start + offset,
                },
            },
            options: self.options.clone(),
            name: self.name.clone(),
        })
    }
}
#[derive(Clone)]
pub(crate) struct Capture {
    pub source: Option<SourceInfo>,
    pub epoch: u64,
    pub generation: u32,
    pub draft: Draft,
}
impl Capture {
    pub fn current(
        &self,
        source: &Option<SourceInfo>,
        epoch: u64,
        generation: u32,
        draft: &Draft,
    ) -> Result<(), String> {
        if self.source != *source
            || self.epoch != epoch
            || self.generation != generation
            || self.draft != *draft
        {
            return Err(
                "The source, saved graph or component choices changed; inspect again.".into(),
            );
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::material::lineage::EventBinding;
    use collagene_model::{Alphabet, Topology};
    fn source(event: char) -> Option<SourceInfo> {
        Some(SourceInfo {
            binding: EventBinding {
                document_id: "equal DNA".into(),
                event_id: format!("event-{}", event.to_string().repeat(64)),
                revision: "a".repeat(64),
            },
            name: "Same sequence".into(),
            length: 30,
            alphabet: Alphabet::Dna,
            topology: Topology::Linear,
        })
    }
    #[test]
    fn graph_component_create_capture_refuses_changed_event_epoch_settings_and_generation() {
        let draft = Draft::default();
        let capture = Capture {
            source: source('b'),
            epoch: 7,
            generation: 2,
            draft: draft.clone(),
        };
        assert!(capture.current(&source('b'), 7, 2, &draft).is_ok());
        assert!(capture.current(&source('c'), 7, 2, &draft).is_err());
        assert!(capture.current(&source('b'), 8, 2, &draft).is_err());
        assert!(capture.current(&source('b'), 7, 3, &draft).is_err());
        let mut changed = draft.clone();
        changed.options.require_known_terminal_chemistry = true;
        assert!(capture.current(&source('b'), 7, 2, &changed).is_err());
        changed = draft;
        changed.name = "Different retained product".into();
        assert!(capture.current(&source('b'), 7, 2, &changed).is_err());
    }
}
