//! Compact presentation of captured annotations in component and builder coordinates.
use collagene_core::planning::workflow::{Placement, Workflow};
use collagene_model::Feature;

struct Mark {
    feature: Feature,
    start: usize,
    end: usize,
    reverse: bool,
    partial: bool,
    lane: usize,
}
struct Segment {
    start: usize,
    end: usize,
    label: String,
}
pub(super) struct LinearMap {
    length: usize,
    marks: Vec<Mark>,
    segments: Vec<Segment>,
}
impl LinearMap {
    fn intended_length(workflow: &Workflow, id: &str) -> usize {
        workflow
            .component(id)
            .map(|piece| {
                piece.end.saturating_sub(piece.start)
                    + workflow
                        .intended_flanks(id)
                        .map(|flanks| flanks.prefix.len() + flanks.suffix.len())
                        .unwrap_or(0)
                    + usize::from(workflow.added_tail(id).is_some())
            })
            .unwrap_or(0)
    }
    /// One shared display axis includes collected pieces and the intended result.
    pub fn reference_length(workflow: &Workflow) -> usize {
        let components = workflow
            .components
            .iter()
            .map(|component| Self::intended_length(workflow, &component.id))
            .max()
            .unwrap_or(1);
        let construct = workflow
            .builder
            .as_ref()
            .map(|builder| {
                builder
                    .arrangement
                    .iter()
                    .map(|placement| match placement {
                        Placement::Component { component, .. } => {
                            Self::intended_length(workflow, component)
                        }
                        Placement::Spacer { bases } => bases.len(),
                    })
                    .fold(0usize, usize::saturating_add)
            })
            .unwrap_or(0);
        components.max(construct).max(1)
    }
    fn new() -> Self {
        Self {
            length: 0,
            marks: vec![],
            segments: vec![],
        }
    }
    pub fn component(workflow: &Workflow, id: &str, reverse: bool) -> Option<Self> {
        let mut map = Self::new();
        map.append_intended_component(workflow, id, reverse)?;
        Some(map.layout())
    }
    pub fn combined(workflow: &Workflow) -> Option<Self> {
        let mut map = Self::new();
        for placement in &workflow.builder.as_ref()?.arrangement {
            match placement {
                Placement::Component { component, reverse } => {
                    map.append_intended_component(workflow, component, *reverse)?
                }
                Placement::Spacer { bases } => map.append_spacer(bases, "Spacer")?,
            }
        }
        (map.length > 0).then(|| map.layout())
    }
    fn append_intended_component(
        &mut self,
        workflow: &Workflow,
        id: &str,
        reverse: bool,
    ) -> Option<()> {
        let flanks = workflow.intended_flanks(id);
        if let Some(flanks) = flanks.filter(|flanks| !flanks.prefix.is_empty()) {
            self.append_spacer(&flanks.prefix, "5′ cloning-site bases")?;
        }
        self.append_component(workflow, id, reverse)?;
        if let Some(flanks) = flanks.filter(|flanks| !flanks.suffix.is_empty()) {
            self.append_spacer(&flanks.suffix, "3′ cloning-site bases")?;
        }
        if let Some(tail) = workflow.added_tail(id) {
            self.append_spacer(tail.as_str(), &format!("3′ {} tail", tail.as_str()))?;
        }
        Some(())
    }
    fn append_spacer(&mut self, bases: &str, label: &str) -> Option<()> {
        let end = self.length.checked_add(bases.len())?;
        self.segments.push(Segment {
            start: self.length,
            end,
            label: label.into(),
        });
        self.length = end;
        Some(())
    }
    pub fn from_molecule(source: &collagene_model::Molecule) -> Self {
        let mut map = Self::new();
        map.length = source.sequence.len();
        map.segments.push(Segment {
            start: 0,
            end: map.length,
            label: source.name.clone(),
        });
        for feature in source
            .features
            .iter()
            .filter(|feature| !feature.kind.eq_ignore_ascii_case("source"))
        {
            for (start, end, reverse) in feature.location.spans() {
                if map.marks.len() >= 256 {
                    break;
                }
                map.marks.push(Mark {
                    feature: feature.clone(),
                    start,
                    end,
                    reverse,
                    partial: false,
                    lane: 0,
                });
            }
        }
        map.layout()
    }
    fn append_component(&mut self, workflow: &Workflow, id: &str, reverse: bool) -> Option<()> {
        let component = workflow.component(id).ok()?;
        let source = &workflow.plan.inputs.iter().find(|p| p.id == id)?.molecule;
        let source_spans = component.source_spans(source).ok()?;
        let offset = self.length;
        self.length = offset.checked_add(component.end - component.start)?;
        self.segments.push(Segment {
            start: offset,
            end: self.length,
            label: component.label.clone(),
        });
        'features: for feature in &source.features {
            if feature.kind.eq_ignore_ascii_case("source") {
                continue;
            }
            for (start, end, strand) in feature.location.spans() {
                let mut relative = 0;
                for (selected_start, selected_end) in &source_spans {
                    let a = start.max(*selected_start);
                    let b = end.min(*selected_end);
                    if a < b {
                        if self.marks.len() >= 256 {
                            break 'features;
                        }
                        let (a, b) = (relative + a - selected_start, relative + b - selected_start);
                        let (a, b) = if reverse {
                            (
                                component.end - component.start - b,
                                component.end - component.start - a,
                            )
                        } else {
                            (a, b)
                        };
                        self.marks.push(Mark {
                            feature: feature.clone(),
                            start: offset + a,
                            end: offset + b,
                            reverse: strand ^ reverse,
                            partial: !source_spans.iter().any(|(a, b)| start >= *a && end <= *b),
                            lane: 0,
                        });
                    }
                    relative += selected_end - selected_start;
                }
            }
        }
        Some(())
    }
    fn layout(mut self) -> Self {
        self.marks.sort_by_key(|m| (m.start, m.end));
        let mut ends = [0; 2];
        self.marks.retain_mut(|mark| {
            let Some(lane) = ends.iter().position(|end| *end <= mark.start) else {
                return false;
            };
            mark.lane = lane;
            ends[lane] = mark.end;
            true
        });
        self
    }
}

#[cfg(target_arch = "wasm32")]
use leptos::prelude::*;
#[cfg(target_arch = "wasm32")]
#[component]
pub(super) fn MapView(
    map: LinearMap,
    label: String,
    #[prop(default=Signal::derive(||None))] scale_length: Signal<Option<usize>>,
) -> impl IntoView {
    let map_length = map.length;
    let length = map_length.max(1) as f64;
    view! {
        <div class="wf-linear-map" role="img" aria-label=format!("{label}, {} bp",map_length)>
            <div class="wf-map-canvas" style:width=move ||scale_length.get().map(|reference|format!("calc((100cqi - 48px) * {})",map_length as f64/reference.max(map_length).max(1) as f64)).unwrap_or_else(||"100%".into())>
            <div class="wf-map-backbone"></div>
            {map.segments.into_iter().enumerate().map(|(index,segment)|view! {
                <div class="wf-map-segment" class:alternate=index%2==1
                    title=format!("{} · {}–{}",segment.label,segment.start+1,segment.end)
                    style=format!("left:{}%;width:{}%",segment.start as f64/length*100.,(segment.end-segment.start) as f64/length*100.)></div>
            }).collect_view()}
            {map.marks.into_iter().map(|mark| {
                let color = crate::viewer::map::renderer::css_color_for_strand(&mark.feature,mark.reverse);
                let points = if mark.reverse { "100,2 10,2 0,10 10,18 100,18" } else { "0,2 90,2 100,10 90,18 0,18" };
                let label = mark.feature.label().to_string();
                let title = format!("{} · {}–{}{}",label,mark.start+1,mark.end,if mark.partial {" · partial"} else {""});
                view! {
                    <div class="wf-map-feature" title=title style=format!("left:{}%;width:{}%;top:{}px",mark.start as f64/length*100.,(mark.end-mark.start) as f64/length*100.,mark.lane*22+3)>
                        <svg viewBox="0 0 100 20" preserveAspectRatio="none" aria-hidden="true"><polygon points=points fill=color/></svg>
                        <span>{label}</span>
                    </div>
                }
            }).collect_view()}
            <span class="wf-map-length">{format!("{} bp",map_length)}</span>
            </div>
        </div>
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::{Location, Molecule, Topology};
    fn fixture() -> Workflow {
        let mut source = Molecule::dna("source", &"A".repeat(80), Topology::Linear).unwrap();
        source.features.push(Feature {
            kind: "CDS".into(),
            location: Location::Complement(Box::new(Location::range(20, 40))),
            qualifiers: vec![("label".into(), Some("gene".into()))],
            needs_review: false,
        });
        let mut w = Workflow::new("assembly".into());
        w.capture(&source, "doc".into(), "event".into(), Some((10, 70)), false)
            .unwrap();
        w
    }
    #[test]
    fn reverse_mirrors_selected_coordinates_and_feature_direction() {
        let w = fixture();
        let forward = LinearMap::component(&w, "component-1", false).unwrap();
        let reversed = LinearMap::component(&w, "component-1", true).unwrap();
        assert_eq!(forward.length, 60);
        assert_eq!(
            (
                forward.marks[0].start,
                forward.marks[0].end,
                forward.marks[0].reverse
            ),
            (10, 30, true)
        );
        assert_eq!(
            (
                reversed.marks[0].start,
                reversed.marks[0].end,
                reversed.marks[0].reverse
            ),
            (30, 50, false)
        );
    }
    #[test]
    fn summary_follows_builder_order_orientation_and_spacer_offsets() {
        let mut w = fixture();
        w.builder.as_mut().unwrap().arrangement = vec![
            Placement::Spacer {
                bases: "GGCC".into(),
            },
            Placement::Component {
                component: "component-1".into(),
                reverse: true,
            },
        ];
        let map = LinearMap::combined(&w).unwrap();
        assert_eq!(map.length, w.target().unwrap().sequence.len());
        assert_eq!(
            (map.marks[0].start, map.marks[0].end, map.marks[0].reverse),
            (34, 54, false)
        );
        assert_eq!((map.segments[1].start, map.segments[1].end), (4, 64));
    }
    #[test]
    fn selection_clips_features_and_empty_builder_has_no_summary() {
        let mut w = fixture();
        w.components[0].start = 30;
        let map = LinearMap::component(&w, "component-1", false).unwrap();
        assert_eq!(
            (map.marks[0].start, map.marks[0].end, map.marks[0].partial),
            (0, 10, true)
        );
        assert!(LinearMap::combined(&w).is_none());
    }
}

#[cfg(test)]
mod circular_tests {
    use super::*;
    use collagene_model::{Feature, Location, Molecule, Topology};
    #[test]
    fn wrapped_source_features_keep_order_and_reverse_coordinates() {
        let mut source = Molecule::dna("Circle", &"A".repeat(80), Topology::Circular).unwrap();
        source.features.push(Feature {
            kind: "CDS".into(),
            location: Location::range(0, 20),
            qualifiers: vec![],
            needs_review: false,
        });
        let mut workflow = Workflow::new("Wrapped".into());
        workflow
            .capture(
                &source,
                "doc".into(),
                "event".into(),
                Some((60, 100)),
                false,
            )
            .unwrap();
        let forward = LinearMap::component(&workflow, "component-1", false).unwrap();
        let reverse = LinearMap::component(&workflow, "component-1", true).unwrap();
        assert_eq!((forward.marks[0].start, forward.marks[0].end), (20, 40));
        assert_eq!((reverse.marks[0].start, reverse.marks[0].end), (0, 20));
        assert!(reverse.marks[0].reverse);
    }
}
