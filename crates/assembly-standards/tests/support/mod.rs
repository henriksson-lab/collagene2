//! Literal fixture construction on the current native input axes.
use collagene_assembly_standards::input::{Axis, Input, Item, Span};
use collagene_model::{Sequence, Topology};

pub fn item(
    id: &str,
    slot: &str,
    sequence: Sequence,
    body_start: usize,
    body_end: usize,
) -> (Axis, Item) {
    let length = sequence.len();
    (
        Axis {
            id: id.into(),
            sequence,
            topology: Topology::Linear,
        },
        Item {
            id: id.into(),
            slot: slot.into(),
            axis_id: id.into(),
            interval: Span { start: 0, length },
            reverse: false,
            body_start,
            body_end,
        },
    )
}

pub fn declared(items: &[(Axis, Item)]) -> Input {
    let (axes, items) = items
        .iter()
        .enumerate()
        .map(|(index, (axis, item))| {
            let mut axis = axis.clone();
            let mut item = item.clone();
            // Repeated slot uses are distinct declared occurrences, even if every
            // base and label is equal. Geometry/grammar checks decide their legality.
            axis.id = format!("axis-{index}");
            item.id = format!("item-{index}-{}", item.id);
            item.axis_id = axis.id.clone();
            (axis, item)
        })
        .unzip();
    Input {
        phase_id: "declared-parts".into(),
        axes,
        items,
        contexts: Vec::new(),
    }
}

pub fn rule_uses_motif(
    profile: &collagene_assembly_standards::profile::Profile,
    rule_id: &str,
    motif: &str,
) -> bool {
    profile
        .phase("declared-parts")
        .unwrap()
        .rules
        .iter()
        .any(|rule| {
            rule.id == rule_id
                && matches!(&rule.predicate,
            collagene_assembly_standards::rules::Predicate::Sites { motif_id, .. }
                if motif_id == motif)
        })
}
