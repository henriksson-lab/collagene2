//! Compact source context. Original files and opaque metadata never enter a prompt.
use collagene_model::{Feature, Molecule};
use serde_json::{Value, json};

fn text(value: &str, max: usize) -> String {
    value.chars().take(max).collect()
}
pub(crate) fn feature_card(index: usize, feature: &Feature) -> Value {
    let all_spans = feature.location.spans();
    let spans_complete = all_spans.len() <= 32;
    let spans: Vec<_> = all_spans.into_iter().take(32)
        .map(|(start,end,reverse)| json!({"first_base":start+1,"last_base":end,"strand":if reverse{"reverse"}else{"forward"}})).collect();
    let qualifiers: Vec<_> = feature.qualifiers.iter().filter(|(key,_)| matches!(key.as_str(), "gene"|"product"|"label"|"note"|"codon_start"|"transl_table"))
        .take(8).map(|(key,value)|json!({"name":text(key,64),"value":value.as_ref().map(|value|text(value,180))})).collect();
    json!({"feature_index":index,"label":text(feature.label(),160),"kind":text(&feature.kind,80),"spans":spans,"spans_complete":spans_complete,
        "needs_review":feature.needs_review,"qualifiers":qualifiers})
}
pub(crate) fn context(
    molecule: &Molecule,
    document: &Value,
    selection: Option<(usize, usize)>,
    selected: Option<usize>,
) -> Value {
    let mut indices = Vec::new();
    if let Some(selected) = selected {
        indices.push(selected);
    }
    if let Some((start, end)) = selection {
        for (index, feature) in molecule.features.iter().enumerate() {
            if indices.len() >= 64 {
                break;
            }
            if !indices.contains(&index)
                && feature
                    .location
                    .spans()
                    .iter()
                    .any(|(a, b, _)| *a < end && *b > start)
            {
                indices.push(index);
            }
        }
    }
    for index in 0..molecule.features.len() {
        if indices.len() >= 64 {
            break;
        }
        if !indices.contains(&index) {
            indices.push(index);
        }
    }
    let mut annotations = Vec::new();
    let mut bytes = 0;
    for index in indices {
        let card = feature_card(index, &molecule.features[index]);
        let size = serde_json::to_vec(&card)
            .map(|bytes| bytes.len())
            .unwrap_or_default();
        if bytes + size > 20 << 10 {
            break;
        }
        bytes += size;
        annotations.push(card);
    }
    let shown = annotations.len();
    json!({"current_document":{"reference":document,"name":text(&molecule.name,256),"length":molecule.sequence.len(),"alphabet":molecule.sequence.alphabet(),"topology":molecule.topology},
        "display_coordinates":"one-based inclusive; native tool arguments use zero-based half-open coordinates",
        "selection":selection.map(|(start,end)|if start==end {json!({"insertion_boundary_after_base":start,"tool_start":start,"tool_end":end})} else {json!({"first_base":start+1,"last_base":end,"tool_start":start,"tool_end":end})}),
        "selected_feature":selected,"annotations":annotations,"annotation_total":molecule.features.len(),"annotations_complete":shown==molecule.features.len(),
        "sequence_available_through_tools":true})
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn context_excludes_opaque_source_data_and_identifies_caret_boundary() {
        let mut molecule =
            Molecule::dna("test", "ATGGCTTAA", collagene_model::Topology::Circular).unwrap();
        molecule.original_genbank = Some("PRIVATE_SOURCE_BLOB".into());
        molecule
            .metadata
            .insert("attachment".into(), "PRIVATE_SOURCE_BLOB".into());
        let context = context(
            &molecule,
            &json!({"id":"current","revision":"current"}),
            Some((3, 3)),
            None,
        );
        assert!(!context.to_string().contains("PRIVATE_SOURCE_BLOB"));
        assert_eq!(context["selection"]["insertion_boundary_after_base"], 3);
    }
}
