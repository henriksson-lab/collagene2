//! Compact source context. Original files and opaque metadata never enter a prompt.
use collagene_chat_protocol::Source;
use collagene_model::{Feature, Molecule};
use serde_json::{Value, json};
use std::collections::BTreeMap;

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
const MAX_CONTEXT_BYTES: usize = 16 << 10;

pub(crate) fn context(
    current: &Molecule,
    sources: &[Source],
    references: &BTreeMap<String, Value>,
    selection: Option<(usize, usize)>,
    selected: Option<usize>,
) -> Result<Value, String> {
    let roster: Vec<_> = std::iter::once(("current", current))
        .chain(
            sources
                .iter()
                .map(|source| (source.alias.as_str(), &source.molecule)),
        )
        .collect();
    let mut cards = Vec::with_capacity(roster.len());
    let mut candidates = Vec::with_capacity(roster.len());
    for (alias, molecule) in &roster {
        let reference = references
            .get(*alias)
            .ok_or("Selected source reference is missing.")?;
        cards.push(json!({"alias":alias,"reference":reference,"name":text(&molecule.name,120),
            "length":molecule.sequence.len(),"alphabet":molecule.sequence.alphabet(),"topology":molecule.topology,
            "annotation_total":molecule.features.len(),"annotations":[],"annotations_complete":molecule.features.is_empty()}));
        let mut indices = Vec::new();
        if *alias == "current" {
            if let Some(index) = selected {
                indices.push(index);
            }
            if let Some((start, end)) = selection {
                for (index, feature) in molecule.features.iter().enumerate() {
                    if indices.len() >= 64 {
                        break;
                    }
                    if feature
                        .location
                        .spans()
                        .iter()
                        .any(|(a, b, _)| *a < end && *b > start)
                        && !indices.contains(&index)
                    {
                        indices.push(index);
                    }
                }
            }
        }
        // Show useful annotated loci before generic source records. Preserve the
        // native indices; labels never become an alternative identity system.
        for preferred in [true, false] {
            for (index, feature) in molecule.features.iter().enumerate() {
                if indices.len() >= 64 {
                    break;
                }
                let useful = matches!(
                    feature.kind.as_str(),
                    "CDS" | "gene" | "promoter" | "rep_origin" | "primer_bind"
                );
                if useful == preferred && !indices.contains(&index) {
                    indices.push(index);
                }
            }
        }
        candidates.push(indices.into_iter().take(64).collect::<Vec<_>>().into_iter());
    }
    let mut context = json!({"current_source":"current","sources":cards,
        "display_coordinates":"one-based inclusive; native tool arguments use zero-based half-open coordinates",
        "selection":selection.map(|(start,end)|if start==end {json!({"insertion_boundary_after_base":start,"tool_start":start,"tool_end":end})} else {json!({"first_base":start+1,"last_base":end,"tool_start":start,"tool_end":end})}),
        "selected_feature":selected,"sequence_available_through_tools":true});
    if serde_json::to_vec(&context)
        .map_err(|_| "Cannot encode source context.")?
        .len()
        > MAX_CONTEXT_BYTES
    {
        return Err("Selected source descriptions exceed the context limit.".into());
    }
    // Round robin keeps donors visible without multiplying the prompt budget by
    // their count. A large annotation is omitted whole, never clipped into DNA.
    loop {
        let mut progressed = false;
        for (source_index, indices) in candidates.iter_mut().enumerate() {
            let Some(index) = indices.next() else {
                continue;
            };
            progressed = true;
            let annotations = context["sources"][source_index]["annotations"]
                .as_array_mut()
                .unwrap();
            annotations.push(feature_card(index, &roster[source_index].1.features[index]));
            context["sources"][source_index]["annotations_complete"] = json!(
                context["sources"][source_index]["annotations"]
                    .as_array()
                    .unwrap()
                    .len()
                    == roster[source_index].1.features.len()
            );
            if serde_json::to_vec(&context)
                .map_err(|_| "Cannot encode source context.")?
                .len()
                > MAX_CONTEXT_BYTES
            {
                context["sources"][source_index]["annotations"]
                    .as_array_mut()
                    .unwrap()
                    .pop();
                context["sources"][source_index]["annotations_complete"] = json!(false);
            }
        }
        if !progressed {
            break;
        }
    }
    Ok(context)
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
            &[],
            &std::collections::BTreeMap::from([(
                "current".into(),
                json!({"id":"current","revision":"current"}),
            )]),
            Some((3, 3)),
            None,
        )
        .unwrap();
        assert!(!context.to_string().contains("PRIVATE_SOURCE_BLOB"));
        assert_eq!(context["selection"]["insertion_boundary_after_base"], 3);
    }

    #[test]
    fn selected_sources_share_one_context_budget_and_keep_exact_feature_indices() {
        use collagene_chat_protocol::Source;
        let mut current =
            Molecule::dna("current", "ATGGCTTAA", collagene_model::Topology::Circular).unwrap();
        for index in 0..100 {
            current.features.push(Feature {
                kind: "CDS".into(),
                location: collagene_model::Location::range(0, 9),
                needs_review: false,
                qualifiers: vec![(
                    "label".into(),
                    Some(format!("gene{index}{}", "x".repeat(300))),
                )],
            });
        }
        let sources = (0..7)
            .map(|index| Source {
                alias: format!("donor{index}"),
                molecule: current.clone(),
            })
            .collect::<Vec<_>>();
        let mut references = std::collections::BTreeMap::from([(
            "current".into(),
            json!({"id":"a","revision":"a".repeat(64)}),
        )]);
        for source in &sources {
            references.insert(
                source.alias.clone(),
                json!({"id":source.alias,"revision":"b".repeat(64)}),
            );
        }
        let context = context(&current, &sources, &references, None, Some(99)).unwrap();
        assert!(serde_json::to_vec(&context).unwrap().len() <= 16 << 10);
        assert_eq!(context["sources"][0]["annotations"][0]["feature_index"], 99);
        for card in context["sources"].as_array().unwrap() {
            assert!(!card["annotations"].as_array().unwrap().is_empty());
            assert_eq!(card["annotations_complete"], false);
            assert_eq!(
                card["reference"],
                references[card["alias"].as_str().unwrap()]
            );
        }
    }
}
