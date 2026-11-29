use super::{
    bad, unsupported,
    xml::{child, required, value},
};
use collagene_model::{Error, Feature, Location};
use roxmltree::Node;

fn flag(node: Node<'_, '_>, name: &str) -> Result<bool, Error> {
    match node.attribute(name) {
        None | Some("false") => Ok(false),
        Some("true") => Ok(true),
        _ => Err(bad(format!("invalid Geneious interval {name} flag"))),
    }
}
fn interval(node: Node<'_, '_>, length: usize) -> Result<Option<Location>, Error> {
    // These literal attributes were independently observed. Gap-restoration flags
    // remain documentary: this profile imports ungapped stored charSequence only.
    for attr in node.attributes() {
        if !matches!(
            attr.name(),
            "beginsBeforeMinimumIndex"
                | "endsAfterMaximumIndex"
                | "isTruncatedAtMinimumIndexWhenRestoringGaps"
                | "isTruncatedAtMaximumIndexWhenRestoringGaps"
        ) {
            return Ok(None);
        }
        flag(node, attr.name())?;
    }
    if node.children().filter(|n| n.is_element()).any(|n| {
        !matches!(
            n.tag_name().name(),
            "minimumIndex" | "maximumIndex" | "direction"
        )
    }) {
        return Ok(None);
    }
    let start = value(required(node, "minimumIndex")?)?.parse::<usize>();
    let end = value(required(node, "maximumIndex")?)?.parse::<usize>();
    let (Ok(start), Ok(end)) = (start, end) else {
        return Ok(None);
    };
    if start == 0 || start > end || end > length {
        return Ok(None);
    }
    let range = Location::Range {
        start: start - 1,
        end,
        before: flag(node, "beginsBeforeMinimumIndex")?,
        after: flag(node, "endsAfterMaximumIndex")?,
    };
    Ok(match value(required(node, "direction")?)? {
        "leftToRight" => Some(range),
        "rightToLeft" => Some(Location::Complement(Box::new(range))),
        // Native ranges imply a direction. Preserve undirected source locations
        // without silently assigning them a translation strand.
        "none" => None,
        _ => None,
    })
}

pub(super) fn parse(root: Node<'_, '_>, length: usize) -> Result<(Vec<Feature>, usize), Error> {
    let Some(annotations) = child(root, "sequenceAnnotations")? else {
        return Ok((vec![], 0));
    };
    let count = annotations.children().filter(|n| n.is_element()).count();
    if count > 10_000 {
        return Err(Error::TooLarge);
    }
    let mut features = Vec::with_capacity(count);
    let mut unresolved = 0;
    for annotation in annotations.children().filter(|n| n.is_element()) {
        if annotation.tag_name().name() != "annotation" {
            return Err(unsupported("unrecognized Geneious annotation entry"));
        }
        let kind = value(required(annotation, "type")?)?;
        let name = value(required(annotation, "description")?)?;
        if kind.is_empty() || kind.len() > 4096 || name.len() > 4096 {
            return Err(Error::TooLarge);
        }
        let intervals = required(annotation, "intervals")?;
        let count = intervals.children().filter(|n| n.is_element()).count();
        if count > 64 {
            return Err(Error::TooLarge);
        }
        let mut parts = Vec::with_capacity(count);
        let mut supported = count > 0;
        for node in intervals.children().filter(|n| n.is_element()) {
            if node.tag_name().name() != "interval" {
                supported = false;
                continue;
            }
            if let Some(location) = interval(node, length)? {
                parts.push(location);
            } else {
                supported = false;
            }
        }
        let mut qualifiers = vec![
            ("label".into(), Some(name.into())),
            ("source:geneious:type".into(), Some(kind.into())),
        ];
        if let Some(source) = child(annotation, "qualifiers")? {
            if source.children().filter(|n| n.is_element()).count() > 128 {
                return Err(Error::TooLarge);
            }
            for qualifier in source.children().filter(|n| n.is_element()) {
                if qualifier.tag_name().name() != "qualifier" {
                    return Err(bad("unknown Geneious qualifier entry"));
                }
                let key = value(required(qualifier, "name")?)?;
                let val = value(required(qualifier, "value")?)?;
                if key.is_empty() || key.len() > 4096 {
                    return Err(Error::TooLarge);
                }
                // External strings cannot impersonate native application ledgers.
                let key = if key.starts_with("annotation_merge:") || key.starts_with("source:") {
                    format!("source:geneious:qualifier:{key}")
                } else {
                    key.to_owned()
                };
                qualifiers.push((key, Some(val.to_owned())));
            }
        }
        let location = if supported {
            if parts.len() == 1 {
                parts.remove(0)
            } else {
                Location::Join(parts)
            }
        } else {
            unresolved += 1;
            // Preserve complete original interval XML within this already bounded
            // source. No guessed circular wrap, strand, between-base or clipping.
            let raw = &intervals.document().input_text()[intervals.range()];
            if raw.len() > 1 << 20 {
                return Err(Error::TooLarge);
            }
            qualifiers.push(("source:geneious:intervals_xml".into(), Some(raw.into())));
            Location::Unresolved("Geneious interval direction, bounds or field profile is not mapped; inspect retained source intervals".into())
        };
        features.push(Feature {
            kind: kind.into(),
            location,
            qualifiers,
            needs_review: !supported,
        });
    }
    Ok((features, unresolved))
}
