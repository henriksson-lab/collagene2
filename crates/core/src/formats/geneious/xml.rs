//! XML admission before allocating the DOM. The DOM still validates XML syntax.
use super::{bad, unsupported};
use collagene_model::Error;
use roxmltree::{Document, Node, ParsingOptions};

const MAX_NODES: u32 = 100_000;
const MAX_DEPTH: usize = 64;
pub(super) fn parse(text: &str) -> Result<Document<'_>, Error> {
    let bytes = text.as_bytes();
    let mut at = 0;
    let mut depth = 0usize;
    let mut nodes = 0usize;
    while at < bytes.len() {
        if bytes[at] != b'<' {
            at += 1;
            continue;
        }
        if bytes[at..].starts_with(b"<!--") {
            let end = text[at + 4..]
                .find("-->")
                .ok_or_else(|| bad("unclosed XML comment"))?;
            at += 4 + end + 3;
            continue;
        }
        if bytes[at..].starts_with(b"<![CDATA[") {
            let end = text[at + 9..]
                .find("]]>")
                .ok_or_else(|| bad("unclosed CDATA"))?;
            at += 9 + end + 3;
            continue;
        }
        if bytes[at..].starts_with(b"<!") {
            return Err(unsupported(
                "Geneious DTD/entity declarations are not supported",
            ));
        }
        let closing = bytes.get(at + 1) == Some(&b'/');
        let processing = bytes.get(at + 1) == Some(&b'?');
        let mut quote = None;
        let mut end = at + 1;
        while end < bytes.len() {
            let b = bytes[end];
            if let Some(q) = quote {
                if b == q {
                    quote = None;
                }
            } else if b == b'\'' || b == b'"' {
                quote = Some(b);
            } else if b == b'>' {
                break;
            }
            end += 1;
        }
        if end == bytes.len() {
            return Err(bad("unclosed XML tag"));
        }
        if !processing {
            if closing {
                depth = depth.checked_sub(1).ok_or_else(|| bad("unbalanced XML"))?;
            } else {
                nodes += 1;
                if nodes > MAX_NODES as usize {
                    return Err(Error::TooLarge);
                }
                if depth >= MAX_DEPTH {
                    return Err(Error::TooLarge);
                }
                if bytes.get(end - 1) != Some(&b'/') {
                    depth += 1;
                }
            }
        }
        at = end + 1;
    }
    let doc = Document::parse_with_options(
        text,
        ParsingOptions {
            allow_dtd: false,
            nodes_limit: MAX_NODES,
            entity_resolver: None,
        },
    )
    .map_err(|e| bad(format!("invalid Geneious XML: {e}")))?;
    if doc
        .descendants()
        .any(|n| n.is_element() && n.tag_name().namespace().is_some())
    {
        return Err(unsupported("namespaced Geneious XML is not supported"));
    }
    Ok(doc)
}
pub(super) fn child<'a, 'i>(node: Node<'a, 'i>, name: &str) -> Result<Option<Node<'a, 'i>>, Error> {
    let mut matches = node
        .children()
        .filter(|n| n.is_element() && n.tag_name().name() == name);
    let first = matches.next();
    if matches.next().is_some() {
        return Err(bad(format!("duplicate Geneious {name} field")));
    }
    Ok(first)
}
pub(super) fn required<'a, 'i>(node: Node<'a, 'i>, name: &str) -> Result<Node<'a, 'i>, Error> {
    child(node, name)?.ok_or_else(|| bad(format!("missing Geneious {name} field")))
}
pub(super) fn scalar<'a, 'i>(node: Node<'a, 'i>) -> Result<&'a str, Error> {
    if node.children().any(|n| n.is_element()) {
        return Err(bad("nested content in scalar Geneious field"));
    }
    if node.children().filter(|n| n.is_text()).count() > 1 {
        return Err(bad("split text in scalar Geneious field"));
    }
    Ok(node.text().unwrap_or(""))
}
pub(super) fn value<'a, 'i>(node: Node<'a, 'i>) -> Result<&'a str, Error> {
    let value = scalar(node)?;
    if value.len() > 1 << 20 {
        return Err(Error::TooLarge);
    }
    Ok(value)
}
