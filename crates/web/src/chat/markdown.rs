//! Render assistant Markdown without accepting model-authored HTML or active media.
use pulldown_cmark::{Event, Options, Parser, Tag, TagEnd, html};

fn safe_link(destination: &str) -> bool {
    let destination = destination.to_ascii_lowercase();
    destination.starts_with("https://")
        || destination.starts_with("http://")
        || destination.starts_with("mailto:")
}

/// The HTML writer escapes all text and attributes. Raw HTML is converted into
/// text first; images become their alt text, so a response cannot load trackers.
pub(super) fn render(source: &str) -> String {
    let mut links = Vec::new();
    let parser = Parser::new_ext(
        source,
        Options::ENABLE_TABLES | Options::ENABLE_STRIKETHROUGH,
    )
    .filter_map(|event| match event {
        Event::Html(text) | Event::InlineHtml(text) => Some(Event::Text(text)),
        Event::Start(Tag::Image { .. }) | Event::End(TagEnd::Image) => None,
        Event::Start(Tag::Link { ref dest_url, .. }) => {
            let allowed = safe_link(dest_url);
            links.push(allowed);
            allowed.then_some(event)
        }
        Event::End(TagEnd::Link) => links.pop().unwrap_or(false).then_some(event),
        event => Some(event),
    });
    let mut output = String::new();
    html::push_html(&mut output, parser);
    // These are only parser-generated anchors; model-authored tags were escaped.
    output.replace(
        "<a href=",
        "<a target=\"_blank\" rel=\"noopener noreferrer\" href=",
    )
}

#[cfg(test)]
mod tests {
    use super::render;

    #[test]
    fn renders_emphasis_lists_code_and_tables() {
        let output = render(
            "**Fragment 1** has *features* and `ATGC`.\n\n1. Backbone\n2. Insert\n\n```text\n<A>\n```\n\n| Part | Size |\n|---|---|\n| Gene | 12 |\n",
        );
        assert!(output.contains("<strong>Fragment 1</strong>"));
        assert!(output.contains("<em>features</em>"));
        assert!(output.contains("<code>ATGC</code>"));
        assert!(output.contains("<ol>"));
        assert!(output.contains("<li>Insert</li>"));
        assert!(output.contains("<pre><code class=\"language-text\">&lt;A&gt;"));
        assert!(output.contains("<table>"));
    }

    #[test]
    fn escapes_html_and_rejects_executable_links_and_external_images() {
        let output = render(
            "<script>alert(1)</script>\n\n<img src=x onerror=alert(1)>\n\n[bad](javascript:alert%281%29) [data](data:text/html,test) [relative](//example.org)\n\n![image](https://tracker.example/collect)\n\n[good](https://example.org/a?x=1&y=2) [mail](mailto:user@example.org)",
        );
        assert!(!output.contains("<script>"));
        assert!(!output.contains("<img"));
        assert!(output.contains("&lt;script&gt;"));
        assert!(!output.contains("href=\"javascript:"));
        assert!(!output.contains("href=\"data:"));
        assert!(!output.contains("href=\"//"));
        assert!(!output.contains("tracker.example"));
        assert!(output.contains("href=\"https://example.org/a?x=1&amp;y=2\""));
        assert!(output.contains("rel=\"noopener noreferrer\""));
        assert!(output.contains("href=\"mailto:user@example.org\""));
    }
}
