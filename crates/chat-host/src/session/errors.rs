//! Native failures are bounded diagnostic data, never provider instructions.
use rmcp::service::ServiceError;

fn text(message: &str) -> String {
    let mut result = message.chars().take(1000).collect::<String>();
    if result.len() < message.len() {
        result.push_str(" … [diagnostic truncated]");
    }
    result
}
pub(super) fn rejected(name: &str, detail: &str) -> String {
    format!(
        "Native tool {name} rejected the request: {}. Correct the indicated field using the advertised schema; for a size/work limit, request a smaller explicit region or page.",
        text(detail)
    )
}
pub(super) fn transport(name: &str, error: ServiceError) -> String {
    match error {
        ServiceError::McpError(error) => rejected(name, &error.message),
        ServiceError::Timeout { .. } => format!(
            "Native tool {name} timed out. Request a smaller explicit region or page; no result was established."
        ),
        ServiceError::TransportClosed | ServiceError::Cancelled { .. } => format!(
            "The native analysis session closed during {name}; no result was established. Stop this tool sequence and retry the user request."
        ),
        _ => format!(
            "Native tool {name} could not complete its transport: {}. No result was established.",
            text(&error.to_string())
        ),
    }
}
