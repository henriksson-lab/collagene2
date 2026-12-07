//! Model choices come only from the host's discovered catalog.
use collagene_chat_protocol as wire;

/// A personal form's local IDs must never match a shared connection by accident.
pub(super) fn personal_catalog(mut catalog: wire::ModelCatalog) -> wire::ModelCatalog {
    catalog
        .connections
        .retain(|row| row.connection_id.starts_with("personal-"));
    for row in &mut catalog.connections {
        row.connection_id = row
            .connection_id
            .strip_prefix("personal-")
            .expect("filtered personal ID")
            .to_owned();
    }
    catalog
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn shared_and_personal_forms_cannot_alias_the_same_local_id() {
        let rows = [
            ("connection-1", "shared-model"),
            ("personal-connection-1", "personal-model"),
            ("chatgpt-account", "subscription-model"),
        ]
        .into_iter()
        .map(|(id, model)| wire::ConnectionModels {
            connection_id: id.into(),
            models: vec![model.into()],
            error: None,
        })
        .collect();
        let catalog = personal_catalog(wire::ModelCatalog { connections: rows });
        assert_eq!(catalog.connections.len(), 1);
        assert_eq!(catalog.connections[0].connection_id, "connection-1");
        assert_eq!(catalog.connections[0].models, vec!["personal-model"]);
    }
}

pub(super) fn choices(
    settings: &wire::Settings,
    catalog: &wire::ModelCatalog,
) -> Vec<(wire::ModelChoice, String)> {
    if !settings.enabled {
        return Vec::new();
    }
    settings
        .connections
        .iter()
        .filter(|connection| connection.enabled)
        .flat_map(|connection| {
            catalog
                .connections
                .iter()
                .find(|models| models.connection_id == connection.id && models.error.is_none())
                .into_iter()
                .flat_map(|models| &models.models)
                .map(|model| {
                    (
                        wire::ModelChoice {
                            connection_id: connection.id.clone(),
                            model: model.clone(),
                        },
                        format!("{} · {model}", connection.name),
                    )
                })
        })
        .collect()
}

pub(super) fn default_choice(
    settings: &wire::Settings,
    available: &[(wire::ModelChoice, String)],
) -> Option<wire::ModelChoice> {
    let preferred = settings
        .default_connection
        .as_ref()
        .and_then(|id| settings.connections.iter().find(|row| &row.id == id));
    preferred
        .and_then(|connection| {
            available.iter().find(|(choice, _)| {
                choice.connection_id == connection.id && choice.model == connection.default_model
            })
        })
        .or_else(|| {
            preferred.and_then(|connection| {
                available
                    .iter()
                    .find(|(choice, _)| choice.connection_id == connection.id)
            })
        })
        .or_else(|| available.first())
        .map(|(choice, _)| choice.clone())
}
