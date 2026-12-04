//! Reviewed migration publication through the existing selected-document capture
//! and atomic library tree operation. No file path grants filesystem authority.
use crate::library::{library_client::Client, library_documents};
use collagene_core::formats::migration::Applied;
use collagene_library_protocol as wire;
use leptos::prelude::*;
use std::collections::BTreeSet;

pub(super) async fn publish(
    applied: &Applied,
    client: Client,
    parent: Option<wire::FolderId>,
    epoch: u64,
    guard: Callback<(), Result<(), String>>,
    alive: std::rc::Rc<std::cell::Cell<bool>>,
) -> Result<Vec<crate::library::library_bindings::Binding>, String> {
    if applied.receipt.imported.is_empty() {
        return Err("Select records to import into the library.".into());
    }
    let context = client
        .context()
        .ok_or("Open the library before importing into folders.")?;
    let login = client.publication_epoch();
    let check = || -> Result<(), String> {
        if !alive.get() {
            return Err("The import review closed.".into());
        }
        guard.run(())?;
        if client.context().as_ref() != Some(&context) || client.publication_epoch() != login {
            return Err("The library connection changed. Review the import again.".into());
        }
        Ok(())
    };
    check()?;
    let response = client
        .request(wire::Request::Browse {
            parent: parent.clone(),
            page: wire::PageRequest {
                limit: 1,
                ..Default::default()
            },
        })
        .await?;
    let generation = match response.outcome {
        wire::Outcome::Success(wire::Success::Browsed(page)) => page.catalog_generation,
        wire::Outcome::Failure(error) => return Err(error.message.as_str().into()),
        _ => return Err("Unexpected library folder response.".into()),
    };
    check()?;
    let captured = library_documents::capture_batch(
        applied.workspace.clone(),
        epoch,
        &applied
            .receipt
            .imported
            .iter()
            .map(|record| record.document_id.clone())
            .collect::<Vec<_>>(),
        client.is_local(),
    )
    .await?;
    check()?;
    if captured.len() != applied.receipt.imported.len() {
        return Err("The library import preparation omitted a document.".into());
    }
    let mut documents = Vec::new();
    let mut locals = Vec::new();
    let mut names = BTreeSet::new();
    let mut total = 0usize;
    for (imported, captured) in applied.receipt.imported.iter().zip(captured) {
        check()?;
        total = total
            .checked_add(captured.payload.bytes.len())
            .filter(|n| *n <= wire::MAX_ARCHIVE_BYTES)
            .ok_or("The selected library import exceeds 64 MiB.")?;
        let original = if captured.local.name.trim().is_empty() {
            "Sequence"
        } else {
            captured.local.name.trim()
        };
        let base = original
            .chars()
            .map(|c| {
                if c.is_control() || matches!(c, '/' | '\\' | ':') {
                    '_'
                } else {
                    c
                }
            })
            .collect::<String>();
        let mut suffix = 1usize;
        let name = loop {
            let end = if suffix == 1 {
                String::new()
            } else {
                format!(" ({suffix})")
            };
            let mut prefix = base.clone();
            while wire::validate_name(&format!("{prefix}{end}")).is_err() {
                prefix.pop();
            }
            let candidate = format!("{prefix}{end}");
            if names.insert((imported.folder_path.clone(), candidate.to_lowercase())) {
                break wire::Name::new(candidate).map_err(|e| e.to_string())?;
            }
            suffix += 1;
        };
        documents.push(wire::TreeDocument {
            path: wire::Rows::new(
                imported
                    .folder_path
                    .iter()
                    .map(wire::Name::new)
                    .collect::<Result<Vec<_>, _>>()
                    .map_err(|e| e.to_string())?,
            )
            .map_err(|e| e.to_string())?,
            name,
            payload: captured.payload,
        });
        locals.push(captured.local);
    }
    let request = wire::Request::ImportTree {
        folder: parent,
        expected_catalog_generation: generation,
        documents: wire::Rows::new(documents).map_err(|e| e.to_string())?,
    };
    request.validate().map_err(|e| e.to_string())?;
    check()?;
    let response = client.request(request).await.map_err(|error| {
        format!(
            "Library import could not be confirmed: {error} Refresh the library before retrying."
        )
    })?;
    match response.outcome {
        wire::Outcome::Success(wire::Success::ImportedTree(tree)) => {
            if tree.documents.len() != locals.len() {
                return Err("The library import reply omitted a document.".into());
            }
            let remote = crate::library::library_bindings::Remote {
                server: client.remote_key(),
                lab: context.lab_id,
            };
            Ok(locals
                .into_iter()
                .zip(tree.documents.iter())
                .map(
                    |(local, document)| crate::library::library_bindings::Binding {
                        remote: remote.clone(),
                        local_document: local.id,
                        local_revision: local.revision,
                        local_head_event: local.head_event,
                        remote_document: document.id.clone(),
                        remote_revision: document.head.id.clone(),
                    },
                )
                .collect())
        }
        wire::Outcome::Failure(error) => Err(error.message.as_str().into()),
        _ => Err("Unexpected library import response.".into()),
    }
}
