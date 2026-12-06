use super::queue::{Fingerprint, Scope};
use crate::library::{library_bindings::Binding, persistence::record::Captured};
use collagene_desktop_protocol as desktop;
use collagene_library_protocol as wire;
use collagene_library_sync as sync;
use leptos::prelude::*;
use serde::{Deserialize, Serialize};

#[derive(Clone, Serialize, Deserialize)]
pub(super) enum Prepared {
    Browser(wire::Blob<{ 64 << 20 }>),
    Desktop(wire::Blob<{ 64 << 20 }>),
}
pub(super) enum Reply {
    Committed(wire::Document),
    Rejected {
        message: String,
        already_exists: bool,
    },
}

pub(super) fn prepare(
    capture: Captured,
    binding: Option<Binding>,
    folder: Option<wire::FolderId>,
    scope: &Scope,
) -> Result<Prepared, String> {
    super::receipt::validate_local_payload(&capture.local, &capture.payload)?;
    if binding.as_ref().is_some_and(|binding| {
        binding.local_document != capture.local.id
            || binding.remote.server != scope.server
            || binding.remote.lab != scope.lab
    }) {
        return Err("Document save belongs to another library".into());
    }
    let name = wire::Name::new(capture.local.name).map_err(|error| error.to_string())?;
    if crate::platform::desktop_rpc::is_desktop() {
        let operation = if let Some(binding) = binding {
            wire::Request::SaveRevision {
                id: binding.remote_document,
                base_revision: binding.remote_revision,
                payload: capture.payload,
            }
        } else {
            wire::Request::ImportDocument {
                folder,
                name,
                payload: capture.payload,
            }
        };
        let request = crate::platform::desktop_rpc::request(desktop::Command::Library(operation))?;
        let bytes = desktop::encode_request(&request).map_err(|error| error.to_string())?;
        Ok(Prepared::Desktop(
            wire::Blob::new(bytes).map_err(|error| error.to_string())?,
        ))
    } else {
        let operation = if let Some(binding) = binding {
            sync::MutationOperation::SaveRevision {
                id: binding.remote_document,
                base_revision: binding.remote_revision,
                payload: capture.payload,
            }
        } else {
            sync::MutationOperation::ImportDocument {
                folder,
                name,
                payload: capture.payload,
            }
        };
        let random = crate::platform::desktop_rpc::new_operation_id()?;
        let id = sync::MutationId::new(format!("mut-{}", &random.as_str()[3..]))
            .map_err(|error| error.to_string())?;
        let request = sync::RequestEnvelope {
            request_id: 1,
            expected_lab: scope.lab.clone(),
            request: sync::Request::Apply {
                mutation: sync::Mutation { id, operation },
            },
        };
        let bytes = sync::encode_request(&request).map_err(|error| error.to_string())?;
        Ok(Prepared::Browser(
            wire::Blob::new(bytes).map_err(|error| error.to_string())?,
        ))
    }
}
pub(super) fn same(left: &Prepared, right: &Prepared) -> bool {
    match (left, right) {
        (Prepared::Browser(a), Prepared::Browser(b))
        | (Prepared::Desktop(a), Prepared::Desktop(b)) => a == b,
        _ => false,
    }
}
pub(super) fn encoded_len(prepared: &Prepared) -> usize {
    match prepared {
        Prepared::Browser(bytes) | Prepared::Desktop(bytes) => bytes.len(),
    }
}
pub(super) fn validate(
    prepared: &Prepared,
    scope: &Scope,
    local: &crate::library::persistence::record::LocalDocument,
) -> Result<Fingerprint, String> {
    match prepared {
        Prepared::Browser(bytes) => {
            let request =
                sync::decode_request(bytes.as_slice()).map_err(|error| error.to_string())?;
            if request.expected_lab != scope.lab {
                return Err("Queued save belongs to another lab".into());
            }
            match request.request {
                sync::Request::Apply {
                    mutation:
                        sync::Mutation {
                            operation:
                                sync::MutationOperation::ImportDocument { payload, .. }
                                | sync::MutationOperation::SaveRevision { payload, .. },
                            ..
                        },
                } => {
                    super::receipt::validate_local_payload(local, &payload)?;
                    Ok(Fingerprint::from(&payload))
                }
                _ => Err("Unsupported queued document mutation".into()),
            }
        }
        Prepared::Desktop(bytes) => {
            let request =
                desktop::decode_request(bytes.as_slice()).map_err(|error| error.to_string())?;
            match request.command {
                desktop::Command::Library(
                    wire::Request::ImportDocument { payload, .. }
                    | wire::Request::SaveRevision { payload, .. },
                ) => {
                    super::receipt::validate_local_payload(local, &payload)?;
                    Ok(Fingerprint::from(&payload))
                }
                _ => Err("Unsupported queued desktop mutation".into()),
            }
        }
    }
}
pub(super) async fn dispatch(
    prepared: &Prepared,
    scope: &Scope,
    guard: Callback<(), bool>,
) -> Result<Reply, String> {
    if !guard.run(()) {
        return Err("The account or library changed; save paused".into());
    }
    match prepared {
        Prepared::Browser(bytes) => {
            if crate::platform::desktop_rpc::is_desktop() {
                return Err("This save belongs to a browser library".into());
            }
            let request =
                sync::decode_request(bytes.as_slice()).map_err(|error| error.to_string())?;
            let session = crate::library::library_client::browser_session();
            if request.expected_lab != scope.lab
                || session
                    .context()
                    .is_none_or(|context| context.lab_id != scope.lab)
            {
                return Err("The library changed; save paused".into());
            }
            let controller =
                web_sys::AbortController::new().map_err(|_| "Cannot start document save")?;
            let result = session.sync_request(&request, &controller.signal()).await;
            controller.abort();
            if !guard.run(()) {
                return Err("The account or library changed; save paused".into());
            }
            match result?.outcome {
                sync::ResponseOutcome::Receipt(receipt) => match receipt.outcome {
                    sync::MutationOutcome::Applied(
                        sync::Applied::Imported(document) | sync::Applied::Saved { document, .. },
                    ) => Ok(Reply::Committed(document)),
                    sync::MutationOutcome::Rejected(rejection) => {
                        if rejection.code == sync::RejectionCode::Conflict {
                            if let (
                                sync::Request::Apply {
                                    mutation:
                                        sync::Mutation {
                                            operation:
                                                sync::MutationOperation::SaveRevision {
                                                    id,
                                                    payload,
                                                    ..
                                                },
                                            ..
                                        },
                                },
                                Some(sync::MutationConflict::Document { current }),
                            ) = (&request.request, &rejection.conflict)
                            {
                                if super::receipt::current_head_matches(id, payload, current) {
                                    return Ok(Reply::Committed(current.clone()));
                                }
                            }
                        }
                        Ok(Reply::Rejected {
                            already_exists: rejection.code == sync::RejectionCode::AlreadyExists,
                            message: rejection.message.into_string(),
                        })
                    }
                    _ => Err("Unexpected document-save receipt".into()),
                },
                sync::ResponseOutcome::Failure(failure) => Err(failure.message.into_string()),
                sync::ResponseOutcome::IntentMismatch { .. } => Ok(Reply::Rejected {
                    message: "The pending save identity does not match its stored receipt".into(),
                    already_exists: false,
                }),
                _ => Err("Document save did not return a receipt".into()),
            }
        }
        Prepared::Desktop(bytes) => {
            if !crate::platform::desktop_rpc::is_desktop() {
                return Err("This save belongs to the desktop library".into());
            }
            let request =
                desktop::decode_request(bytes.as_slice()).map_err(|error| error.to_string())?;
            let result = crate::platform::desktop_rpc::dispatch_guarded(&request, move || {
                if guard.run(()) {
                    Ok(())
                } else {
                    Err("The account or library changed; save paused".into())
                }
            })
            .await;
            if !guard.run(()) {
                return Err("The account or library changed; save paused".into());
            }
            match result? {
                desktop::Outcome::Success(desktop::Success::Library(
                    wire::Success::Imported(document) | wire::Success::Saved { document, .. },
                )) => Ok(Reply::Committed(document)),
                desktop::Outcome::Failure(desktop::Failure::Library(failure)) => {
                    if failure.code == wire::ErrorCode::Conflict {
                        if let (
                            desktop::Command::Library(wire::Request::SaveRevision {
                                id,
                                payload,
                                ..
                            }),
                            Some(wire::Conflict::Document { current }),
                        ) = (&request.command, &failure.conflict)
                        {
                            if super::receipt::current_head_matches(id, payload, current) {
                                return Ok(Reply::Committed(current.clone()));
                            }
                        }
                    }
                    Ok(Reply::Rejected {
                        already_exists: failure.code == wire::ErrorCode::AlreadyExists,
                        message: failure.message.into_string(),
                    })
                }
                desktop::Outcome::Failure(failure) => {
                    Err(crate::platform::desktop_rpc::failure(&failure))
                }
                _ => Err("Unexpected desktop document-save receipt".into()),
            }
        }
    }
}

/// A changed creation intent needs a fresh identity only after its old receipt
/// has durably rejected it. Never call this for transport uncertainty.
pub(super) fn rename_import(
    prepared: &Prepared,
    name: wire::Name,
) -> Result<Option<Prepared>, String> {
    match prepared {
        Prepared::Browser(bytes) => {
            let mut request =
                sync::decode_request(bytes.as_slice()).map_err(|error| error.to_string())?;
            let sync::Request::Apply { mutation } = &mut request.request else {
                return Ok(None);
            };
            let sync::MutationOperation::ImportDocument { name: old_name, .. } =
                &mut mutation.operation
            else {
                return Ok(None);
            };
            *old_name = name;
            let random = crate::platform::desktop_rpc::new_operation_id()?;
            mutation.id = sync::MutationId::new(format!("mut-{}", &random.as_str()[3..]))
                .map_err(|error| error.to_string())?;
            let bytes = sync::encode_request(&request).map_err(|error| error.to_string())?;
            Ok(Some(Prepared::Browser(
                wire::Blob::new(bytes).map_err(|error| error.to_string())?,
            )))
        }
        Prepared::Desktop(bytes) => {
            let mut request =
                desktop::decode_request(bytes.as_slice()).map_err(|error| error.to_string())?;
            let desktop::Command::Library(wire::Request::ImportDocument { name: old_name, .. }) =
                &mut request.command
            else {
                return Ok(None);
            };
            *old_name = name;
            let request = crate::platform::desktop_rpc::request(request.command)?;
            let bytes = desktop::encode_request(&request).map_err(|error| error.to_string())?;
            Ok(Some(Prepared::Desktop(
                wire::Blob::new(bytes).map_err(|error| error.to_string())?,
            )))
        }
    }
}
