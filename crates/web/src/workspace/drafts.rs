//! Runtime draft attachments used by explicit exports and record capture.
use crate::workspace::session::{WorkspaceSession, assembly_draft_kind};
use leptos::prelude::*;

pub(crate) fn observe(
    session: WorkspaceSession,
    message: RwSignal<String>,
    workflow_session: Signal<collagene_core::documents::workflow_session::Session>,
    assembly_draft: RwSignal<crate::assembly::draft::model::Draft>,
    pair_draft: RwSignal<crate::primers::primer_pair_model::PairDraft>,
) {
    let WorkspaceSession {
        attachments,
        workspace_restoring,
        ..
    } = session;
    Effect::new(move |_| {
        let workflow_state = workflow_session.get();
        if workspace_restoring.get() {
            return;
        }
        let bytes = match workflow_state.encode() {
            Ok(bytes) => bytes,
            Err(error) => {
                message.set(error);
                return;
            }
        };
        let hash = blake3::hash(&bytes).to_hex().to_string();
        if attachments.with_untracked(|assets| {
            assets.get(&hash).is_some_and(|a| {
                a.kind == collagene_core::documents::workflow_session::ATTACHMENT_KIND
            })
        }) {
            return;
        }
        let result = attachments.try_update(|assets| workflow_state.store(assets));
        if let Some(Err(error)) = result {
            message.set(error);
        }
    });
    Effect::new(move |_| {
        let draft = assembly_draft.get();
        if workspace_restoring.get() {
            return;
        }
        match crate::assembly::draft::model::encode_raw(&draft) {
            Ok(bytes) => {
                let draft_kind = crate::assembly::draft::model::ATTACHMENT_KIND;
                let hash = blake3::hash(&bytes).to_hex().to_string();
                if attachments.with_untracked(|assets| {
                    assets.get(&hash).is_some_and(|a| a.kind == draft_kind)
                        && assets
                            .values()
                            .filter(|a| assembly_draft_kind(&a.kind))
                            .count()
                            == 1
                }) {
                    return;
                }
                attachments.update(|assets| {
                    assets.retain(|_, a| !assembly_draft_kind(&a.kind));
                    assets.insert(
                        hash,
                        collagene_core::documents::workspace::WorkspaceAttachment {
                            kind: draft_kind.into(),
                            name: "assembly-draft.json".into(),
                            media_type: "application/json".into(),
                            bytes,
                        },
                    );
                });
            }
            Err(error) => {
                message.set(format!("Assembly draft could not be saved: {error}"));
            }
        }
    });
    Effect::new(move |_| {
        let draft = pair_draft.get();
        if workspace_restoring.get() {
            return;
        }
        match crate::primers::primer_pair_storage::encode(&draft) {
            Ok(bytes) => {
                let kind = crate::primers::primer_pair_storage::ATTACHMENT_KIND;
                let hash = blake3::hash(&bytes).to_hex().to_string();
                if attachments
                    .with_untracked(|assets| assets.get(&hash).is_some_and(|a| a.kind == kind))
                {
                    return;
                }
                let is_default = draft == crate::primers::primer_pair_model::PairDraft::default();
                if is_default
                    && !attachments.with_untracked(|assets| assets.values().any(|a| a.kind == kind))
                {
                    return;
                }
                attachments.update(|assets| {
                    assets.retain(|_, a| a.kind != kind);
                    if !is_default {
                        assets.insert(
                            hash,
                            collagene_core::documents::workspace::WorkspaceAttachment {
                                kind: kind.into(),
                                name: "primer-pair-draft.json".into(),
                                media_type: "application/json".into(),
                                bytes,
                            },
                        );
                    }
                });
            }
            Err(error) => message.set(format!("Primer pair draft could not be saved: {error}")),
        }
    });
}
