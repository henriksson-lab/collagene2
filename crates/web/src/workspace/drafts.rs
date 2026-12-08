//! Typed editor drafts publish their state and retained asset as one admitted change.
#[cfg(test)]
use super::admission::AdmittedFrame;
use crate::{
    assembly::draft::model::Draft as AssemblyDraft, primers::primer_pair_model::PairDraft,
};
use collagene_core::documents::workspace::{Workspace, WorkspaceAttachment};

pub(crate) trait Model: Clone + Default + PartialEq + Send + Sync + 'static {
    const KIND: &'static str;
    fn encode(&self) -> Result<Vec<u8>, String>;
    fn validate_sources(&self, frame: &Workspace) -> Result<(), String>;
    fn same_sources(&self, _other: &Self) -> bool {
        false
    }
}
impl Model for AssemblyDraft {
    const KIND: &'static str = crate::assembly::draft::model::ATTACHMENT_KIND;
    fn encode(&self) -> Result<Vec<u8>, String> {
        crate::assembly::draft::model::encode_raw(self)
    }
    fn validate_sources(&self, frame: &Workspace) -> Result<(), String> {
        for captured in crate::assembly::draft::assembly_alternatives::all_captures(self) {
            let binding = &captured.source.binding;
            let source = retained_source(frame, binding)?;
            if source.revision() != captured.molecule.revision() {
                return Err("Assembly draft source differs from its retained event.".into());
            }
        }
        Ok(())
    }
}
impl Model for PairDraft {
    fn same_sources(&self, other: &Self) -> bool {
        self.forward.anchor == other.forward.anchor && self.reverse.anchor == other.reverse.anchor
    }
    const KIND: &'static str = crate::primers::primer_pair_storage::ATTACHMENT_KIND;
    fn encode(&self) -> Result<Vec<u8>, String> {
        crate::primers::primer_pair_storage::encode(self)
    }
    fn validate_sources(&self, frame: &Workspace) -> Result<(), String> {
        let bytes = self.encode()?;
        crate::primers::primer_pair_storage::decode(&bytes, |binding| {
            retained_source(frame, binding).cloned()
        })
        .map(|_| ())
    }
}
fn retained_source<'a>(
    frame: &'a Workspace,
    binding: &collagene_core::material::lineage::EventBinding,
) -> Result<&'a collagene_model::Molecule, String> {
    if !frame
        .documents
        .iter()
        .any(|doc| doc.id == binding.document_id)
        || !frame.history.iter().any(|event| {
            event.id == binding.event_id
                && event.document_id == binding.document_id
                && event.revision == binding.revision
        })
    {
        return Err("Draft source event is not retained in this workspace.".into());
    }
    frame
        .revisions
        .get(&binding.revision)
        .ok_or_else(|| "Draft source revision is unavailable.".into())
}
pub(crate) fn asset<T: Model>(value: &T) -> Result<Option<WorkspaceAttachment>, String> {
    let encoded = value.encode()?;
    Ok((value != &T::default()).then(|| WorkspaceAttachment {
        kind: T::KIND.into(),
        name: "Editable draft".into(),
        media_type: "application/json".into(),
        bytes: encoded,
    }))
}
/// Native tests enter the same owner from a newly admitted complete frame.
#[cfg(test)]
pub(crate) fn stage<T: Model>(frame: Workspace, value: &T) -> Result<Workspace, String> {
    let mut admitted = AdmittedFrame::new(frame)?;
    value.validate_sources(admitted.frame())?;
    admitted.replace_draft(T::KIND, asset(value)?)?;
    Ok(admitted.into_frame())
}

#[cfg(target_arch = "wasm32")]
use leptos::prelude::*;
#[cfg(target_arch = "wasm32")]
#[derive(Clone, Copy)]
struct Context {
    session: super::session::WorkspaceSession,
    message: RwSignal<String>,
}
#[cfg(target_arch = "wasm32")]
pub(crate) struct State<T: Model> {
    value: RwSignal<T>,
    context: StoredValue<Option<Context>>,
    checked_sources: StoredValue<Option<u64>>,
}
#[cfg(target_arch = "wasm32")]
impl<T: Model> Clone for State<T> {
    fn clone(&self) -> Self {
        *self
    }
}
#[cfg(target_arch = "wasm32")]
impl<T: Model> Copy for State<T> {}
#[cfg(target_arch = "wasm32")]
impl<T: Model> State<T> {
    pub(crate) fn new() -> Self {
        Self {
            value: RwSignal::new(T::default()),
            context: StoredValue::new(None),
            checked_sources: StoredValue::new(None),
        }
    }
    pub(crate) fn configure(
        self,
        session: super::session::WorkspaceSession,
        message: RwSignal<String>,
    ) {
        self.context.set_value(Some(Context { session, message }));
    }
    pub(crate) fn get(self) -> T {
        self.value.get()
    }
    pub(crate) fn get_untracked(self) -> T {
        self.value.get_untracked()
    }
    pub(crate) fn with<R>(self, read: impl FnOnce(&T) -> R) -> R {
        self.value.with(read)
    }
    pub(crate) fn with_untracked<R>(self, read: impl FnOnce(&T) -> R) -> R {
        self.value.with_untracked(read)
    }
    pub(crate) fn try_with_untracked<R>(self, read: impl FnOnce(&T) -> R) -> Option<R> {
        self.value.try_with_untracked(read)
    }
    pub(crate) fn replace(self, value: T) -> Result<(), String> {
        let context = self
            .context
            .get_value()
            .ok_or("Draft workspace is not ready.")?;
        if context.session.workspace_restoring.get_untracked() {
            return Err("Wait for workspace restoration.".into());
        }
        let checked = self.value.with_untracked(|previous| {
            value
                .same_sources(previous)
                .then(|| self.checked_sources.get_value())
                .flatten()
        });
        let generation = context
            .session
            .replace_draft(value, checked, |value| self.value.set(value))?;
        self.checked_sources.set_value(Some(generation));
        Ok(())
    }
    /// A caller must handle rejection before advancing any follow-up action.
    pub(crate) fn edit(self, change: impl FnOnce(&mut T)) -> Result<(), String> {
        let mut next = self.get_untracked();
        change(&mut next);
        let result = self.replace(next);
        if let Err(error) = &result {
            if let Some(context) = self.context.get_value() {
                context.message.set(error.clone());
            }
        }
        result
    }
    pub(crate) fn input(
        self,
        event: &web_sys::Event,
        accepted: impl ToString,
        change: impl FnOnce(&mut T),
    ) {
        crate::workspace::form::control_result(self.edit(change), || {
            crate::workspace::form::restore_control(event, accepted)
        });
    }
    /// Called only by restoration of an already admitted complete frame.
    pub(crate) fn restore(self, value: T) {
        self.checked_sources.set_value(None);
        self.value.set(value);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        assembly::draft::model::CapturedSource, primers::primer_pair_model::SelectionSeed,
        sources::identity::SourceInfo,
    };
    use collagene_core::{
        documents::{
            workflow_session,
            workspace::{load_workspace, save_workspace},
        },
        material::lineage::EventBinding,
    };
    use collagene_model::{Molecule, Topology};
    use std::sync::Arc;

    fn frame(length: usize) -> Workspace {
        Workspace::from_documents(
            "Draft admission",
            vec![Molecule::dna("Source", &"A".repeat(length), Topology::Circular).unwrap()],
            0,
        )
        .unwrap()
    }
    fn source(frame: &Workspace) -> CapturedSource {
        let doc = &frame.documents[0];
        let molecule = frame.head(&doc.id).unwrap().clone();
        CapturedSource {
            source: SourceInfo {
                binding: EventBinding {
                    document_id: doc.id.clone(),
                    event_id: doc.head_event.clone().unwrap(),
                    revision: doc.head.clone(),
                },
                name: molecule.name.clone(),
                length: molecule.sequence.len(),
                alphabet: molecule.sequence.alphabet(),
                topology: molecule.topology,
            },
            molecule,
        }
    }
    fn assembly(frame: &Workspace) -> AssemblyDraft {
        let captured = source(frame);
        let length = captured.source.length;
        let mut draft = AssemblyDraft::default();
        draft.slots[0].captured = Some(Arc::new(captured));
        draft.slots[0].selector =
            collagene_core::cloning::assembly::intent::Selector::ReferenceRange {
                start: 0,
                end: length,
                reverse: false,
            };
        draft.sync_rows();
        draft
    }
    fn pair(frame: &Workspace) -> PairDraft {
        let source = source(frame);
        let mut pair = PairDraft::default();
        pair.forward = SelectionSeed::capture(&source.molecule, &source.source.binding, 0, 20)
            .unwrap()
            .oligo("Selected forward", false, "")
            .unwrap();
        pair
    }

    #[test]
    fn admitted_drafts_round_trip_and_clear_without_removing_each_others_sources() {
        let mut frame = frame(40);
        let session = workflow_session::Session::default();
        session.store(&mut frame.attachments).unwrap();
        let assembly = assembly(&frame);
        let pair = pair(&frame);
        let frame = stage(stage(frame, &assembly).unwrap(), &pair).unwrap();
        let restored = load_workspace(&save_workspace(&frame).unwrap()).unwrap();
        let saved_assembly = restored
            .attachments
            .values()
            .find(|asset| asset.kind == AssemblyDraft::KIND)
            .unwrap();
        assert!(crate::assembly::draft::model::decode(&saved_assembly.bytes).unwrap() == assembly);
        let saved_pair = restored
            .attachments
            .values()
            .find(|asset| asset.kind == PairDraft::KIND)
            .unwrap();
        assert_eq!(
            crate::primers::primer_pair_storage::decode(&saved_pair.bytes, |binding| {
                retained_source(&restored, binding).cloned()
            })
            .unwrap(),
            pair
        );
        // Clear either editor: the other draft and its exact historical source survive.
        for clear_pair in [true, false] {
            let cleared = if clear_pair {
                stage(restored.clone(), &PairDraft::default())
            } else {
                stage(restored.clone(), &AssemblyDraft::default())
            }
            .unwrap();
            let removed = if clear_pair {
                PairDraft::KIND
            } else {
                AssemblyDraft::KIND
            };
            let retained = if clear_pair {
                AssemblyDraft::KIND
            } else {
                PairDraft::KIND
            };
            assert!(
                !cleared
                    .attachments
                    .values()
                    .any(|asset| asset.kind == removed)
            );
            assert!(
                cleared
                    .attachments
                    .values()
                    .any(|asset| asset.kind == retained)
            );
            assert!(retained_source(&cleared, &source(&restored).source.binding).is_ok());
            assert_eq!(
                serde_json::to_value(
                    workflow_session::Session::from_attachments(&cleared.attachments).unwrap()
                )
                .unwrap(),
                serde_json::to_value(&session).unwrap()
            );
            load_workspace(&save_workspace(&cleared).unwrap()).unwrap();
        }
    }

    #[test]
    fn exact_event_ownership_is_required_for_both_drafts() {
        let frame = frame(40);
        let mut assembly = assembly(&frame);
        let mut pair = pair(&frame);
        Arc::make_mut(assembly.slots[0].captured.as_mut().unwrap())
            .source
            .binding
            .event_id = format!("event-{}", "f".repeat(64));
        pair.forward.anchor.as_mut().unwrap().source.event_id = format!("event-{}", "f".repeat(64));
        assert!(stage(frame.clone(), &assembly).is_err());
        assert!(stage(frame.clone(), &pair).is_err());
        assert!(frame.attachments.is_empty());
    }

    #[test]
    fn aggregate_capacity_rejects_draft_before_publishing_value_or_asset() {
        let mut current = frame(2 << 20);
        for byte in [b'b', b'c', b'd', b'e'] {
            let bytes = vec![byte; 31 << 20];
            current.attachments.insert(
                blake3::hash(&bytes).to_hex().to_string(),
                WorkspaceAttachment {
                    kind: "retained-note".into(),
                    name: "Retained source".into(),
                    media_type: "application/octet-stream".into(),
                    bytes,
                },
            );
        }
        super::super::admission::validate(&current).unwrap();
        let before = current.receipt_expanded_bytes().unwrap();
        let next = assembly(&current);
        // This valid per-editor draft adds another captured copy of the large
        // retained source, exceeding the complete frame's aggregate bound.
        next.encode().unwrap();
        let mut live = AssemblyDraft::default();
        let accepted = stage(current.clone(), &next);
        if let Ok(frame) = accepted.as_ref() {
            live = next;
            current.attachments = frame.attachments.clone();
        }
        assert!(accepted.is_err());
        assert!(live == AssemblyDraft::default());
        assert_eq!(current.attachments.len(), 4);
        assert_eq!(current.receipt_expanded_bytes().unwrap(), before);
    }
    #[test]
    fn incomplete_names_are_retained_without_relaxing_source_or_text_bounds() {
        let frame = frame(40);
        let mut value = assembly(&frame);
        value.name.clear();
        value.slots[0].label.clear();
        let accepted = stage(frame.clone(), &value).unwrap();
        let saved = accepted
            .attachments
            .values()
            .find(|asset| asset.kind == AssemblyDraft::KIND)
            .unwrap();
        let restored = crate::assembly::draft::model::decode(&saved.bytes).unwrap();
        assert!(restored.name.is_empty() && restored.slots[0].label.is_empty());
        value.name.push('\n');
        assert!(stage(frame, &value).is_err());
    }
}
