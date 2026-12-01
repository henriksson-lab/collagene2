use crate::{
    assembly::{
        draft::model::{self, CapturedSource, Draft},
        library::{
            assembly_saved_designs_commit as saved_commit, assembly_saved_designs_model as saved,
        },
    },
    cloning::preparation::cloning_methods_model::{Mode, OverlapPreparation},
    history::run_origin_model::PinnedOrigin,
    sources::identity::SourceInfo,
};
use collagene_core::{
    cloning::assembly::intent::Selector,
    documents::workspace::{Workspace, WorkspaceAttachment},
    material::lineage::{EventBinding, workspace_receipt_fingerprint},
    planning::combinatorial::resolve_event,
};
use collagene_model::{Alphabet, Topology};
use std::sync::Arc;

/// User choices, not a new persisted plan or scientific material declaration.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Preparation {
    WholeSavedMaterial,
    ExactPcr,
    CatalogDigest,
}
#[derive(Clone, PartialEq, Eq)]
pub(crate) struct Settings {
    pub recovery_name: String,
    pub next_name: String,
    pub method: Option<Mode>,
    pub preparation: Option<Preparation>,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            recovery_name: String::new(),
            next_name: "Next assembly".into(),
            method: None,
            preparation: None,
        }
    }
}
fn raw_revision(draft: &Draft) -> Result<String, String> {
    use std::io::Write;
    struct Hash {
        digest: blake3::Hasher,
        bytes: usize,
    }
    impl Write for Hash {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.bytes = self
                .bytes
                .checked_add(bytes.len())
                .filter(|size| *size <= 32 << 20)
                .ok_or_else(|| std::io::Error::other("continuation raw-draft bound"))?;
            self.digest.update(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    draft.validate()?;
    let mut hash = Hash {
        digest: blake3::Hasher::new(),
        bytes: 0,
    };
    serde_json::to_writer(&mut hash, draft).map_err(|error| error.to_string())?;
    Ok(hash.digest.finalize().to_hex().to_string())
}
/// One exact event and raw edit frame. Constructing this does not inspect/replay
/// native material, alter the draft, select an origin, or save anything.
pub(crate) struct Capture {
    before: Arc<Draft>,
    raw_revision: String,
    pub fingerprint: String,
    pub epoch: u64,
    pub source: Arc<CapturedSource>,
}
impl Capture {
    pub fn new(
        frame: &Workspace,
        before: Draft,
        event: &EventBinding,
        epoch: u64,
    ) -> Result<Self, String> {
        let fingerprint =
            workspace_receipt_fingerprint(frame).map_err(|error| error.to_string())?;
        let raw_revision = raw_revision(&before)?;
        let molecule = resolve_event(frame, event).map_err(|error| error.to_string())?;
        if molecule.sequence.alphabet() != Alphabet::Dna || molecule.sequence.is_empty() {
            return Err("Choose a saved DNA product with at least one base.".into());
        }
        collagene_model::bounds::model_preflight(&[molecule]).map_err(|error| error.to_string())?;
        let source = Arc::new(CapturedSource {
            source: SourceInfo {
                binding: event.clone(),
                name: molecule.name.clone(),
                length: molecule.sequence.len(),
                alphabet: molecule.sequence.alphabet(),
                topology: molecule.topology,
            },
            molecule: molecule.clone(),
        });
        Ok(Self {
            before: Arc::new(before),
            raw_revision,
            fingerprint,
            epoch,
            source,
        })
    }
    pub fn current(&self, frame: &Workspace, current: &Draft, epoch: u64) -> Result<(), String> {
        self.current_draft(current, epoch)?;
        if workspace_receipt_fingerprint(frame).map_err(|error| error.to_string())?
            != self.fingerprint
        {
            return Err(
                "The workspace changed; refresh this continuation and select its material again."
                    .into(),
            );
        }
        let actual =
            resolve_event(frame, &self.source.source.binding).map_err(|error| error.to_string())?;
        if actual != &self.source.molecule {
            return Err("The selected saved product differs from its retained event.".into());
        }
        Ok(())
    }
    pub fn current_draft(&self, current: &Draft, epoch: u64) -> Result<(), String> {
        if epoch != self.epoch || raw_revision(current)? != self.raw_revision {
            return Err("The working assembly changed; refresh before replacing it.".into());
        }
        Ok(())
    }
    /// The pin is supplied only after the existing material picker has completed
    /// fresh native inspection. No public Molecule is converted into a stock.
    pub fn prepare(
        self: &Arc<Self>,
        pin: PinnedOrigin,
        settings: Settings,
    ) -> Result<Prepared, String> {
        pin.validate_documentary()?;
        if pin.event() != &self.source.source.binding {
            return Err("The selected material belongs to another exact event.".into());
        }
        if settings.recovery_name.trim().is_empty()
            || settings.recovery_name.len() > 160
            || settings.recovery_name.chars().any(char::is_control)
        {
            return Err(
                "Name the current draft to preserve it before continuing (up to 160 bytes).".into(),
            );
        }
        if settings.next_name.trim().is_empty()
            || settings.next_name.len() > 256
            || settings.next_name.chars().any(char::is_control)
        {
            return Err("Enter a next-assembly name (up to 256 bytes).".into());
        }
        let method = settings.method.ok_or("Choose the next assembly method.")?;
        let preparation = settings
            .preparation
            .ok_or("Choose how to prepare this saved material.")?;
        if preparation == Preparation::WholeSavedMaterial
            && method != Mode::Recombination
            && self.source.molecule.topology == Topology::Circular
        {
            return Err("This saved product is circular. Choose an explicit PCR or digest preparation; no linearization is assumed.".into());
        }
        let mut next = Draft::default();
        next.name = settings.next_name.clone();
        next.methods.mode = method;
        if method == Mode::Recombination {
            next.methods.multisite = Some(crate::cloning::methods::multisite_form::Form::default());
        }
        next.slots[0].label = "Saved intermediate".into();
        next.slots[0].captured = Some(self.source.clone());
        next.slots[0].material_origin = Some(pin.clone());
        // This is independent full presentation-region intent, not a physical
        // linearization or a claim that ragged strands share these coordinates.
        next.slots[0].selector = Selector::ReferenceRange {
            start: 0,
            end: self.source.molecule.sequence.len(),
            reverse: false,
        };
        next.methods.rows[0].run_origin = Some(pin);
        next.methods.rows[0].preparation = match preparation {
            Preparation::WholeSavedMaterial if method == Mode::Recombination => {
                OverlapPreparation::WholeParent
            }
            Preparation::WholeSavedMaterial => OverlapPreparation::WholeLinear,
            Preparation::ExactPcr => OverlapPreparation::ExactPcr,
            Preparation::CatalogDigest => OverlapPreparation::CatalogDigest,
        };
        next.methods.rows[0].enzymes.clear();
        next.methods.rows[0].fragment.clear();
        // PCR sequences/digest enzymes are deliberately unfilled. Other slots
        // and the new intended target require the ordinary wizard's review.
        next.sync_rows();
        next.validate()?;
        Ok(Prepared {
            capture: self.clone(),
            settings,
            next,
        })
    }
}
pub(crate) struct Prepared {
    capture: Arc<Capture>,
    pub settings: Settings,
    next: Draft,
}
pub(crate) struct Staged {
    pub workspace: Workspace,
    pub recovery: saved::Entry,
}
impl Prepared {
    pub fn stage(&self, frame: &Workspace, current: &Draft, epoch: u64) -> Result<Staged, String> {
        self.capture.current(frame, current, epoch)?;
        // This existing owner saves arbitrary raw editable drafts, including
        // unfinished scientific text. No fabricated library/recovery id is used.
        let (mut workspace, recovery) =
            saved::save(frame, &self.settings.recovery_name, &self.capture.before)?;
        saved_commit::validate(frame, &workspace, frame)?;
        let bytes = model::encode_raw(&self.next)?;
        let hash = blake3::hash(&bytes).to_hex().to_string();
        if workspace
            .attachments
            .get(&hash)
            .is_some_and(|attachment| attachment.kind != model::ATTACHMENT_KIND)
        {
            return Err("The new draft hash collides with another attachment kind.".into());
        }
        // One current ordinary active draft; no alternate continuation encoding.
        workspace
            .attachments
            .retain(|_, attachment| attachment.kind != model::ATTACHMENT_KIND);
        workspace.attachments.insert(
            hash,
            WorkspaceAttachment {
                kind: model::ATTACHMENT_KIND.into(),
                name: self.next.name.clone(),
                media_type: "application/json".into(),
                bytes,
            },
        );
        workspace
            .validate_receipt()
            .map_err(|error| error.to_string())?;
        Ok(Staged {
            workspace,
            recovery,
        })
    }
}
