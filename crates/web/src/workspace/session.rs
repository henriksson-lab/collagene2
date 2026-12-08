use crate::platform::analysis;
use collagene_core::documents::transfer;
use collagene_core::protocol;
use collagene_model::Molecule;
use leptos::prelude::*;

pub(crate) type OpenDocument = collagene_core::documents::history::DocumentHistory;
use super::admission::{MAX_WORKSPACE_BYTES, Mutation, document_bytes};
pub(crate) fn assembly_draft_kind(kind: &str) -> bool {
    kind == crate::assembly::draft::model::ATTACHMENT_KIND
}
pub(crate) fn current_event_binding(
    doc: &OpenDocument,
) -> collagene_core::material::lineage::EventBinding {
    let revision = doc.head_revision().to_owned();
    collagene_core::material::lineage::EventBinding {
        document_id: doc.id.clone(),
        event_id: doc.head_event().into(),
        revision,
    }
}
pub(crate) fn recombination_source_info(
    doc: &OpenDocument,
) -> crate::sources::identity::SourceInfo {
    crate::sources::identity::SourceInfo {
        binding: current_event_binding(doc),
        name: doc.molecule.name.clone(),
        length: doc.molecule.sequence.len(),
        alphabet: doc.molecule.sequence.alphabet(),
        topology: doc.molecule.topology,
    }
}

pub(crate) fn bound_primer_source<'a>(
    documents: &'a [OpenDocument],
    binding: &collagene_core::material::lineage::EventBinding,
) -> Result<&'a Molecule, String> {
    documents
        .iter()
        .find(|doc| current_event_binding(doc) == *binding)
        .map(|doc| &doc.molecule)
        .ok_or_else(|| {
            "The saved-primer document event changed; select its current revision.".into()
        })
}

pub(crate) type Attachments =
    std::collections::BTreeMap<String, collagene_core::documents::workspace::WorkspaceAttachment>;
pub(crate) fn open_histories(
    molecules: Vec<Molecule>,
    existing: &[OpenDocument],
) -> Result<Vec<OpenDocument>, String> {
    let mut ids = existing
        .iter()
        .map(|d| d.id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    let mut result = Vec::new();
    for molecule in molecules {
        let prefix = format!("document-{}", &molecule.revision()[..16]);
        let mut suffix = 1;
        let id = loop {
            let id = format!("{prefix}-{suffix}");
            if ids.insert(id.clone()) {
                break id;
            }
            suffix += 1;
        };
        result.push(OpenDocument::new(id, molecule).map_err(|e| e.to_string())?);
    }
    Ok(result)
}
pub(crate) struct RestoredWorkspace {
    pub(crate) workflow_session: collagene_core::documents::workflow_session::Session,
    pub(crate) name: String,
    pub(crate) documents: Vec<OpenDocument>,
    pub(crate) active: usize,
    pub(crate) candidate: Option<transfer::Candidate>,
    pub(crate) candidates: Vec<transfer::Candidate>,
    pub(crate) attachments: Attachments,
    pub(crate) oligos: Vec<std::sync::Arc<collagene_core::formats::oligos::OligoTable>>,
    pub(crate) libraries: Vec<crate::viewer::sequence::feature_tools::LibraryRevision>,
    pub(crate) alignments: Vec<crate::viewer::alignment::alignment_view::AlignmentRevision>,
    pub(crate) runs: Vec<collagene_core::material::lineage::RunSummary>,
    pub(crate) assemblies: Vec<collagene_core::review::contigs::history::AssemblySummary>,
    pub(crate) assembly_draft: crate::assembly::draft::model::Draft,
    pub(crate) pair_draft: crate::primers::primer_pair_model::PairDraft,
    pub(crate) hidden_products: std::collections::BTreeSet<String>,
}
impl RestoredWorkspace {
    pub(crate) fn from_frame(
        frame: &collagene_core::documents::workspace::Workspace,
    ) -> Result<RestoredWorkspace, String> {
        super::admission::validate(frame)?;
        crate::viewer::sequence::annotation_visibility::validate_workspace(frame)?;
        let documents = OpenDocument::restore_receipts(frame).map_err(|e| e.to_string())?;
        if documents
            .iter()
            .map(|d| document_bytes(&d.molecule))
            .sum::<usize>()
            > MAX_WORKSPACE_BYTES
        {
            return Err("Restored current documents exceed this web workspace's 64 MiB limit; the archive has not been changed.".into());
        }
        let active = documents
            .iter()
            .position(|d| d.id == frame.active_document)
            .ok_or("Active workspace document is unavailable")?;
        let mut oligos = vec![];
        for attachment in frame
            .attachments
            .values()
            .filter(|a| a.kind == collagene_core::formats::oligos::TABLE_KIND)
        {
            let table: collagene_core::formats::oligos::OligoTable =
                serde_json::from_slice(&attachment.bytes)
                    .map_err(|_| "Invalid oligo collection in workspace")?;
            table.validate_receipt().map_err(|e| e.to_string())?;
            oligos.push(std::sync::Arc::new(table));
        }
        let libraries = frame
            .attachments
            .values()
            .filter(|attachment| attachment.kind == "feature-library-v1")
            .map(|attachment| {
                collagene_core::sequence::annotations::library::load_library(&attachment.bytes)
                    .map(crate::viewer::sequence::feature_tools::LibraryRevision::new)
                    .map_err(|error| error.to_string())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let alignments = frame
            .attachments
            .values()
            .filter(|a| a.kind == crate::viewer::alignment::alignment_view::ATTACHMENT_KIND)
            .map(|a| {
                crate::viewer::alignment::alignment_view::AlignmentRevision::from_bytes(&a.bytes)
            })
            .collect::<Result<Vec<_>, _>>()?;
        if frame.attachments.values().any(|asset| {
            (asset.kind.starts_with("assembly-draft-v")
                && asset.kind != crate::assembly::draft::model::ATTACHMENT_KIND)
                || (asset.kind.starts_with("primer-pair-draft-v")
                    && asset.kind != crate::primers::primer_pair_storage::ATTACHMENT_KIND)
        }) {
            return Err("Workspace contains an unsupported internal draft format.".into());
        }
        let draft_assets = frame
            .attachments
            .values()
            .filter(|a| assembly_draft_kind(&a.kind))
            .collect::<Vec<_>>();
        if draft_assets.len() > 1 {
            return Err("Workspace contains multiple active assembly drafts.".into());
        }
        let assembly_draft = match draft_assets.first() {
            Some(asset) if asset.media_type == "application/json" => {
                crate::assembly::draft::model::decode(&asset.bytes)?
            }
            Some(_) => return Err("Assembly draft has the wrong media type.".into()),
            None => crate::assembly::draft::model::Draft::default(),
        };
        for captured in crate::assembly::draft::assembly_alternatives::all_captures(&assembly_draft)
        {
            let binding = &captured.source.binding;
            let source = documents
                .iter()
                .find(|d| d.id == binding.document_id)
                .ok_or("Assembly draft source document is not retained.")?;
            let exact = source
                .revision_molecule(&binding.event_id)
                .map_err(|e| e.to_string())?;
            if exact.revision() != binding.revision
                || exact.revision() != captured.molecule.revision()
            {
                return Err(
                    "Assembly draft source event differs from its retained snapshot.".into(),
                );
            }
        }
        let pair_assets = frame
            .attachments
            .values()
            .filter(|a| a.kind == crate::primers::primer_pair_storage::ATTACHMENT_KIND)
            .collect::<Vec<_>>();
        if pair_assets.len() > 1 {
            return Err("Workspace contains multiple active primer pair drafts.".into());
        }
        let pair_draft = match pair_assets.first() {
            Some(asset) if asset.media_type == "application/json" => {
                crate::primers::primer_pair_storage::decode(&asset.bytes, |binding| {
                    let source = documents
                        .iter()
                        .find(|d| d.id == binding.document_id)
                        .ok_or("Primer pair draft source document is not retained.")?;
                    source
                        .revision_molecule(&binding.event_id)
                        .map_err(|e| e.to_string())
                })?
            }
            Some(_) => return Err("Primer pair draft has the wrong media type.".into()),
            None => crate::primers::primer_pair_model::PairDraft::default(),
        };
        Ok(RestoredWorkspace {
            workflow_session:
                collagene_core::documents::workflow_session::Session::from_attachments(
                    &frame.attachments,
                )?,
            hidden_products: collagene_core::material::outputs::load_hidden(frame)
                .map_err(|e| e.to_string())?,
            assembly_draft,
            pair_draft,
            runs: collagene_core::material::lineage::list_run_receipts(frame)
                .map_err(|e| e.to_string())?,
            assemblies: collagene_core::review::contigs::history::list_receipts(frame)
                .map_err(|e| e.to_string())?,
            name: frame.name.clone(),
            documents,
            active,
            candidate: frame
                .active_candidate
                .as_ref()
                .and_then(|id| frame.candidates.iter().find(|c| &c.plan_revision == id))
                .cloned(),
            candidates: frame.candidates.clone(),
            attachments: frame.attachments.clone(),
            oligos,
            libraries,
            alignments,
        })
    }
}
pub(crate) async fn encode_workspace(
    frame: collagene_core::documents::workspace::Workspace,
    id: u32,
) -> Result<Vec<u8>, String> {
    let revision = frame
        .head(&frame.active_document)
        .map_err(|e| e.to_string())?
        .revision();
    match analysis::analyze(protocol::request::Request {
        id,
        revision: revision.clone(),
        job: protocol::schema::AnalysisJob::SaveWorkspace { workspace: frame },
    })
    .await?
    {
        protocol::response::Response {
            id: returned,
            revision: bound,
            result: protocol::schema::AnalysisResult::WorkspaceSaved(bytes),
        } if returned == id && bound == revision => Ok(bytes),
        protocol::response::Response {
            result: protocol::schema::AnalysisResult::Error(error),
            ..
        } => Err(error),
        _ => Err("Unexpected workspace-save response".into()),
    }
}
pub(crate) async fn decode_workspace(
    bytes: Vec<u8>,
    id: u32,
) -> Result<collagene_core::documents::workspace::Workspace, String> {
    let revision = blake3::hash(&bytes).to_hex().to_string();
    match analysis::analyze(protocol::request::Request {
        id,
        revision: revision.clone(),
        job: protocol::schema::AnalysisJob::LoadWorkspace { bytes },
    })
    .await?
    {
        protocol::response::Response {
            id: returned,
            revision: bound,
            result: protocol::schema::AnalysisResult::WorkspaceLoaded(frame),
        } if returned == id && bound == revision => Ok(frame),
        protocol::response::Response {
            result: protocol::schema::AnalysisResult::Error(error),
            ..
        } => Err(error),
        _ => Err("Unexpected workspace-load response".into()),
    }
}

#[derive(Clone, Copy)]
pub(crate) struct WorkspaceSession {
    pub(crate) documents: RwSignal<Vec<OpenDocument>>,
    pub(crate) active: RwSignal<usize>,
    pub(crate) workspace_restoring: RwSignal<bool>,
    pub(crate) workspace_epoch: RwSignal<u64>,
    pub(crate) workspace_name: RwSignal<String>,
    pub(crate) attachments: RwSignal<Attachments>,
    draft_admission: StoredValue<super::admission::DraftAdmission>,
    snapshot_generation: StoredValue<Option<Memo<u64>>>,
    live_snapshot: StoredValue<
        Option<Callback<(), Result<collagene_core::documents::workspace::Workspace, String>>>,
    >,
    pub(crate) imports: crate::io::imports::owner::ImportOwner,
}
impl WorkspaceSession {
    pub(crate) fn new(molecule: Molecule) -> Self {
        let epoch = RwSignal::new(0u64);
        let restoring = RwSignal::new(true);
        Self {
            documents: RwSignal::new(vec![
                OpenDocument::new("document-demo", molecule).expect("valid demonstration history"),
            ]),
            active: RwSignal::new(0usize),
            workspace_restoring: restoring,
            workspace_epoch: epoch,
            workspace_name: RwSignal::new("Collagene workspace".to_string()),
            attachments: RwSignal::new(Attachments::new()),
            live_snapshot: StoredValue::new(None),
            draft_admission: StoredValue::new(super::admission::DraftAdmission::default()),
            snapshot_generation: StoredValue::new(None),
            imports: crate::io::imports::owner::ImportOwner::new(epoch, restoring),
        }
    }
    /// Freeze one retained DNA event for a workflow gesture. No active-tab
    /// activation is required when the explorer names a different document.
    pub(crate) fn workflow_capture_document(
        &self,
        id: &str,
        range: Option<(usize, usize)>,
    ) -> Result<crate::workflow::view::Capture, String> {
        if self.workspace_restoring.get_untracked() {
            return Err("Workspace is busy".into());
        }
        self.documents.with_untracked(|documents| {
            let document = documents
                .iter()
                .find(|document| document.id == id)
                .ok_or("Document is unavailable")?;
            if document.molecule.sequence.alphabet() != collagene_model::Alphabet::Dna {
                return Err("Choose a DNA document.".into());
            }
            let length = document.molecule.sequence.len();
            if range.is_some_and(|(start, end)| {
                start >= end
                    || start >= length
                    || end - start > length
                    || end > length
                        && document.molecule.topology != collagene_model::Topology::Circular
            }) {
                return Err("Choose one continuous sequence range.".into());
            }
            let binding = current_event_binding(document);
            if document.molecule.revision() != binding.revision {
                return Err("The document event changed; select its current revision.".into());
            }
            Ok(crate::workflow::view::Capture {
                molecule: document.molecule.clone(),
                document: binding.document_id,
                event: binding.event_id,
                range,
            })
        })
    }
    pub(crate) fn workflow_capture_active(
        &self,
        range: Option<(usize, usize)>,
    ) -> Result<crate::workflow::view::Capture, String> {
        let id = self
            .documents
            .with_untracked(|documents| {
                documents
                    .get(self.active.get_untracked())
                    .map(|document| document.id.clone())
            })
            .ok_or("No active document")?;
        self.workflow_capture_document(&id, range)
    }
    /// Advance identity before installing any state from a replacement frame.
    pub(crate) fn begin_replacement(&self) {
        self.workspace_epoch
            .update(|epoch| *epoch = epoch.wrapping_add(1));
    }
    /// The frame has already passed RestoredWorkspace's full bounded validation.
    pub(crate) fn install_documents(
        &self,
        name: String,
        documents: Vec<OpenDocument>,
        active: usize,
        attachments: Attachments,
    ) {
        self.documents.set(documents);
        self.active.set(active);
        self.workspace_name.set(name);
        self.attachments.set(attachments);
    }
    pub(crate) fn snapshot(
        documents: &[OpenDocument],
        active: usize,
        current: Option<&transfer::Candidate>,
        candidates: &[transfer::Candidate],
        attachments: &Attachments,
        name: &str,
    ) -> Result<collagene_core::documents::workspace::Workspace, String> {
        use collagene_core::documents::workspace::Workspace;
        let active_document = documents
            .get(active)
            .ok_or("No active workspace document")?
            .id
            .clone();
        let mut frame = Workspace {
            name: name.into(),
            active_document,
            documents: vec![],
            revisions: std::collections::BTreeMap::new(),
            history: vec![],
            candidates: vec![],
            active_candidate: current.map(|c| c.plan_revision.clone()),
            attachments: attachments.clone(),
        };
        for doc in documents {
            doc.contribute(&mut frame).map_err(|e| e.to_string())?;
        }
        for candidate in candidates.iter().chain(current) {
            if frame
                .candidates
                .iter()
                .any(|c| c.plan_revision == candidate.plan_revision)
            {
                continue;
            }
            for input in &candidate.plan.inputs {
                frame
                    .revisions
                    .entry(input.revision.clone())
                    .or_insert_with(|| input.molecule.clone());
            }
            frame.candidates.push(candidate.clone());
        }
        Ok(frame)
    }
    pub(crate) fn configure_snapshot(
        &self,
        snapshot: Callback<(), Result<collagene_core::documents::workspace::Workspace, String>>,
        generation: Memo<u64>,
    ) {
        self.live_snapshot.set_value(Some(snapshot));
        self.snapshot_generation.set_value(Some(generation));
    }
    pub(crate) fn current_snapshot(
        &self,
    ) -> Result<collagene_core::documents::workspace::Workspace, String> {
        self.live_snapshot
            .get_value()
            .ok_or("Workspace context is not ready.")?
            .run(())
    }
    pub(crate) fn replace_draft<T: super::drafts::Model>(
        &self,
        value: T,
        checked_sources: Option<u64>,
        publish: impl FnOnce(T),
    ) -> Result<u64, String> {
        let observed = self
            .snapshot_generation
            .get_value()
            .ok_or("Workspace admission is not ready.")?;
        let generation = observed.get_untracked();
        let asset = super::drafts::asset(&value)?;
        let delta = self
            .draft_admission
            .try_update_value(|admission| {
                let admitted = admission.current(generation, || self.current_snapshot())?;
                if checked_sources != Some(generation) {
                    value.validate_sources(admitted.frame())?;
                }
                admitted.replace_draft(T::KIND, asset)
            })
            .ok_or("Workspace admission owner closed.")??;
        let mut accepted_generation = generation;
        batch(|| {
            publish(value);
            self.attachments.update(|assets| delta.apply(assets));
            accepted_generation = observed.get_untracked();
            self.draft_admission
                .update_value(|admission| admission.published(accepted_generation));
        });
        Ok(accepted_generation)
    }
    fn mutation(&self) -> Result<Mutation, String> {
        Ok(Mutation::new(self.current_snapshot()?))
    }
    pub(crate) fn admit_attachments(&self, attachments: &Attachments) -> Result<(), String> {
        let mut mutation = self.mutation()?;
        self.attachments
            .with_untracked(|before| mutation.attachments(before, attachments));
        mutation.finish().map(|_| ())
    }
    pub(crate) fn staged_snapshot(
        &self,
        documents: &[OpenDocument],
        active: usize,
        attachments: &Attachments,
    ) -> Result<collagene_core::documents::workspace::Workspace, String> {
        let mut mutation = self.mutation()?;
        mutation.documents(documents, active)?;
        self.attachments
            .with_untracked(|before| mutation.attachments(before, attachments));
        mutation.finish()
    }
    pub(crate) fn admit_documents(
        &self,
        documents: &[OpenDocument],
        active: usize,
        attachments: &Attachments,
    ) -> Result<(), String> {
        self.staged_snapshot(documents, active, attachments)
            .map(|_| ())
    }
    pub(crate) fn admit_document(&self, document: &OpenDocument) -> Result<(), String> {
        let mut mutation = self.mutation()?;
        mutation.replace(document)?;
        mutation.finish().map(|_| ())
    }
    pub(crate) fn add_documents(&self, molecules: Vec<Molecule>) -> Result<(), String> {
        self.install_import(molecules, Attachments::new())
    }
    fn install_import(&self, molecules: Vec<Molecule>, sources: Attachments) -> Result<(), String> {
        if self.workspace_restoring.get_untracked() {
            return Err("Workspace restoration is in progress; retry after it finishes.".into());
        }
        if molecules.is_empty() {
            return Ok(());
        }
        let additions = self
            .documents
            .with_untracked(|docs| open_histories(molecules, docs))?;
        let first = self.documents.with_untracked(Vec::len);
        let mut attachments = self.attachments.get_untracked();
        collagene_core::formats::original::source::merge(&mut attachments, sources)
            .map_err(|error| error.to_string())?;
        let mut mutation = self.mutation()?;
        mutation.append(&additions)?;
        self.attachments
            .with_untracked(|before| mutation.attachments(before, &attachments));
        mutation.finish()?;
        batch(|| {
            self.documents.update(|docs| docs.extend(additions));
            self.active.set(first);
            self.attachments.set(attachments);
        });
        Ok(())
    }

    pub(crate) fn original_sources_for(
        &self,
        molecule: &Molecule,
    ) -> Result<collagene_core::formats::original::source::Files, String> {
        self.attachments.with_untracked(|files| {
            collagene_core::formats::original::source::required(molecule, files)
                .map(|selected| {
                    selected
                        .into_iter()
                        .map(|(hash, file)| (hash.to_owned(), file.clone()))
                        .collect()
                })
                .map_err(|error| error.to_string())
        })
    }

    pub(crate) fn add_import(
        &self,
        report: collagene_core::formats::sequence::ImportReport,
    ) -> Result<(), String> {
        report
            .validate_bounds()
            .map_err(|error| error.to_string())?;
        self.install_import(report.molecules, report.sources)
    }

    pub(crate) fn export_context_guard(&self) -> Callback<(), Result<(), String>> {
        let Self {
            documents,
            active,
            workspace_restoring: restoring,
            workspace_epoch: epoch,
            ..
        } = *self;
        let opened_epoch = epoch.get_untracked();
        let pin = documents.with_untracked(|docs| {
            docs.get(active.get_untracked()).map(|d| {
                (
                    d.id.clone(),
                    d.head_event().to_string(),
                    d.molecule.revision(),
                )
            })
        });
        Callback::new(move |()| {
            if epoch.try_get_untracked() != Some(opened_epoch)
                || restoring.try_get_untracked().unwrap_or(true)
            {
                return Err(
                    "The workspace changed; reopen the export against its current source.".into(),
                );
            }
            let index = active
                .try_get_untracked()
                .ok_or("The export view closed.")?;
            let current = documents
                .try_with_untracked(|docs| {
                    docs.get(index).map(|d| {
                        (
                            d.id.clone(),
                            d.head_event().to_string(),
                            d.molecule.revision(),
                        )
                    })
                })
                .ok_or("The export view closed.")?;
            if current != pin {
                return Err(
                    "The source document/version changed; prepare the export again.".into(),
                );
            }
            Ok(())
        })
    }

    pub(crate) fn commit_document(
        &self,
        base: &str,
        actions: Vec<collagene_core::documents::reference_edit::Operation>,
    ) -> Result<(), String> {
        let Self {
            documents,
            active,
            workspace_restoring,
            ..
        } = *self;
        if workspace_restoring.get_untracked() {
            return Err("Workspace restoration is in progress; retry after it finishes.".into());
        }
        let index = active.get_untracked();
        let (mut staged, event) = documents.with_untracked(|docs| {
            let current = docs
                .get(index)
                .ok_or("The active document is unavailable.")?;
            if current.molecule.revision() != base {
                return Err("The active document changed while the editor was open. Reopen the editor against its current revision.".to_string());
            }
            Ok((current.clone(), current.head_event().to_string()))
        })?;
        // Native history executes exactly these actions on this staged source.
        // No partially edited document or event is published on any failure.
        staged
            .commit_receipt(actions, "Edited document")
            .map_err(|e| e.to_string())?;
        self.admit_document(&staged)?;
        let mut result = Ok(());
        documents.update(|docs| match docs.get(index) {
            Some(current)
                if current.head_event() == event && current.molecule.revision() == base =>
            {
                docs[index] = staged;
            }
            _ => {
                result =
                    Err("The document event changed before the edit could be published.".into())
            }
        });
        result
    }
}
