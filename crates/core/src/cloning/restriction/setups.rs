//! Named exact-event digest recipes with retained historical inspection evidence.
//! Capture and reopening never scan DNA or restore a fresh scientific assessment.
use crate::{
    cloning::restriction::{
        catalog::{CatalogSelection, catalog},
        conditions::{self, ConditionsReport, ReactionConditions},
        history as restriction_history,
        inspection::InspectionOptions,
    },
    documents::workspace::{self, Workspace, WorkspaceAttachment},
    material::{
        derivation::{self, SourceOrigin, digest::DigestPreview},
        lineage::EventBinding,
    },
};
use collagene_model::{Error, Molecule};
use serde::{Deserialize, Serialize};
use std::io::{self, Write};

pub const KIND: &str = "named-digest-setup-v4";
pub const SCHEMA_VERSION: u16 = 4;
pub const MAX_SAVED_BYTES: usize = workspace::MAX_ENTRY_BYTES;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub enum CleavageMode {
    /// The existing ideal-cleavage inspector does not assess methylation,
    /// supplier conditions, partial digestion, or experimental cleavage.
    AssumedCompleteMethylationUnassessed,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Recipe {
    pub source: EventBinding,
    /// Explicit reference interpretation or exact saved native material ancestry.
    pub origin: SourceOrigin,
    /// Exact catalog edition, content hash, canonical IDs and ordered geometry.
    pub selection: CatalogSelection,
    pub options: InspectionOptions,
    pub cleavage_mode: CleavageMode,
    /// Optional explicit supplier reaction setup, separate from ideal cleavage.
    pub conditions: Option<ReactionConditions>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Record {
    pub schema_version: u16,
    pub name: String,
    pub recipe: Recipe,
    /// Historical producer evidence only, including incomplete scans/products.
    pub report: DigestPreview,
    /// Retained documentary supplier evidence, never a complete-digest verdict.
    pub condition_report: Option<ConditionsReport>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Summary {
    pub attachment_hash: String,
    pub name: String,
    pub source: EventBinding,
    pub source_name: String,
    pub catalog_edition: String,
    pub batch_revision: String,
    pub scan_complete: bool,
    pub products_determined: bool,
}

fn bad(message: &str) -> Error {
    Error::Format(format!("digest setup: {message}"))
}
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
fn name_valid(name: &str) -> bool {
    !name.is_empty()
        && name == name.trim()
        && name.len() <= 256
        && !name.chars().any(char::is_control)
}
impl Recipe {
    /// Structural historical validation; does not establish installed catalog
    /// membership or grant a measured methylation/cleavage interpretation.
    pub fn validate(&self) -> Result<(), Error> {
        restriction_history::source_role(&self.source)?;
        self.origin.validate_shallow_for(&self.source)?;
        if let SourceOrigin::Saved(origin) = &self.origin {
            origin.validate_documentary()?;
        }
        self.selection.validate()?;
        if let Some(conditions) = &self.conditions {
            conditions.validate(&self.selection)?;
        }
        self.options.validate()
    }
    pub fn validate_for_workspace(&self, frame: &Workspace) -> Result<(), Error> {
        self.validate()?;
        resolve(frame, &self.source)?;
        if let SourceOrigin::Saved(origin) = &self.origin {
            origin.validate_workspace_receipt(frame, &self.source)?;
        }
        Ok(())
    }
    fn source_binding(&self, molecule: &Molecule) -> Result<String, Error> {
        self.validate()?;
        if molecule.revision() != self.source.revision {
            return Err(bad(
                "recipe source differs from the exact lane/event molecule",
            ));
        }
        restriction_history::source_role(&self.source)
    }
    /// Current compute binding: resolves the installed catalog without reconstructing material.
    pub fn inspection_revision(&self, molecule: &Molecule) -> Result<String, Error> {
        let role = self.source_binding(molecule)?;
        derivation::digest::digest_inspection_revision(
            &role,
            molecule,
            &self.origin,
            &self.selection,
            &self.options,
        )
    }
    /// Freshly reconstruct the declared source and digest its actual strand material.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn inspect(&self, molecule: &Molecule) -> Result<DigestPreview, Error> {
        let role = self.source_binding(molecule)?;
        derivation::digest::inspect_digest(
            &role,
            molecule,
            &self.origin,
            &self.selection,
            &self.options,
        )
    }
    /// The same declared compute identity, without requiring current catalog availability.
    /// Documentary validation never scans, replays material, or grants freshness.
    fn documentary_revision(&self, molecule: &Molecule) -> Result<String, Error> {
        let role = self.source_binding(molecule)?;
        derivation::digest::digest_inspection_context(
            &role,
            molecule,
            &self.origin,
            &self.selection,
            &self.options,
        )
    }
}

// Follow the established native attachment guards. There is no new digest-count
// or document-count cap below the workspace's own capacities.
fn workspace_guard(frame: &Workspace) -> Result<(), Error> {
    if frame.documents.len() > workspace::MAX_DOCUMENTS
        || frame.revisions.len() > workspace::MAX_REVISIONS
        || frame.history.len() > workspace::MAX_HISTORY_EVENTS
        || frame.candidates.len() > workspace::MAX_CANDIDATES
        || frame.attachments.len() > workspace::MAX_ATTACHMENTS
    {
        return Err(Error::TooLarge);
    }
    let mut bytes = 0usize;
    for size in frame
        .revisions
        .values()
        .map(|m| m.sequence.len())
        .chain(frame.attachments.values().map(|asset| asset.bytes.len()))
    {
        if size > workspace::MAX_ENTRY_BYTES {
            return Err(Error::TooLarge);
        }
        bytes = bytes
            .checked_add(size)
            .filter(|n| *n <= workspace::MAX_EXPANDED_BYTES)
            .ok_or(Error::TooLarge)?;
    }
    for molecule in frame.revisions.values() {
        // Unrelated documents retain the workspace's native 100,000-feature
        // capacity; this attachment must not impose its source-analysis budget.
        molecule.validate()?;
    }
    for candidate in &frame.candidates {
        if candidate.plan.inputs.len() > 1000 || candidate.plan.steps.len() > 1000 {
            return Err(Error::TooLarge);
        }
        for input in &candidate.plan.inputs {
            input.molecule.validate()?;
        }
    }
    frame.validate_receipt()
}
fn resolve<'a>(frame: &'a Workspace, source: &EventBinding) -> Result<&'a Molecule, Error> {
    restriction_history::source_role(source)?;
    if !frame.documents.iter().any(|d| d.id == source.document_id) {
        return Err(bad("original source document is not retained"));
    }
    let event = frame
        .history
        .iter()
        .find(|event| event.id == source.event_id)
        .ok_or_else(|| bad("exact source event is not retained"))?;
    if event.document_id != source.document_id || event.revision != source.revision {
        return Err(bad("source document/event/revision mismatch"));
    }
    let molecule = frame
        .revisions
        .get(&source.revision)
        .ok_or_else(|| bad("original source revision is unavailable"))?;
    collagene_model::bounds::model_preflight(&[molecule])?;
    Ok(molecule)
}
fn historical_binding(frame: &Workspace, record: &Record) -> Result<(), Error> {
    if record.schema_version != SCHEMA_VERSION || !name_valid(&record.name) {
        return Err(bad("unsupported record version or invalid name"));
    }
    record.recipe.validate_for_workspace(frame)?;
    match (&record.recipe.conditions, &record.condition_report) {
        (Some(options), Some(report)) => report.validate_binding(
            &conditions::documentary_revision(&record.recipe.selection, options)?,
        )?,
        (None, None) => (),
        _ => return Err(bad("reaction setup and retained condition evidence differ")),
    }
    if matches!(&record.recipe.origin, SourceOrigin::Saved(_))
        && record.report.source_material.is_none()
    {
        return Err(bad(
            "saved material digest requires freshly replayed source material evidence",
        ));
    }
    let source = resolve(frame, &record.recipe.source)?;
    record
        .report
        .validate_binding(&record.recipe.documentary_revision(source)?)?;
    let inspection = &record.report.inspection;
    if record.report.selection != record.recipe.selection
        || inspection.options != record.recipe.options
        || inspection.source_revision != record.recipe.source.revision
        || inspection.source_role != restriction_history::source_role(&record.recipe.source)?
        || inspection.source_length != source.sequence.len()
        || inspection.topology != source.topology
    {
        return Err(bad("retained report differs from exact source/recipe"));
    }
    // Current internal report schemas are validated without installed catalog membership.
    // External documentary catalog pins remain inspectable; a new worker run must resolve the
    // exact catalog and apply current source/chemistry rules before any reuse.
    Ok(())
}
struct Limited(Vec<u8>);
impl Write for Limited {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if self.0.len().saturating_add(bytes.len()) > MAX_SAVED_BYTES {
            return Err(io::Error::other("digest setup byte limit"));
        }
        self.0.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Retain a privately computed catalog inspection under a name. The host checks
/// the live source/draft/epoch before installation; capture validates the current
/// scientific envelope without rerunning the scan. Only attachments are changed.
/// A native-created immutable attachment bound to the exact capture request.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CapturedSetup {
    pub request_revision: String,
    pub attachment_hash: String,
    pub attachment: WorkspaceAttachment,
}
impl CapturedSetup {
    /// Check bounded artifact integrity/correlation without replaying scientific
    /// evidence or loading the native enzyme catalogue in the browser.
    pub fn validate_receipt(&self, expected: &str) -> Result<(), Error> {
        if self.request_revision != expected
            || !digest(expected)
            || !digest(&self.attachment_hash)
            || self.attachment.kind != KIND
            || self.attachment.media_type != "application/json"
            || !name_valid(&self.attachment.name)
            || self.attachment.bytes.len() > MAX_SAVED_BYTES
            || blake3::hash(&self.attachment.bytes).to_hex().as_str() != self.attachment_hash
        {
            return Err(bad("native setup capture receipt changed"));
        }
        Ok(())
    }
}
struct CaptureIdentity {
    hash: blake3::Hasher,
    remaining: usize,
}
impl postcard::ser_flavors::Flavor for CaptureIdentity {
    type Output = String;
    fn try_push(&mut self, byte: u8) -> postcard::Result<()> {
        self.try_extend(&[byte])
    }
    fn try_extend(&mut self, bytes: &[u8]) -> postcard::Result<()> {
        self.remaining = self
            .remaining
            .checked_sub(bytes.len())
            .ok_or(postcard::Error::SerializeBufferFull)?;
        self.hash.update(bytes);
        Ok(())
    }
    fn finalize(self) -> postcard::Result<String> {
        Ok(self.hash.finalize().to_hex().to_string())
    }
}
/// Exact binary request identity, streamed without a workspace/attachment copy.
/// Scientific admission remains in native `capture`; this is also safe for the
/// client to use when rejecting replies after any intervening workspace change.
pub fn capture_revision(
    frame: &Workspace,
    recipe: &Recipe,
    name: &str,
    report: &DigestPreview,
) -> Result<String, Error> {
    if !name_valid(name) {
        return Err(bad("invalid digest setup name"));
    }
    let mut hash = blake3::Hasher::new();
    hash.update(b"collagene-digest-setup-capture-1\0");
    postcard::serialize_with_flavor(
        &(frame, recipe, name, report),
        CaptureIdentity {
            hash,
            remaining: crate::protocol::envelope::MAX_WORKSPACE_MESSAGE_BYTES,
        },
    )
    .map_err(|_| Error::TooLarge)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn capture_native(
    frame: &Workspace,
    recipe: &Recipe,
    name: &str,
    report: &DigestPreview,
) -> Result<CapturedSetup, Error> {
    let request_revision = capture_revision(frame, recipe, name, report)?;
    let catalogue = super::catalog::builtin_catalog()?;
    let (staged, attachment_hash) = capture(&catalogue, frame, recipe, name, report)?;
    let attachment = staged
        .attachments
        .get(&attachment_hash)
        .cloned()
        .ok_or_else(|| bad("native capture omitted its attachment"))?;
    let receipt = CapturedSetup {
        request_revision,
        attachment_hash,
        attachment,
    };
    receipt.validate_receipt(&receipt.request_revision)?;
    Ok(receipt)
}
#[cfg(not(target_arch = "wasm32"))]
pub fn capture(
    catalog: &catalog::Catalog,
    frame: &Workspace,
    recipe: &Recipe,
    name: &str,
    report: &DigestPreview,
) -> Result<(Workspace, String), Error> {
    if !name_valid(name) {
        return Err(bad(
            "give the digest a trimmed 1–256 byte name without control characters",
        ));
    }
    frame.validate()?;
    if let SourceOrigin::Saved(origin) = &recipe.origin {
        origin.validate_for_workspace(frame, &recipe.source)?;
    }
    workspace_guard(frame)?;
    recipe.validate_for_workspace(frame)?;
    if matches!(&recipe.origin, SourceOrigin::Saved(_)) && report.source_material.is_none() {
        return Err(bad(
            "saved material digest requires freshly replayed source material evidence",
        ));
    }
    recipe.selection.validate_for(catalog)?;
    let molecule = resolve(frame, &recipe.source)?;
    report.validate_binding(&recipe.inspection_revision(molecule)?)?;
    if report.selection != recipe.selection || report.inspection.options != recipe.options {
        return Err(bad(
            "current digest report differs from the declared recipe",
        ));
    }
    let condition_report = recipe
        .conditions
        .as_ref()
        .map(|options| conditions::assess(catalog, &recipe.selection, options))
        .transpose()?;
    #[derive(Serialize)]
    struct Borrowed<'a> {
        schema_version: u16,
        name: &'a str,
        recipe: &'a Recipe,
        report: &'a DigestPreview,
        condition_report: &'a Option<ConditionsReport>,
    }
    let mut encoded = Limited(Vec::new());
    serde_json::to_writer(
        &mut encoded,
        &Borrowed {
            schema_version: SCHEMA_VERSION,
            name,
            recipe,
            report,
            condition_report: &condition_report,
        },
    )
    .map_err(|_| Error::TooLarge)?;
    let hash = blake3::hash(&encoded.0).to_hex().to_string();
    if let Some(existing) = frame.attachments.get(&hash) {
        if existing.kind != KIND
            || existing.media_type != "application/json"
            || existing.name != name
            || existing.bytes != encoded.0
        {
            return Err(bad("same attachment bytes have inconsistent type/name"));
        }
        return Ok((frame.clone(), hash));
    }
    if frame.attachments.len() == workspace::MAX_ATTACHMENTS {
        return Err(Error::TooLarge);
    }
    let mut staged = frame.clone();
    staged.attachments.insert(
        hash.clone(),
        WorkspaceAttachment {
            kind: KIND.into(),
            name: name.into(),
            media_type: "application/json".into(),
            bytes: encoded.0,
        },
    );
    staged.validate_receipt()?;
    Ok((staged, hash))
}
fn load_guarded(frame: &Workspace, hash: &str) -> Result<Record, Error> {
    if !digest(hash) {
        return Err(bad("invalid setup attachment identity"));
    }
    let asset = frame
        .attachments
        .get(hash)
        .ok_or_else(|| bad("saved digest setup is unavailable"))?;
    if asset.kind != KIND
        || asset.media_type != "application/json"
        || asset.bytes.len() > MAX_SAVED_BYTES
        || blake3::hash(&asset.bytes).to_hex().as_str() != hash
    {
        return Err(bad("invalid setup attachment kind, bytes or size"));
    }
    let record: Record = serde_json::from_slice(&asset.bytes).map_err(|e| bad(&e.to_string()))?;
    historical_binding(frame, &record)?;
    if asset.name != record.name {
        return Err(bad("attachment name differs from recorded setup name"));
    }
    Ok(record)
}
/// Nonrecursive current-format validation for the workspace persistence boundary.
/// This never calls Workspace::validate, scans a source, or replays material.
pub fn validate_workspace_records(frame: &Workspace) -> Result<(), Error> {
    for (hash, asset) in &frame.attachments {
        if asset.kind.starts_with("named-digest-setup-") {
            if asset.kind != KIND {
                return Err(bad("unsupported named digest setup version"));
            }
            load_guarded(frame, hash)?;
        }
    }
    Ok(())
}
/// Historical evidence only. Neither opening nor listing establishes freshness,
/// catalog availability, reaction conditions, or current digest validity.
pub fn load(frame: &Workspace, hash: &str) -> Result<Record, Error> {
    workspace_guard(frame)?;
    load_guarded(frame, hash)
}
pub fn list(frame: &Workspace) -> Result<Vec<Summary>, Error> {
    workspace_guard(frame)?;
    let mut summaries = Vec::new();
    for (hash, asset) in &frame.attachments {
        if asset.kind != KIND {
            if asset.kind.starts_with("named-digest-setup-") {
                return Err(bad("unsupported named digest setup version"));
            }
            continue;
        }
        let record = load_guarded(frame, hash)?;
        summaries.push(Summary {
            attachment_hash: hash.clone(),
            name: record.name,
            source_name: resolve(frame, &record.recipe.source)?.name.clone(),
            source: record.recipe.source,
            catalog_edition: record.recipe.selection.catalog_edition,
            batch_revision: record.report.context_revision,
            scan_complete: record.report.inspection.scan_complete,
            products_determined: record.report.inspection.products_determined,
        });
    }
    Ok(summaries)
}
/// Delete only the exact validated setup attachment. No source, document head,
/// operation event or unrelated attachment is removed.
pub fn delete(frame: &Workspace, hash: &str) -> Result<Workspace, Error> {
    workspace_guard(frame)?;
    load_guarded(frame, hash)?;
    let mut staged = frame.clone();
    staged.attachments.remove(hash);
    staged.validate_receipt()?;
    Ok(staged)
}
/// Full recipe for a future fresh predicted-gel bridge. This is deliberately not
/// gel::Preparation::Digest: that names-only path loses catalog geometry/options.
/// A consumer must resolve this exact event/catalog and recompute before making
/// current gel predictions; retained fragment evidence alone cannot do that.
pub fn gel_recipe(frame: &Workspace, hash: &str) -> Result<Recipe, Error> {
    Ok(load(frame, hash)?.recipe)
}
