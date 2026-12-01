use crate::assembly::{
    draft::model::Draft,
    library::{
        assembly_batch_projection as projection, assembly_library_topology::effective_edits,
    },
    primer_design::overlap_options::model::Form,
};
use collagene_core::{
    cloning::assembly::library_history::Impact,
    documents::workspace::Workspace,
    material::lineage::workspace_receipt_fingerprint,
    planning::combinatorial::{batch::RowRequest, primer_proposals as native},
    verification::evidence::Status,
};
use serde::Serialize;
use std::{collections::BTreeSet, io::Write, sync::Arc};

pub(crate) fn row_id(row: &RowRequest) -> &str {
    match row {
        RowRequest::Ready(row) => &row.id,
        RowRequest::DraftError { id, .. } => id,
    }
}
fn identity(value: &impl Serialize) -> Result<String, String> {
    struct Hash {
        digest: blake3::Hasher,
        bytes: usize,
    }
    impl Write for Hash {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.bytes = self
                .bytes
                .checked_add(bytes.len())
                .filter(|n| *n <= (64 << 20) + 65536)
                .ok_or_else(|| std::io::Error::other("primer application identity bound"))?;
            self.digest.update(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut hash = Hash {
        digest: blake3::Hasher::new(),
        bytes: 0,
    };
    serde_json::to_writer(&mut hash, value).map_err(|error| error.to_string())?;
    Ok(hash.digest.finalize().to_hex().to_string())
}
pub(crate) struct Capture {
    pub before: Arc<Draft>,
    pub request: Arc<native::Request>,
    pub context: String,
    pub projection: String,
    pub fingerprint: String,
    pub epoch: u64,
    pub form: Form,
}
impl Capture {
    pub fn new(
        before: Draft,
        frame: &Workspace,
        epoch: u64,
        form: Form,
        selected: &BTreeSet<String>,
    ) -> Result<Self, String> {
        before.validate()?;
        if selected.is_empty() || selected.len() > 256 {
            return Err("Select at least one construct (at most 256).".into());
        }
        let mut projected = projection::project(&before)?;
        if selected
            .iter()
            .any(|id| !projected.request.rows.iter().any(|row| row_id(row) == id))
        {
            return Err("A selected construct is no longer in the library.".into());
        }
        projected
            .request
            .rows
            .retain(|row| selected.contains(row_id(row)));
        let request = native::Request {
            matrix: projected.request,
            options: form.native()?,
            limits: native::Limits::default(),
        };
        let context = native::revision(frame, &request).map_err(|error| error.to_string())?;
        let fingerprint =
            workspace_receipt_fingerprint(frame).map_err(|error| error.to_string())?;
        Ok(Self {
            before: Arc::new(before),
            request: Arc::new(request),
            context,
            projection: projected.revision,
            fingerprint,
            epoch,
            form,
        })
    }
    pub fn current(&self, draft: &Draft, epoch: u64, form: &Form) -> Result<(), String> {
        if epoch != self.epoch
            || form != &self.form
            || projection::declaration_revision(draft)? != self.projection
        {
            return Err("The library, sources or primer options changed; propose again.".into());
        }
        Ok(())
    }
    pub fn workspace_current(&self, frame: &Workspace) -> Result<(), String> {
        if workspace_receipt_fingerprint(frame).map_err(|error| error.to_string())?
            != self.fingerprint
        {
            return Err("Workspace changed after the primer proposal.".into());
        }
        Ok(())
    }
}
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Choice {
    Unchosen,
    Skip,
    Accept { acknowledge_incomplete: bool },
}
pub(crate) fn decisions(
    rows: &[native::Row],
    choices: &[Choice],
) -> Result<Vec<native::Decision>, String> {
    if rows.len() != choices.len() {
        return Err("Review every selected construct before applying.".into());
    }
    rows.iter()
        .zip(choices)
        .map(|(row, choice)| {
            let action = match choice {
                Choice::Unchosen => return Err("Choose Accept or Skip for every construct.".into()),
                Choice::Skip => native::Action::Skip,
                Choice::Accept {
                    acknowledge_incomplete,
                } => {
                    if row.state != native::State::Proposed || row.status == Some(Status::Invalid) {
                        return Err("This construct has no applicable primer proposal.".into());
                    }
                    if row.status == Some(Status::Incomplete) && !*acknowledge_incomplete {
                        return Err(
                            "Acknowledge the incomplete diagnostic for this construct or skip it."
                                .into(),
                        );
                    }
                    native::Action::Accept {
                        acknowledge_incomplete: *acknowledge_incomplete,
                    }
                }
            };
            Ok(native::Decision {
                construct_id: row.construct_id.clone(),
                row_revision: row.row_revision.clone(),
                action,
            })
        })
        .collect()
}
pub(crate) struct Proposal {
    before: Arc<Draft>,
    after: Draft,
    revision: String,
    impacts: Vec<Impact>,
}
impl Proposal {
    pub fn from_applied(
        capture: &Capture,
        current: &Draft,
        applied: &native::Applied,
    ) -> Result<Self, String> {
        if current != capture.before.as_ref() {
            return Err("Raw working library changed before application.".into());
        }
        applied
            .validate_request(&capture.request, &capture.context)
            .map_err(|error| error.to_string())?;
        let library = current
            .alternatives
            .as_ref()
            .ok_or("Source library is unavailable.")?;
        let mut after = current.clone();
        let mut impacts = Vec::new();
        for (request, decision) in applied.matrix.rows.iter().zip(&applied.decisions) {
            if matches!(decision.action, native::Action::Skip) {
                continue;
            }
            let RowRequest::Ready(typed) = request else {
                return Err("A draft-error construct cannot accept primers.".into());
            };
            let original = library
                .rows
                .iter()
                .find(|row| row.id == typed.id)
                .ok_or("Construct identity changed.")?;
            let roles = library.roles(original)?;
            let effective = effective_edits(current, original);
            let overrides = &typed
                .overrides
                .as_ref()
                .ok_or("Prepared overrides are missing.")?
                .preparations;
            if overrides.len() != roles.len() {
                return Err("Prepared source count changed.".into());
            }
            let target = after
                .alternatives
                .as_mut()
                .unwrap()
                .rows
                .iter_mut()
                .find(|row| row.id == typed.id)
                .unwrap();
            for ((bin, role), prepared) in library.bins.iter().zip(&roles).zip(overrides) {
                if prepared.bin_id != bin.id {
                    return Err("Prepared bin order changed.".into());
                }
                let index = library
                    .bins
                    .iter()
                    .position(|value| value.id == bin.id)
                    .unwrap();
                let edited = effective.edits.iter().any(|edit| edit.role == role.role)
                    || effective
                        .substitutions
                        .iter()
                        .any(|edit| edit.role == role.role);
                let preparation = prepared
                    .preparation
                    .as_ref()
                    .ok_or("Proposed PCR preparation missing.")?;
                target.edits.methods.rows[index]
                    .apply_overlap_primer_preparation(preparation, edited)?;
                if original.id == library.active_row {
                    after.methods.rows[index]
                        .apply_overlap_primer_preparation(preparation, edited)?;
                }
            }
            impacts.push(Impact {
                construct_id: original.id.clone(),
                name: effective.name.into(),
                primer_review_bins: library.bins.iter().map(|bin| bin.id.clone()).collect(),
                removed_preparation_bins: vec![],
                retained_internal_edits: effective.edits.len() + effective.substitutions.len(),
                recovered_internal_edits: 0,
                retained_junctions: effective.junctions.len(),
                recovered_junctions: 0,
                new_junctions: vec![],
                overlap_text_changed: false,
                role_order_changed: false,
                candidate_cleared: false,
                construct_removed: false,
                construct_added: false,
            });
        }
        if impacts.is_empty() {
            return Err("Accept at least one proposed construct before applying.".into());
        }
        after.validate()?;
        if after.alternatives.as_ref().unwrap().bins != library.bins {
            return Err("Shared source choices changed during primer application.".into());
        }
        let mut check = projection::project(&after)?.request;
        let selected = capture
            .request
            .matrix
            .rows
            .iter()
            .map(row_id)
            .collect::<BTreeSet<_>>();
        check.rows.retain(|row| selected.contains(row_id(row)));
        if identity(&check)? != identity(&applied.matrix)? {
            return Err("Raw primer fields do not reproduce the exact native application.".into());
        }
        let revision = identity(&(
            "library-primer-application-1",
            &capture.context,
            &applied.request_revision,
            current,
            &after,
        ))?;
        Ok(Self {
            before: capture.before.clone(),
            after,
            revision,
            impacts,
        })
    }
    pub fn revision(&self) -> &str {
        &self.revision
    }
    pub fn apply(&self, current: &Draft) -> Result<Draft, String> {
        if current != self.before.as_ref() {
            return Err("The exact reviewed raw library changed.".into());
        }
        Ok(self.after.clone())
    }
    pub fn before(&self) -> &Draft {
        &self.before
    }
    pub fn impacts(&self) -> &[Impact] {
        &self.impacts
    }
}
