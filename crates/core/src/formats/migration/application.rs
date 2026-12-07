use super::*;
use crate::{
    documents::{
        history::DocumentHistory,
        workspace::{Workspace, WorkspaceAttachment},
    },
    material::lineage,
};
use std::collections::{BTreeMap, BTreeSet};
impl Session {
    /// Stage an entire reviewed roster. Failure never mutates the caller frame.
    pub fn apply(
        &self,
        current: &Workspace,
        context: &str,
        decisions: &[Decision],
    ) -> Result<Applied, Error> {
        if context != self.context
            || lineage::workspace_fingerprint(current)? != self.workspace_pin
            || decisions.len() != self.rows.len()
        {
            return Err(bad("workspace or reviewed entry roster changed"));
        }
        bounded_json::preflight(&decisions, self.limits.max_report_bytes)?;
        let mut count = current.documents.len();
        let mut additions = Vec::new();
        for (index, (row, decision)) in self.rows.iter().zip(decisions).enumerate() {
            if decision.entry_id != row.id || decision.entry_revision != row.entry_revision {
                return Err(bad("entry review changed"));
            }
            if decision.action == Action::Import {
                if row.state != State::Ready {
                    return Err(bad("review the import options and records first"));
                }
                let report = self.reports[index]
                    .as_ref()
                    .ok_or_else(|| bad("private parser result is unavailable"))?;
                count = count
                    .checked_add(report.molecules.len())
                    .filter(|n| *n <= crate::documents::workspace::MAX_DOCUMENTS)
                    .ok_or(Error::TooLarge)?;
                additions.extend(report.molecules.iter());
            }
        }
        collagene_model::bounds::native_frame_preflight(
            current.revisions.values().chain(additions.iter().copied()),
            crate::documents::workspace::MAX_EXPANDED_BYTES,
        )?;
        // Include actual new source bytes before copying any attachment/frame.
        let mut attachment_hashes = current.attachments.keys().cloned().collect::<BTreeSet<_>>();
        let mut attachment_bytes = current.attachments.values().try_fold(0usize, |n, a| {
            n.checked_add(a.bytes.len()).ok_or(Error::TooLarge)
        })?;
        for (entry, decision) in self.entries.iter().zip(decisions) {
            if decision.action == Action::Import
                && attachment_hashes.insert(blake3::hash(&entry.bytes).to_hex().to_string())
            {
                attachment_bytes = attachment_bytes
                    .checked_add(entry.bytes.len())
                    .ok_or(Error::TooLarge)?;
            }
        }
        for (report, decision) in self.reports.iter().zip(decisions) {
            if decision.action == Action::Import {
                for (hash, file) in &report
                    .as_ref()
                    .ok_or_else(|| bad("missing parser report"))?
                    .sources
                {
                    if attachment_hashes.insert(hash.clone()) {
                        attachment_bytes = attachment_bytes
                            .checked_add(file.bytes.len())
                            .ok_or(Error::TooLarge)?;
                    }
                }
            }
        }
        if attachment_hashes.len() + 1 > crate::documents::workspace::MAX_ATTACHMENTS
            || attachment_bytes > crate::documents::workspace::MAX_EXPANDED_BYTES
        {
            return Err(Error::TooLarge);
        }
        let mut receipt = Receipt {
            engine: ENGINE.into(),
            context_revision: self.context.clone(),
            source_workspace_fingerprint: self.workspace_pin.clone(),
            rows: self.rows.clone(),
            decisions: decisions.to_vec(),
            imported: vec![],
            statement: STATEMENT.into(),
        };
        let mut expanded = current.expanded_bytes()?;
        let mut revisions = current.revisions.keys().cloned().collect::<BTreeSet<_>>();
        for molecule in &additions {
            if revisions.insert(molecule.revision()) {
                expanded = expanded
                    .checked_add(bounded_json::size(
                        molecule,
                        crate::documents::workspace::MAX_ENTRY_BYTES,
                    )?)
                    .ok_or(Error::TooLarge)?;
            }
        }
        let new_records = count - current.documents.len();
        if current
            .history
            .len()
            .checked_add(new_records)
            .is_none_or(|n| n > crate::documents::workspace::MAX_HISTORY_EVENTS)
            || revisions.len() > crate::documents::workspace::MAX_REVISIONS
        {
            return Err(Error::TooLarge);
        }
        let transition_bytes = bounded_json::size(
            &crate::documents::history::transition::Transition::IndependentReference,
            4096,
        )?;
        let old_attachment_bytes = current
            .attachments
            .values()
            .map(|a| a.bytes.len())
            .sum::<usize>();
        expanded = expanded
            .checked_add(
                new_records
                    .checked_mul(transition_bytes)
                    .ok_or(Error::TooLarge)?,
            )
            .and_then(|n| n.checked_add(attachment_bytes - old_attachment_bytes))
            .ok_or(Error::TooLarge)?;
        // Reserve the entire bounded receipt before new molecule/frame copies.
        if expanded
            .checked_add(self.limits.max_report_bytes)
            .is_none_or(|n| n > crate::documents::workspace::MAX_EXPANDED_BYTES)
        {
            return Err(Error::TooLarge);
        }
        // Build native roots with the canonical owner before cloning the frame.
        let mut ids = current
            .documents
            .iter()
            .map(|d| d.id.clone())
            .collect::<BTreeSet<_>>();
        let mut histories = Vec::new();
        let mut report_bytes = bounded_json::size(&receipt, self.limits.max_report_bytes)?;
        for (index, decision) in decisions.iter().enumerate() {
            if decision.action == Action::Skip {
                continue;
            }
            let row = &self.rows[index];
            let report = self.reports[index]
                .as_ref()
                .ok_or_else(|| bad("missing parser result"))?;
            for (ordinal, molecule) in report.molecules.iter().enumerate() {
                let id = format!(
                    "migration-{}-{}-{}",
                    &self.context[..16],
                    index + 1,
                    ordinal + 1
                );
                if !ids.insert(id.clone()) {
                    return Err(bad("this migration was already applied"));
                }
                let history = DocumentHistory::new(id.clone(), molecule.clone())?;
                let imported = ImportedRecord {
                    folder_path: model::folder_path(&row.relative_name, molecule)?,
                    foreign_identity: molecule
                        .metadata
                        .get("source:geneious:object_identity")
                        .cloned(),
                    foreign_references: Vec::new(),
                    entry_id: row.id.clone(),
                    ordinal,
                    document_id: id,
                    event_id: history.head_event().to_string(),
                    revision: molecule.revision(),
                };
                report_bytes = report_bytes
                    .checked_add(bounded_json::size(&imported, self.limits.max_report_bytes)?)
                    .and_then(|n| n.checked_add(1))
                    .filter(|n| *n <= self.limits.max_report_bytes)
                    .ok_or(Error::TooLarge)?;
                receipt.imported.push(imported);
                histories.push(history);
            }
        }
        // A foreign object can occur several times. Index all occurrences and
        // retain version-qualified candidates, never a guessed native parent.
        let mut objects = BTreeMap::<String, Vec<(Option<String>, String)>>::new();
        for history in &histories {
            if let Some(identity) = history
                .molecule
                .metadata
                .get("source:geneious:object_identity")
            {
                objects.entry(identity.clone()).or_default().push((
                    history
                        .molecule
                        .metadata
                        .get("source:geneious:object_revision")
                        .cloned(),
                    history.id.clone(),
                ));
            }
        }
        for (index, imported) in receipt.imported.iter_mut().enumerate() {
            let molecule = &histories[index].molecule;
            if let Some(encoded) = molecule.metadata.get("source:geneious:references") {
                for reference in model::source_references(encoded)? {
                    report_bytes = report_bytes
                        .checked_add(bounded_json::size(
                            &reference,
                            self.limits.max_report_bytes,
                        )?)
                        .and_then(|n| n.checked_add(128))
                        .filter(|n| *n <= self.limits.max_report_bytes)
                        .ok_or(Error::TooLarge)?;
                    let (identity, revision) = reference
                        .rsplit_once('@')
                        .filter(|(_, version)| {
                            !version.is_empty() && version.bytes().all(|b| b.is_ascii_digit())
                        })
                        .map(|(id, version)| (id, Some(version)))
                        .unwrap_or((&reference, None));
                    let mut targets = Vec::new();
                    if let Some(candidates) = objects.get(identity) {
                        for (version, id) in candidates {
                            if revision.is_some_and(|wanted| version.as_deref() != Some(wanted)) {
                                continue;
                            }
                            report_bytes = report_bytes
                                .checked_add(id.len() + 4)
                                .filter(|n| *n <= self.limits.max_report_bytes)
                                .ok_or(Error::TooLarge)?;
                            targets.push(id.clone());
                        }
                    }
                    imported.foreign_references.push(ForeignReference {
                        source_reference: reference,
                        targets,
                    });
                }
            }
        }
        receipt.validate()?;
        bounded_json::preflight(&receipt, self.limits.max_report_bytes)?;
        let bytes = serde_json::to_vec(&receipt).map_err(|_| Error::TooLarge)?;
        let receipt_hash = blake3::hash(&bytes).to_hex().to_string();
        let mut workspace = current.clone();
        for history in histories {
            history.contribute(&mut workspace)?;
        }
        for (report, decision) in self.reports.iter().zip(decisions) {
            if decision.action == Action::Import {
                crate::formats::original::source::merge(
                    &mut workspace.attachments,
                    report
                        .as_ref()
                        .ok_or_else(|| bad("missing parser report"))?
                        .sources
                        .clone(),
                )?;
            }
        }
        for (entry, decision) in self.entries.iter().zip(decisions) {
            if decision.action == Action::Import {
                let key = blake3::hash(&entry.bytes).to_hex().to_string();
                workspace
                    .attachments
                    .entry(key)
                    .or_insert_with(|| WorkspaceAttachment {
                        kind: "sequence-migration-source-v1".into(),
                        name: entry.relative_name.clone(),
                        media_type: "application/octet-stream".into(),
                        bytes: entry.bytes.clone(),
                    });
            }
        }
        workspace
            .attachments
            .entry(receipt_hash.clone())
            .or_insert(WorkspaceAttachment {
                kind: RECEIPT_KIND.into(),
                name: "Sequence import report".into(),
                media_type: "application/json".into(),
                bytes,
            });
        workspace.validate()?;
        Ok(Applied {
            workspace,
            receipt,
            receipt_hash,
        })
    }
}
