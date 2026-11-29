//! Atomic documentary JSON plus native byte export; never molecule publication.
use super::*;
impl Session {
    pub(crate) fn scientific_export_artifacts(
        &self,
        report: String,
        report_filename: &'static str,
        bytes: Vec<u8>,
        mime: &'static str,
        filename: &'static str,
    ) -> Result<(String, String), ErrorData> {
        let report_id = blake3::hash(report.as_bytes()).to_hex().to_string();
        let export_id = blake3::hash(&bytes).to_hex().to_string();
        if report_id == export_id {
            if mime != "application/json" || filename != report_filename {
                return Err(bad(
                    "identical report/export bytes have inconsistent metadata",
                ));
            }
            let mut store = self.store.lock().unwrap();
            if let Some(existing) = store.artifacts.get(&report_id) {
                if !matches!(existing.data, ArtifactData::Text(_))
                    || existing.mime_type != "application/json"
                    || existing.encoding != "utf-8"
                    || existing.filename != report_filename
                {
                    return Err(bad(
                        "existing JSON artifact has different native export metadata",
                    ));
                }
            } else {
                if store.artifacts.len() >= MAX_ITEMS {
                    return Err(bad("artifact item limit; nothing published"));
                }
                store.reserve(report.len())?;
                store.artifacts.insert(
                    report_id.clone(),
                    Artifact {
                        data: ArtifactData::Text(report),
                        mime_type: "application/json",
                        encoding: "utf-8",
                        filename: report_filename,
                    },
                );
            }
            return Ok((report_id.clone(), report_id));
        }
        let mut store = self.store.lock().unwrap();
        let mut count = 0usize;
        let mut charge = 0usize;
        for (id, length, binary, expected_mime, expected_filename) in [
            (
                &report_id,
                report.len(),
                false,
                "application/json",
                report_filename,
            ),
            (&export_id, bytes.len(), true, mime, filename),
        ] {
            if let Some(existing) = store.artifacts.get(id) {
                if matches!(existing.data, ArtifactData::Binary(_)) != binary
                    || existing.mime_type != expected_mime
                    || existing.filename != expected_filename
                {
                    return Err(bad("artifact representation changed; nothing published"));
                }
            } else {
                count += 1;
                charge = charge
                    .checked_add(length)
                    .ok_or_else(|| bad("artifact accounting overflow"))?;
            }
        }
        if store.artifacts.len().saturating_add(count) > MAX_ITEMS {
            return Err(bad("artifact item limit; nothing published"));
        }
        store.reserve(charge)?;
        store
            .artifacts
            .entry(report_id.clone())
            .or_insert(Artifact {
                data: ArtifactData::Text(report),
                mime_type: "application/json",
                encoding: "utf-8",
                filename: report_filename,
            });
        store
            .artifacts
            .entry(export_id.clone())
            .or_insert(Artifact {
                data: ArtifactData::Binary(bytes),
                mime_type: mime,
                encoding: "base64",
                filename,
            });
        Ok((report_id, export_id))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn prime_evidence_and_export_reserve_together_before_any_publication() {
        let session = Session::default();
        session.store.lock().unwrap().used = MAX_STORE_BYTES - 1;
        assert!(
            session
                .scientific_export_artifacts(
                    "{}".into(),
                    "prime-guide.json",
                    b"RNA".to_vec(),
                    "text/plain",
                    "prime-guide-rna.fasta"
                )
                .is_err()
        );
        assert!(session.store.lock().unwrap().artifacts.is_empty());
        assert_eq!(session.store.lock().unwrap().used, MAX_STORE_BYTES - 1);
    }
    #[test]
    fn identical_native_json_export_uses_the_same_documentary_artifact() {
        let session = Session::default();
        let ids = session
            .scientific_export_artifacts(
                "{}".into(),
                "prime-guide.json",
                b"{}".to_vec(),
                "application/json",
                "prime-guide.json",
            )
            .unwrap();
        assert_eq!(ids.0, ids.1);
        assert_eq!(session.store.lock().unwrap().artifacts.len(), 1);
    }
    #[test]
    fn existing_json_metadata_mismatch_refuses_without_publishing_or_relabeling() {
        let session = Session::default();
        let id = session
            .text_artifact("{}".into(), "application/json", "other.json")
            .unwrap();
        let used = session.store.lock().unwrap().used;
        assert!(
            session
                .scientific_export_artifacts(
                    "{}".into(),
                    "prime-guide.json",
                    b"{}".to_vec(),
                    "application/json",
                    "prime-guide.json"
                )
                .is_err()
        );
        let store = session.store.lock().unwrap();
        assert_eq!(store.artifacts.len(), 1);
        assert_eq!(store.artifacts[&id].filename, "other.json");
        assert_eq!(store.used, used);
    }
}
