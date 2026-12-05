use super::*;
use crate::{
    encoding::bounded_json,
    sequence::crispr::design_export::{self, DesignKind, Document, ExportFormat, Exported},
};
use collagene_model::Molecule;
pub fn export_revision(
    source: &Molecule,
    target: &Molecule,
    request: &Request,
    format: ExportFormat,
) -> Result<String, Error> {
    bounded_json::hash(&(
        ENGINE_VERSION,
        "export",
        revision(source, target, request)?,
        format,
    ))
}
fn lines(report: &Report) -> Vec<String> {
    let mut lines = vec![
        STATEMENT.into(),
        format!("Source {}: {} nt, {:?}", report.source.revision, report.source.length, report.source.topology),
        format!("Independent target requirement {}: {} nt, {:?}", report.intended_target.revision, report.intended_target.length, report.intended_target.topology),
        format!("Declared H840A nick: stored {:?} strand, zero-based boundary {}, primer-bearing three-prime residue {}", report.nick.strand, report.nick.stored_boundary, report.nick.primer_three_prime_position),
        format!("Profile {} / {}; context {}", report.profile.pin.id, report.profile.pin.revision, report.context_revision),
        format!("Operator-chosen PBS {} nt; RTT {} nt; post-edit homology {} nt. These lengths are not empirical recommendations.", report.request.pbs_length, report.request.rtt_length, report.request.post_edit_homology),
        format!("Independent target matches literal edited stored axis: {}; source changes: {}", report.checks.intended_target_matches, report.checks.reference_changes),
        "RNA component intervals below are zero-based half-open on the stored 5-prime to 3-prime RNA. Source-call mappings and all typed assumptions are retained in the full JSON export.".into(),
    ];
    for component in &report.components {
        lines.push(format!(
            "{:?}: RNA {}..{}; {}",
            component.kind,
            component.start,
            component.end,
            &report.rna[component.start..component.end]
        ));
    }
    lines.push(format!("RNA 5-prime to 3-prime: {}", report.rna));
    lines.push(format!(
        "DNA encoding 5-prime to 3-prime: {}",
        report.dna_encoding
    ));
    lines.push("The DNA encoding is a sequence-design synthesis string, not a validated PCR primer, transcribed RNA or physical template stock.".into());
    lines.extend(
        report
            .profile
            .citations
            .iter()
            .map(|citation| format!("{}: {}. {}", citation.url, citation.locator, citation.scope)),
    );
    lines
}
#[cfg(not(target_arch = "wasm32"))]
fn from_report(report: &Report, format: ExportFormat, context: String) -> Result<Exported, Error> {
    report.validate_binding(&report.context_revision)?;
    design_export::render(
        Document {
            kind: DesignKind::PrimeGuide,
            evidence: report,
            report_revision: &report.report_revision,
            context_revision: &report.context_revision,
            source_revision: &report.source.revision,
            rna: &report.rna,
            dna_encoding: &report.dna_encoding,
            lines: lines(report),
        },
        format,
        context,
    )
}
#[cfg(not(target_arch = "wasm32"))]
pub fn export(
    source: &Molecule,
    target: &Molecule,
    request: &Request,
    format: ExportFormat,
) -> Result<Exported, Error> {
    let report = assess(source, target, request)?;
    from_report(
        &report,
        format,
        export_revision(source, target, request, format)?,
    )
}
impl Report {
    #[cfg(not(target_arch = "wasm32"))]
    pub fn export(
        &self,
        source: &Molecule,
        target: &Molecule,
        request: &Request,
        format: ExportFormat,
    ) -> Result<Exported, Error> {
        self.validate_request(source, target, request)?;
        from_report(
            self,
            format,
            export_revision(source, target, request, format)?,
        )
    }
}
