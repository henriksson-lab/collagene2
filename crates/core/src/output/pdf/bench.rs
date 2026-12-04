//! PDF rendering of the same native laboratory instructions used by HTML.
use super::{DocumentaryKind, Error, GREEN, INK, Layout, PdfReport, preflight};
use crate::output::bench_protocol::{
    BenchProtocol, fragment_rows, has_cycling, program_rows, reaction_rows, stage_instructions,
    topology,
};

pub(crate) fn export(document: &BenchProtocol<'_, '_>) -> Result<PdfReport, Error> {
    let checked = document.checked;
    let plan = checked.plan();
    let report = checked.report();
    let target = checked.target();
    preflight(plan, target)?;
    let mut layout = Layout::with_document_label(
        report.status,
        None,
        Some(DocumentaryKind::LaboratoryProtocol),
    )?;
    layout.paragraph_size(&plan.name, 21.0, GREEN)?;
    layout.paragraph(&format!(
        "{} | {} bp | {}",
        target.name,
        target.sequence.len(),
        topology(target.topology)
    ))?;
    if !document.issues.is_empty() {
        layout.heading("Before starting")?;
        for issue in &document.issues {
            layout.paragraph(issue)?;
        }
    }
    layout.heading("DNA")?;
    for name in document.starting_dna() {
        layout.paragraph(&name)?;
    }
    if !document.primers.is_empty() {
        layout.heading("Primers")?;
        let rows = document
            .primers
            .iter()
            .map(|(name, sequence)| {
                vec![name.clone(), sequence.clone(), sequence.len().to_string()]
            })
            .collect::<Vec<_>>();
        layout.table(
            &["Primer", "Sequence 5′→3′", "nt"],
            &rows,
            &[0.28, 0.62, 0.10],
        )?;
    }
    for (number, stage) in document.lab.stages.iter().enumerate() {
        layout.heading(&format!("{}. {}", number + 1, stage.title))?;
        if let Some(reason) = &stage.unsupported {
            layout.paragraph(reason)?;
        }
        for instruction in &stage.setup {
            layout.paragraph_compact(instruction)?;
        }
        if let Some(reaction) = &stage.reaction {
            layout.table(
                &["Reagent", "Volume", "Amount / final concentration"],
                &reaction_rows(reaction),
                &[0.44, 0.24, 0.32],
            )?;
        }
        if has_cycling(&stage.program) {
            layout.table(
                &["Cycles", "Temperature", "Time"],
                &program_rows(&stage.program),
                &[0.15, 0.50, 0.35],
            )?;
        }
        if !stage.bands.is_empty() {
            layout.table(
                &["Expected fragment", ""],
                &fragment_rows(stage),
                &[0.65, 0.35],
            )?;
        }
        for (index, instruction) in stage_instructions(stage).iter().enumerate() {
            layout.paragraph(&format!("{}. {instruction}", index + 1))?;
        }
    }
    if !document.alternatives.is_empty() {
        layout.heading("Intended and alternative products")?;
        layout.table(
            &["Product", "Length", "Topology", "Notes"],
            &document.alternatives,
            &[0.34, 0.16, 0.16, 0.34],
        )?;
    }
    for (name, sequence) in &document.sequence_files {
        layout.text_attachment(name.clone(), sequence.clone())?;
    }
    if !document.sequence_files.is_empty() {
        layout.paragraph("Product sequences are attached as FASTA files.")?;
    }
    if !document.references.is_empty() {
        layout.heading("Protocols")?;
        for reference in &document.references {
            layout.paragraph_size(
                &format!("{}\n{}", reference.label(), reference.url),
                9.0,
                INK,
            )?;
        }
    }
    let (bytes, pages, warnings) = layout.finish(&plan.name)?;
    Ok(PdfReport {
        bytes,
        pages,
        warnings,
        status: report.status,
        plan_revision: report.plan_revision.clone(),
        target_revision: report.target_revision.clone(),
        engine_version: report.engine_version.clone(),
    })
}
