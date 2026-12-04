//! PDF rendering of the same native laboratory instructions used by HTML.
use super::{DocumentaryKind, Error, GREEN, INK, Layout, PdfReport, preflight};
use crate::output::bench_protocol::{BenchProtocol, duration, reaction_rows, topology};

pub(crate) fn export(document: &BenchProtocol<'_, '_>) -> Result<PdfReport, Error> {
    let checked = document.checked;
    let plan = checked.plan();
    let report = checked.report();
    let target = checked.target();
    preflight(plan, target)?;
    let mut layout = Layout::with_document_label(
        report.status,
        Some("Laboratory protocol".into()),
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
    for (_, input) in checked.starting_materials() {
        layout.paragraph(&format!(
            "{} | {} bp",
            input.molecule.name,
            input.molecule.sequence.len()
        ))?;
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
    for stage in &document.lab.stages {
        layout.heading(&format!("{}. {}", stage.step_index + 1, stage.title))?;
        if let Some(reason) = &stage.unsupported {
            layout.paragraph(reason)?;
        }
        for instruction in &stage.setup {
            layout.paragraph(instruction)?;
        }
        if let Some(reaction) = &stage.reaction {
            layout.table(
                &["Reagent", "Volume", "Amount / final concentration"],
                &reaction_rows(reaction),
                &[0.44, 0.24, 0.32],
            )?;
        }
        for cycle in &stage.program {
            if cycle.repeat > 1 {
                layout.paragraph(&format!("{} cycles", cycle.repeat))?;
            }
            let rows = cycle
                .steps
                .iter()
                .map(|step| {
                    vec![
                        step.temperature.clone(),
                        duration(step.seconds_min, step.seconds_max),
                    ]
                })
                .collect::<Vec<_>>();
            layout.table(&["Temperature", "Time"], &rows, &[0.65, 0.35])?;
        }
        for (index, instruction) in stage.instructions.iter().enumerate() {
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
                &format!(
                    "{} ({})\n{}",
                    reference.title, reference.catalog_id, reference.url
                ),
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
