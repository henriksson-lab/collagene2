//! Checked protocol output owns fresh verification and immutable source bindings.
#[cfg(not(target_arch = "wasm32"))]
use super::engine::verify;
use super::evidence::{PhysicalProcessingEvidence, ReferenceStepEvidence, VerificationReport};
use crate::{
    chemistry,
    planning::plan::{DesignPlan, Operation, Source},
};
use collagene_model::{Alphabet, Error, Molecule};

/// Reconstructs the current plan before producing its human-readable protocol.
#[cfg(not(target_arch = "wasm32"))]
pub fn export_protocol_html(plan: &DesignPlan, target: &Molecule) -> String {
    CheckedProtocol::new(plan, target).html()
}

pub fn escape_html(value: &str) -> String {
    value
        .chars()
        .map(|c| match c {
            '&' => "&amp;".into(),
            '<' => "&lt;".into(),
            '>' => "&gt;".into(),
            '"' => "&quot;".into(),
            '\'' => "&#39;".into(),
            _ => c.to_string(),
        })
        .collect()
}

fn source_name(source: &Source, plan: &DesignPlan) -> String {
    match source {
        Source::Input(id) => {
            let mut matches = plan
                .inputs
                .iter()
                .enumerate()
                .filter(|(_, input)| input.id == *id);
            match (matches.next(), matches.next()) {
                (Some((index, input)), None) => {
                    format!("{} (source {})", input.molecule.name, index + 1)
                }
                _ => "saved source".into(),
            }
        }
        Source::Step(index) => index
            .checked_add(1)
            .map(|number| format!("product of step {number}"))
            .unwrap_or_else(|| "saved material".into()),
    }
}

// HTML script raw text must escape markup delimiters, not JSON quotes.
// This retains exact machine-readable evidence without a visible debug dump.
fn embedded_evidence(json: &str) -> String {
    format!(
        "<script type=\"application/json\" class=\"retained-evidence\">{}</script>",
        json.replace('&', "\\u0026")
            .replace('<', "\\u003c")
            .replace('>', "\\u003e")
    )
}

/// Resolve only a validated bound input or an actually reconstructed preceding
/// step. Invalid/forward/missing references must not invent ordered oligo bases.
pub(crate) fn protocol_oligo_sequence<'a>(
    plan: &'a DesignPlan,
    report: &'a VerificationReport,
    source: &Source,
    step_index: usize,
) -> Option<&'a str> {
    let molecule = match source {
        Source::Input(id) => {
            let mut matches = plan.inputs.iter().filter(|input| &input.id == id);
            let input = matches.next()?;
            if matches.next().is_some() || input.revision != input.molecule.revision() {
                return None;
            }
            &input.molecule
        }
        Source::Step(index) if *index < step_index => report.product(*index)?,
        Source::Step(_) => return None,
    };
    if molecule.sequence.alphabet() != Alphabet::Dna
        || molecule.sequence.len() > chemistry::MAX_ANNEAL_OLIGO_BASES
    {
        return None;
    }
    Some(molecule.sequence.as_str())
}

/// Native-generated documentary appendix. It cannot supply molecular status.
pub(crate) struct ProtocolAppendix {
    pub paragraphs: Vec<String>,
    pub tables: Vec<ProtocolTable>,
}
pub(crate) struct ProtocolTable {
    pub heading: String,
    pub columns: Vec<String>,
    pub rows: Vec<Vec<String>>,
}
impl ProtocolAppendix {
    pub(crate) fn validate(&self) -> Result<(), Error> {
        let mut bytes = 0usize;
        let mut rows = 0usize;
        if self.paragraphs.len() > 8192 || self.tables.len() > 128 {
            return Err(Error::TooLarge);
        }
        let mut charge = |text: &str| -> Result<(), Error> {
            bytes = bytes
                .checked_add(text.len())
                .filter(|n| *n <= 512 * 1024)
                .ok_or(Error::TooLarge)?;
            Ok(())
        };
        for p in &self.paragraphs {
            charge(p)?;
        }
        for table in &self.tables {
            rows = rows
                .checked_add(table.rows.len())
                .filter(|n| *n <= 8192)
                .ok_or(Error::TooLarge)?;
            if table.columns.is_empty()
                || table.columns.len() > 8
                || table.rows.iter().any(|r| r.len() != table.columns.len())
            {
                return Err(Error::Format("invalid protocol appendix table".into()));
            }
            charge(&table.heading)?;
            for cell in table.columns.iter().chain(table.rows.iter().flatten()) {
                charge(cell)?;
            }
        }
        Ok(())
    }
}
/// Fresh in-process protocol context. It cannot be deserialized or constructed
/// from an imported report; immutable borrows keep plan/target paired with this
/// exact native reconstruction while several output formats are rendered.
pub(crate) struct CheckedProtocol<'a> {
    plan: &'a DesignPlan,
    target: &'a Molecule,
    report: VerificationReport,
    appendix: Option<&'a ProtocolAppendix>,
}
#[cfg(not(target_arch = "wasm32"))]
impl<'a> CheckedProtocol<'a> {
    pub(crate) fn with_appendix(mut self, appendix: &'a ProtocolAppendix) -> Result<Self, Error> {
        appendix.validate()?;
        self.appendix = Some(appendix);
        Ok(self)
    }
    pub(crate) fn appendix(&self) -> Option<&ProtocolAppendix> {
        self.appendix
    }

    pub(crate) fn plan(&self) -> &'a DesignPlan {
        self.plan
    }
    pub(crate) fn target(&self) -> &'a Molecule {
        self.target
    }
    pub(crate) fn report(&self) -> &VerificationReport {
        &self.report
    }
    pub(crate) fn new(plan: &'a DesignPlan, target: &'a Molecule) -> Self {
        // Native verify owns the source/operation guards and independently rebuilds
        // the product. Invalid inputs produce fresh draft findings, never authority.
        CheckedProtocol {
            plan,
            target,
            report: verify(plan, target),
            appendix: None,
        }
    }
    pub(crate) fn html(&self) -> String {
        let plan = self.plan();
        let target = self.target();
        let report = self.report();
        let e = escape_html;
        let mut body = format!(
            "<h1>{}</h1><p><strong>{}</strong> · computed sequence checks; laboratory conditions require review.</p><p>Target: {} · {} bases · {:?}</p><h2>Starting materials</h2><ul>",
            e(&plan.name),
            report.status.label(),
            e(&target.name),
            target.sequence.len(),
            target.topology
        );
        for (index, input) in plan.inputs.iter().enumerate() {
            body.push_str(&format!(
                "<li>Source {}: <strong>{}</strong> · {} bases · {:?}</li>",
                index + 1,
                e(&input.molecule.name),
                input.molecule.sequence.len(),
                input.molecule.topology
            ));
        }
        body.push_str("</ul>");
        match crate::output::standard_review::lines(plan, report) {
            Ok(lines) if !lines.is_empty() => {
                body.push_str("<h2>Declared source-part standard</h2>");
                for line in lines {
                    body.push_str(&format!("<p>{}</p>", e(&line)));
                }
            }
            Ok(_) => (),
            Err(error) => body.push_str(&format!(
                "<p>Source-format advice unavailable: {}</p>",
                e(&error.to_string())
            )),
        }
        body.push_str("<h2>Cloning steps</h2><ol>");
        for (step_index, step) in plan.steps.iter().enumerate() {
            match crate::output::pdf::step_text(step, plan, report, step_index) {
                Ok(text) => body.push_str(&format!("<li><pre>{}</pre></li>", e(&text))),
                Err(error) => body.push_str(&format!(
                    "<li>Step {} details unavailable: {}</li>",
                    step_index + 1,
                    e(&error.to_string())
                )),
            }
            if matches!(
                step,
                Operation::CatalogDigest { .. } | Operation::CheckedDigest { .. }
            ) {
                if let Some(evidence) = report
                    .step_reports
                    .iter()
                    .find(|entry| entry.step_index == step_index)
                    .and_then(|entry| entry.reaction_conditions())
                {
                    match evidence.protocol_lines() {
                        Ok(lines) => { body.push_str("<li><ul>"); for line in lines { body.push_str(&format!("<li>{}</li>", e(&line))); } body.push_str("</ul></li>"); }
                        Err(_) => body.push_str("<li>Documentary reaction-condition evidence failed its retained integrity check.</li>"),
                    }
                } else {
                    body.push_str("<li>Documentary reaction conditions unassessed: no explicit formulation/buffer/temperature/time choices were declared. Complete cleavage remains an explicit molecular assumption.</li>");
                }
            }
            if matches!(step, Operation::Digest { .. }) {
                body.push_str("<li>Documentary reaction conditions unsupported for uncatalogued Digest: use an exact catalog selection to retain formulation-specific choices.</li>");
            }
            if matches!(
                step,
                Operation::GoldenGate { .. } | Operation::SelectedGoldenGate { .. }
            ) {
                body.push_str("<li>Golden Gate mixture documentary conditions unassessed: supplier formulations, buffer, temperature schedule, ligase, duration and star-activity compatibility are not assessed.</li>");
            }
        }
        body.push_str("</ol>");
        if report
            .step_reports
            .iter()
            .any(|entry| entry.golden_gate_protocol().is_some())
        {
            body.push_str("<h2>Golden Gate intended paths and alternatives</h2>");
            for entry in &report.step_reports {
                let Some(evidence) = entry.golden_gate_protocol() else {
                    continue;
                };
                body.push_str(&format!(
                    "<section><h3>Reaction step {}</h3>",
                    entry.step_index + 1
                ));
                match evidence.protocol_lines() {
                    Ok(lines) => {
                        for line in lines {
                            body.push_str(&format!("<p>{}</p>", e(&line)));
                        }
                    }
                    Err(error) => body.push_str(&format!(
                        "<p>Documentary reaction evidence unavailable: {}</p>",
                        e(&error.to_string())
                    )),
                }
                match evidence.json() {
                    Ok(json) => body.push_str(&embedded_evidence(&json)),
                    Err(error) => body.push_str(&format!(
                        "<p>Retained pool evidence unavailable: {}</p>",
                        e(&error.to_string())
                    )),
                }
                body.push_str("</section>");
            }
        }
        body.push_str("<h2>Reconstructed products</h2><ul>");
        for outcome in &report.steps {
            let index = outcome.step_index;
            let Some(product) = &outcome.product else {
                body.push_str(&format!(
                    "<li>Step {}: {:?}; direct blockers <code>{}</code></li>",
                    index + 1,
                    outcome.state,
                    e(&outcome
                        .blocked_by
                        .iter()
                        .map(|source| source_name(source, plan))
                        .collect::<Vec<_>>()
                        .join(", "))
                ));
                continue;
            };
            body.push_str(&format!(
                "<li>Step {}: {} · {} bases · {:?}</li>",
                index + 1,
                e(&product.name),
                product.sequence.len(),
                product.topology
            ));
            if let Some(summary) = product
                .metadata
                .get("duplex_model")
                .and_then(|s| serde_json::from_str::<chemistry::DuplexSummary>(s).ok())
            {
                body.push_str(&format!(
                    "<li><pre style=\"white-space:pre-wrap\">{}</pre></li>",
                    e(&summary.describe())
                ));
            }
        }
        body.push_str("</ul><h2>Intended target map</h2>");
        match crate::output::svg::render_map(target) {
            Ok(svg) => body.push_str(&format!("<div class=\"protocol-map\">{svg}</div>")),
            Err(error) => body.push_str(&format!(
                "<p>Map unavailable: {}</p>",
                e(&error.to_string())
            )),
        }
        body.push_str("<h2>Verification findings</h2><ul>");
        for finding in &report.findings {
            body.push_str(&format!("<li>{}<ul>", e(&finding.summary())));
            for citation in &finding.citations {
                body.push_str(&format!(
                    "<li>{} · {}</li>",
                    e(&citation.source),
                    e(&citation.locator)
                ));
            }
            body.push_str("</ul></li>");
        }
        body.push_str("</ul>");
        for entry in &report.step_reports {
            if let Some(exchange) = entry.physical_recombination() {
                body.push_str("<h2>Physical BP/LR exchange</h2><ul>");
                match exchange.protocol_lines() {
                    Ok(lines) => {
                        for line in lines {
                            body.push_str(&format!("<li>{}</li>", e(&line)));
                        }
                    }
                    Err(error) => body.push_str(&format!(
                        "<li>Evidence unavailable: {}</li>",
                        e(&error.to_string())
                    )),
                }
                body.push_str("</ul>");
            }
            if let Some(review) = entry.parental_template_review() {
                body.push_str("<h2>Parental-template treatment</h2><ul>");
                match review.protocol_lines() {
                    Ok(lines) => {
                        for line in lines {
                            body.push_str(&format!("<li>{}</li>", e(&line)));
                        }
                    }
                    Err(error) => body.push_str(&format!(
                        "<li>Evidence unavailable: {}</li>",
                        e(&error.to_string())
                    )),
                }
                body.push_str("</ul>");
            }
        }
        if report.step_reports.iter().any(|step| step.topo().is_some()) {
            body.push_str("<h2>TOPO physical step evidence</h2><ul>");
            for step in &report.step_reports {
                if let Some(topo) = step.topo() {
                    match crate::output::pdf::topo_evidence_text(topo) {
                        Ok(text) => body.push_str(&format!(
                            "<li>Step {}<pre>{}</pre></li>",
                            step.step_index + 1,
                            e(&text)
                        )),
                        Err(error) => body.push_str(&format!(
                            "<li>Step {} details unavailable: {}</li>",
                            step.step_index + 1,
                            e(&error.to_string())
                        )),
                    }
                }
            }
            body.push_str("</ul>");
        }
        if !report.reference_step_reports.is_empty() {
            body.push_str("<h2>Whole reference-network evidence</h2><ul>");
            for step in &report.reference_step_reports {
                let ReferenceStepEvidence::MultiSiteRecombination { selection, batch } =
                    &step.evidence;
                body.push_str(&format!("<li>Step {}: {} original parents; {} candidate networks; {} reciprocal components retained. Complete within declared model: {}. Selected candidate {}, component {}. No target determined a pairing; reference agreement does not establish physical chemistry.<ul>",step.step_index+1,batch.sources.len(),batch.reference.candidates.len(),batch.documents.len(),batch.reference.complete,selection.candidate_id+1,selection.component_id+1));
                for note in batch
                    .reference
                    .warnings
                    .iter()
                    .chain(&batch.reference.limits)
                    .chain(&batch.reference.unsupported)
                    .chain(&batch.warnings)
                {
                    body.push_str(&format!("<li>{}</li>", e(note)));
                }
                body.push_str("</ul></li>");
            }
            body.push_str("</ul>");
        }
        if !report.physical_processing_reports.is_empty() {
            body.push_str("<h2>Accounted physical processing evidence</h2><ul>");
            for step in &report.physical_processing_reports {
                match &step.evidence {
                    PhysicalProcessingEvidence::StagedDigest(evidence) => {
                        body.push_str(&format!(
                            "<li>Step {} digest stages<ul>",
                            step.step_index + 1
                        ));
                        match evidence
                            .protocol_lines()
                            .and_then(|lines| evidence.fasta().map(|fasta| (lines, fasta)))
                        {
                            Ok((lines, fasta)) => {
                                for line in lines {
                                    body.push_str(&format!("<li>{}</li>", e(&line)));
                                }
                                body.push_str("</ul><details><summary>Fragment sequences (FASTA)</summary><pre>");
                                body.push_str(&e(&fasta));
                                body.push_str("</pre></details></li>");
                            }
                            Err(_) => body.push_str(
                                "<li>Digest results unavailable; verify again.</li></ul></li>",
                            ),
                        }
                    }
                    PhysicalProcessingEvidence::LigationOutcomes(evidence) => {
                        body.push_str(&format!("<li>Step {} ligation outcomes: intended path retained; {} alternatives, {} checked paths, {} incompatible and {} unresolved. Enumeration complete {}, exhaustive within one-copy scope {}. Limits: {}. These are possible native paths, not probabilities, a complete mixture model or proof of isolation.<ol>",step.step_index+1,evidence.report.alternatives.len(),evidence.report.paths_checked,evidence.report.incompatible_paths,evidence.report.unresolved_paths,evidence.report.enumeration_complete,evidence.report.exhaustive_within_scope,e(&format!("{:?}",evidence.report.limits))));
                        for (i, product) in std::iter::once(&evidence.report.intended)
                            .chain(&evidence.report.alternatives)
                            .enumerate()
                        {
                            body.push_str(&format!(
                                "<li>{}: {} · {:?}, {} bases ; {} retained nicks.</li>",
                                if i == 0 {
                                    "Intended".into()
                                } else {
                                    format!("Alternative {i}")
                                },
                                e(&product
                                    .path
                                    .iter()
                                    .map(|p| format!(
                                        "{} ({})",
                                        evidence
                                            .bindings
                                            .iter()
                                            .find(|binding| binding.key == p.key)
                                            .map(|binding| source_name(&binding.source, plan))
                                            .unwrap_or_else(|| "saved material".into()),
                                        if p.reverse { "reverse" } else { "forward" }
                                    ))
                                    .collect::<Vec<_>>()
                                    .join(" → ")),
                                product.topology,
                                product.sequence.len(),
                                product.duplex.nicks.len()
                            ));
                        }
                        body.push_str(
                            "</ol><details><summary>Full extractable outcome FASTA</summary><pre>",
                        );
                        body.push_str(&e(&evidence.report.fasta().unwrap_or_else(|error| {
                            format!("Outcome extraction refused: {error}")
                        })));
                        body.push_str("</pre></details>");
                        match serde_json::to_string(evidence) {
                            Ok(json) => body.push_str(&embedded_evidence(&json)),
                            Err(error) => body.push_str(&format!(
                                "<p>Retained outcome evidence unavailable: {}</p>",
                                e(&error.to_string())
                            )),
                        }
                        body.push_str("</li>");
                    }
                    PhysicalProcessingEvidence::ThreePrimeResection(geometry) => {
                        body.push_str(&format!("<li>Step {} actual3′ resection: bottom left {} nt / top right {} nt; retained top {} nt, bottom {} nt at offset {}. Exact copied/removed source spans and unchanged5′ groups remain in the retained evidence.</li>",step.step_index+1,geometry.cuts.left,geometry.cuts.right,geometry.product.top.len(),geometry.product.bottom.len(),geometry.product.bottom_start));
                    }
                    PhysicalProcessingEvidence::HomologyAnnealing(geometry) => {
                        body.push_str(&format!("<li>Step {} annealed diagnostic: {} actual surviving strands, {} junctions; paired gapless diagnostic {}; terminal search complete {}. No joining bond is sealed and no host repair is assumed.<ul>",step.step_index+1,geometry.segments.len(),geometry.junctions.len(),geometry.paired_diagnostic.is_some(),geometry.terminal_search_complete));
                        for j in &geometry.junctions {
                            body.push_str(&format!("<li>Sources {} → {}: {} bp homology; top discontinuity [{}, {}) 3′ {:?}/5′ {:?}; bottom [{}, {}) 5′ {:?}/3′ {:?}. Equal boundaries mean an unsealed nick; nonempty intervals remain unfilled gaps.</li>",j.left_source+1,j.right_source+1,j.overlap,j.top.start,j.top.end,j.top.three_prime,j.top.five_prime,j.bottom.start,j.bottom.end,j.bottom.five_prime,j.bottom.three_prime));
                        }
                        body.push_str("</ul></li>");
                    }
                    PhysicalProcessingEvidence::HomologyAssembly(geometry) => {
                        body.push_str(&format!("<li>Step {} physical homology assembly: {} junctions, {} resected strand spans; paired diagnostic product available {}; incomplete {}; terminal search complete {}; {} comparisons.<ul>",step.step_index+1,geometry.junctions.len(),geometry.resected.len(),geometry.product.is_some(),geometry.incomplete,geometry.terminal_search_complete,geometry.comparisons));
                        for junction in &geometry.junctions {
                            body.push_str(&format!("<li>Sources {} → {}: {} bp homology; gaps top/bottom {}/{}; seals top/bottom {}/{}; top nick at {} and bottom nick at {} (zero-based product boundaries).</li>",junction.left_source+1,junction.right_source+1,junction.overlap,junction.top_gap,junction.bottom_gap,junction.top_sealed,junction.bottom_sealed,junction.top_nick,junction.bottom_nick));
                        }
                        for note in geometry.warnings.iter().chain(&geometry.limits) {
                            body.push_str(&format!("<li>{}</li>", e(note)));
                        }
                        body.push_str("</ul></li>");
                    }
                    PhysicalProcessingEvidence::OverlapExtension(geometry) => {
                        body.push_str(&format!("<li>Step {} reciprocal extension: selected homology {} bp; retained terminal pairings {:?}; complete search {}; unique within terminal model {}; {} comparisons. Exact copied/synthesized strand mappings remain in the reconstruction report.</li>", step.step_index+1, geometry.options.overlap, geometry.terminal_pairings.overlaps, geometry.terminal_pairings.complete, geometry.terminal_pairings.unique, geometry.terminal_pairings.comparisons));
                    }
                    PhysicalProcessingEvidence::DerivedOrigin(evidence) => {
                        body.push_str("<li>Origin report documentary reaction-condition provenance: these retained choices do not declare current reaction conditions or establish compatibility.<ul>");
                        for conditions in &evidence.reaction_conditions {
                            match conditions.protocol_lines() {
                                Ok(lines) => for line in lines { body.push_str(&format!("<li>{}</li>", e(&line))); },
                                Err(_) => body.push_str("<li>Retained documentary conditions failed integrity validation.</li>"),
                            }
                        }
                        body.push_str("</ul></li>");
                        let material = &evidence.material;
                        body.push_str(&format!("<li>Step {}: replayed saved material derivation. {} Origin incomplete: {}; showing {} of {} findings{}.<ul>",step.step_index+1,e(&material.duplex.describe()),material.origin_incomplete,material.origin_findings.len(),material.origin_findings_total,if material.origin_findings_truncated {" (truncated)"} else {""}));
                        for finding in &material.origin_findings {
                            body.push_str(&format!("<li>{}</li>", e(finding)));
                        }
                        body.push_str("</ul></li>");
                    }
                    PhysicalProcessingEvidence::RunProduct(evidence) => {
                        body.push_str(&format!("<li>Step {}: saved product from originating step {}, target {}. Full originating report is retained with the reconstruction recipe.<ul>", step.step_index+1, evidence.origin.selection.step_index+1, e(&evidence.origin.target.name)));
                        if let Ok(origin_report) = evidence.decode_report() {
                            body.push_str("<li>Origin report documentary reaction-condition provenance: these retained choices do not declare current reaction conditions or establish compatibility.<ul>");
                            match crate::material::derivation::reaction_conditions::from_origin_report(&evidence.origin, &origin_report) {
                                Ok(records) => for conditions in records {
                                    match conditions.protocol_lines() {
                                        Ok(lines) => for line in lines { body.push_str(&format!("<li>{}</li>", e(&line))); },
                                        Err(_) => body.push_str("<li>Retained documentary conditions failed integrity validation.</li>"),
                                    }
                                },
                                Err(_) => body.push_str("<li>Origin documentary reaction conditions could not be retained within current bounds.</li>"),
                            }
                            body.push_str("</ul></li>");
                            body.push_str(&format!("<li>Origin assessment: {}. Reuse does not upgrade incomplete findings.</li>", origin_report.status.label()));
                            for finding in &origin_report.findings {
                                body.push_str(&format!("<li>{}</li>", e(&finding.summary())));
                            }
                            for assumption in &origin_report.assumptions {
                                body.push_str(&format!(
                                    "<li>Origin assumption: {}</li>",
                                    e(assumption)
                                ));
                            }
                        }
                        body.push_str("</ul></li>");
                    }
                    PhysicalProcessingEvidence::TopoActions(report) => {
                        match crate::output::pdf::topo_actions_evidence_text(
                            report,
                            plan,
                            step.step_index,
                        ) {
                            Ok(text) => body.push_str(&format!(
                                "<li>Step {}<pre>{}</pre></li>",
                                step.step_index + 1,
                                e(&text)
                            )),
                            Err(error) => body.push_str(&format!(
                                "<li>Step {} details unavailable: {}</li>",
                                step.step_index + 1,
                                e(&error.to_string())
                            )),
                        }
                    }
                }
            }
            body.push_str("</ul>");
        }

        let annotations = report
            .step_reports
            .iter()
            .filter_map(|step| {
                step.topo()
                    .and_then(|product| product.annotations.as_ref())
                    .map(|evidence| (step.step_index, evidence))
            })
            .collect::<Vec<_>>();
        if !annotations.is_empty() {
            body.push_str("<h2>TOPO annotation correspondence</h2><p>Projected source coordinates establish neither inherited chemical ancestry nor biological feature validity. Unmapped annotations remain original source evidence.</p><ul>");
            for (step_index, annotation) in annotations {
                let mut offset = 0usize;
                for role in &annotation.sources {
                    let end = offset.saturating_add(role.projected);
                    // The projector emits each role's features in source-role order.
                    let reviewed = annotation
                        .features
                        .get(offset..end)
                        .unwrap_or(&[])
                        .iter()
                        .filter(|feature| feature.needs_review)
                        .count();
                    body.push_str(&format!("<li>Step {}, source {}: {} projected ({} require review), {} original annotations retained unmapped, {} outside selected correspondence. Projection supported: {}.</li>",step_index+1,e(&crate::output::pdf::annotation_source_name(&role.role,plan,step_index)),role.projected,reviewed,role.unmapped.len(),role.dropped,role.projection_supported));
                    offset = end;
                }
            }
            body.push_str("</ul>");
        }
        body.push_str("<h2>Assumptions and limits</h2><ul>");
        for assumption in &report.assumptions {
            body.push_str(&format!("<li>{}</li>", e(assumption)));
        }
        body.push_str(&format!(
            "</ul><h2>Source context</h2><p>Plan: {}<br>Target: {}</p>",
            e(&plan.name),
            e(&target.name)
        ));
        if let Some(appendix) = self.appendix() {
            body.push_str("<section><h2>Declared reaction quantities</h2><p>Arithmetic for the declared subset is separate from the molecular verification above. Unlisted conditions and reagents remain unspecified.</p>");
            for line in &appendix.paragraphs {
                body.push_str(&format!("<p>{}</p>", e(line)));
            }
            for table in &appendix.tables {
                body.push_str(&format!("<h3>{}</h3><table><thead><tr>", e(&table.heading)));
                for column in &table.columns {
                    body.push_str(&format!("<th>{}</th>", e(column)));
                }
                body.push_str("</tr></thead><tbody>");
                for row in &table.rows {
                    body.push_str("<tr>");
                    for cell in row {
                        body.push_str(&format!("<td>{}</td>", e(cell)));
                    }
                    body.push_str("</tr>");
                }
                body.push_str("</tbody></table>");
            }
            body.push_str("</section>");
        }
        format!(
            "<!doctype html><html lang=\"en\"><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width\"><title>{}</title><style>body{{font:16px/1.6 system-ui;max-width:850px;margin:40px auto;padding:0 24px;color:#18302d}}code{{overflow-wrap:anywhere}}pre{{white-space:pre-wrap;overflow-wrap:anywhere}}.protocol-map>svg{{display:block;max-width:100%;height:auto}}h1,h2{{line-height:1.2}}li{{margin:12px 0}}@media print{{body{{margin:0;max-width:none}}h2{{break-after:avoid}}li{{break-inside:avoid}}}}</style>{body}</html>",
            e(&plan.name)
        )
    }
}
