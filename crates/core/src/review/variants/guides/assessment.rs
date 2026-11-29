use super::*;
use crate::review::variants::reference::exchange;
use collagene_model::{Molecule, Topology};

impl Work {
    fn new() -> Self {
        Self {
            actual_comparisons: 0,
            error_reserved_comparisons: 0,
            constructed_bases: 0,
            queries_attempted: 0,
            allele_base_admission: 0,
            record_admission_bytes: 0,
            screening_reference_bases: 0,
        }
    }
    fn remaining(&self, limits: &Limits) -> usize {
        limits.max_comparisons.saturating_sub(
            self.actual_comparisons
                .saturating_add(self.error_reserved_comparisons),
        )
    }
    fn actual(&mut self, n: usize, grant: usize) -> Result<(), Error> {
        if n > grant {
            return Err(bad(
                "kernel comparison charge exceeds its granted allowance",
            ));
        }
        self.actual_comparisons = self
            .actual_comparisons
            .checked_add(n)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    fn failed(&mut self, grant: usize) -> Result<(), Error> {
        self.error_reserved_comparisons = self
            .error_reserved_comparisons
            .checked_add(grant)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
}
fn reason(error: &Error) -> String {
    let text = error.to_string();
    let mut out = String::new();
    for ch in text.chars().filter(|c| !c.is_control()) {
        if out.len() + ch.len_utf8() > 512 {
            break;
        }
        out.push(ch);
    }
    out
}
fn unavailable(index: usize, mapping: &str, error: &Error) -> Context {
    Context {
        id: format!("context-{index}-unavailable"),
        request_index: index,
        mapping_id: mapping.into(),
        haplotype_index: None,
        phase: None,
        calls: Vec::new(),
        state: if matches!(error, Error::TooLarge) {
            ContextState::Limited {
                reason: reason(error),
            }
        } else {
            ContextState::Unsupported {
                reason: reason(error),
            }
        },
        reference_start: None,
        reference_end: None,
        sequence: String::new(),
        edits: Vec::new(),
        segments: Vec::new(),
        replaced_reference: Vec::new(),
        guides: None,
    }
}
fn limit(report: &mut Report, message: &str) {
    report.complete = false;
    if !report.limits.iter().any(|s| s == message) {
        report.limits.push(message.into());
    }
}
fn fits(report: &Report) -> bool {
    // Space for the final counters, content seal and bounded scope framing.
    bounded(
        report,
        report.request.limits.max_report_bytes.saturating_sub(8192),
    )
    .is_ok()
}
fn design(report: &mut Report, context: &mut Context) -> Result<(), Error> {
    let grant = report
        .work
        .remaining(&report.request.limits)
        .min(report.request.guide.max_comparisons);
    if grant == 0 {
        context.state = ContextState::Limited {
            reason: "Shared guide/PAM comparison allowance exhausted".into(),
        };
        limit(
            report,
            "Some contexts could not be scanned within the shared comparison allowance",
        );
        return Ok(());
    }
    let molecule = Molecule::dna(&context.id, &context.sequence, Topology::Linear)?;
    let mut options = report.request.guide.clone();
    options.max_comparisons = grant;
    match crispr::design_guides(&molecule, &options) {
        Ok(guides) => {
            report.work.actual(guides.comparisons, grant)?;
            if !guides.complete {
                limit(
                    report,
                    "Native guide/PAM discovery was incomplete for some supplied contexts",
                );
            }
            context.guides = Some(guides);
        }
        Err(error) => {
            report.work.failed(grant)?;
            context.state = ContextState::Limited {
                reason: format!(
                    "Native guide scan unavailable; its allowance remains reserved: {}",
                    reason(&error)
                ),
            };
            limit(
                report,
                "A failed native scan consumed a conservative comparison reservation",
            );
        }
    }
    Ok(())
}
fn screening_admission(report: &mut Report, admitted: usize) -> Result<Option<usize>, Error> {
    let grant = report
        .work
        .remaining(&report.request.limits)
        .min(report.request.screening.max_comparisons);
    if grant == 0 {
        limit(
            report,
            "Some requested screening domains were not evaluated within the shared comparison allowance",
        );
        return Ok(None);
    }
    let Some(total) = report
        .work
        .screening_reference_bases
        .checked_add(admitted)
        .filter(|n| {
            n.checked_add(report.work.constructed_bases)
                .and_then(|n| n.checked_add(report.work.allele_base_admission))
                .is_some_and(|n| n <= report.request.limits.max_total_bases)
        })
    else {
        limit(
            report,
            "Repeated screening source-base admission reached; remaining domains were not assessed",
        );
        return Ok(None);
    };
    report.work.screening_reference_bases = total;
    Ok(Some(grant))
}
fn screen(
    report: &mut Report,
    references: &[crispr::ReferenceInput],
    context_id: &str,
    guide: &crispr::GuideCandidate,
    domain: ScreeningDomain,
) -> Result<(), Error> {
    let admitted = references.iter().try_fold(0usize, |n, r| {
        n.checked_add(r.molecule.sequence.len())
            .ok_or(Error::TooLarge)
    })?;
    let Some(grant) = screening_admission(report, admitted)? else {
        return Ok(());
    };
    screen_admitted(report, references, context_id, guide, domain, grant)
}
fn screen_admitted(
    report: &mut Report,
    references: &[crispr::ReferenceInput],
    context_id: &str,
    guide: &crispr::GuideCandidate,
    domain: ScreeningDomain,
    grant: usize,
) -> Result<(), Error> {
    let query = crispr::GuideQuery {
        id: format!("{context_id}/{}", guide.id),
        sequence: guide.guide_sequence.clone(),
    };
    let mut options = report.request.screening.clone();
    options.max_comparisons = grant;
    options.reference_scope = domain.scope().into();
    match crispr::search_off_targets(&query, references, &options) {
        Ok(result) => {
            report.work.actual(result.comparisons, grant)?;
            if !result.complete {
                limit(
                    report,
                    "Native selected-record mismatch/bulge screening was incomplete",
                );
            }
            let screening = Screening {
                context_id: context_id.into(),
                guide_id: guide.id.clone(),
                domain,
                report: result,
            };
            if bounded(
                &screening,
                report.request.limits.max_report_bytes.saturating_sub(8192),
            )
            .is_err()
            {
                limit(
                    report,
                    "A native screening result exceeded retained report admission",
                );
                return Ok(());
            }
            report.screenings.push(screening);
            if !fits(report) {
                report.screenings.pop();
                limit(
                    report,
                    "Screening evidence exceeded retained report admission; omitted results are not absent hits",
                );
            }
        }
        Err(error) => {
            report.work.failed(grant)?;
            limit(
                report,
                "A native screening report was unavailable; its whole allowance remains reserved",
            );
            if !matches!(error, Error::TooLarge | Error::Unsupported(_)) {
                return Err(error);
            }
        }
    }
    Ok(())
}
pub(super) fn assess(
    collection: &exchange::Collection,
    references: &[crispr::ReferenceInput],
    request: &Request,
) -> Result<Report, Error> {
    let context_revision = revision(references, request)?;
    if collection.source_blake3() != request.source_blake3 {
        return Err(bad("actual private collection changed"));
    }
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision,
        report_revision: String::new(),
        request: request.clone(),
        sources: source_records(references),
        requested_contexts: request.contexts.len(),
        expected_context_occurrences: 0,
        context_counts: Vec::new(),
        emitted_contexts: 0,
        assessed_contexts: 0,
        unsupported_contexts: 0,
        limited_contexts: 0,
        omitted_context_occurrences: 0,
        contexts: Vec::new(),
        screenings: Vec::new(),
        work: Work::new(),
        complete: true,
        limits: Vec::new(),
        notices: vec![
            "Supplied VCF/BCF calls and phase sets are declarations, not measured chromosome, build or allele-presence verification.".into(),
            "Only explicitly selected records and exact supplied DNA are assessed. Unselected variants, unsupplied sequence and whole-genome absence are outside scope.".into(),
            "Fully phased GT without PS is joined only under the explicitly selected contig-local implicit-phase convention.".into(),
            "Selected-context matches include the same locus and other alleles; they are not automatically undesirable genomic off-targets.".into(),
            "Reference/ALT replacement coordinates describe the declared literal construction, not experimental or native molecular ancestry.".into(),
            "Actual comparisons and conservative reservations after failed kernels are separate counters. No cleavage, efficiency or success probability is modeled.".into(),
            "Context counts describe admitted haplotype occurrences, or one diagnostic occurrence for a group whose haplotypes could not be admitted. An unsupported group does not establish its ploidy or missing haplotypes.".into(),
        ],
    };
    bounded(
        &report,
        request.limits.max_report_bytes.saturating_sub(8192),
    )?;
    let mut decode = records::DecodeBudget {
        allele_bases: 0,
        record_admission_bytes: 0,
        max_allele_bases: request.limits.max_total_bases,
        max_record_admission_bytes: request.limits.max_record_admission_bytes,
    };
    for (index, context_request) in request.contexts.iter().enumerate() {
        let mapping = request
            .mappings
            .iter()
            .find(|m| m.id == context_request.mapping_id())
            .ok_or_else(|| bad("missing admitted mapping"))?;
        let source = &references
            .iter()
            .find(|r| r.id == mapping.id)
            .ok_or_else(|| bad("missing admitted source"))?
            .molecule;
        decode.max_allele_bases = request
            .limits
            .max_total_bases
            .saturating_sub(report.work.constructed_bases);
        let plans = records::plans(collection, source, mapping, context_request, &mut decode);
        report.work.allele_base_admission = decode.allele_bases;
        let plans = match plans {
            Ok(plans) => plans,
            Err(error) => {
                report.context_counts.push(1);
                report.expected_context_occurrences += 1;
                if report.contexts.len() < request.limits.max_contexts {
                    report
                        .contexts
                        .push(unavailable(index, &mapping.id, &error));
                    if !fits(&report) {
                        report.contexts.pop();
                        report.omitted_context_occurrences += 1;
                        limit(
                            &mut report,
                            "Some unavailable context diagnostics exceeded retained report admission",
                        );
                    }
                } else {
                    report.omitted_context_occurrences += 1;
                }
                report.complete = false;
                continue;
            }
        };
        report.context_counts.push(plans.len());
        report.expected_context_occurrences += plans.len();
        for plan in plans {
            if report.contexts.len() >= request.limits.max_contexts {
                report.omitted_context_occurrences += 1;
                limit(
                    &mut report,
                    "Context occurrence retention cap reached; omitted haplotypes were not evaluated",
                );
                continue;
            }
            let haplotype = plan.haplotype;
            let mut context = match projection::build(
                source,
                mapping,
                request,
                index,
                plan,
                &mut report.work.constructed_bases,
                request
                    .limits
                    .max_total_bases
                    .saturating_sub(decode.allele_bases),
            ) {
                Ok(context) => context,
                Err(error) => {
                    let mut context = unavailable(index, &mapping.id, &error);
                    context.id = format!(
                        "context-{index}-limited-{}",
                        haplotype.map_or_else(|| "allele".into(), |h| h.to_string())
                    );
                    context.haplotype_index = haplotype;
                    context
                }
            };
            if matches!(context.state, ContextState::Assessed) {
                design(&mut report, &mut context)?;
            }
            report.contexts.push(context);
            if !fits(&report) {
                report.contexts.pop();
                let mut context = unavailable(index, &mapping.id, &Error::TooLarge);
                context.id = format!(
                    "context-{index}-omitted-{}",
                    haplotype.map_or_else(|| "allele".into(), |h| h.to_string())
                );
                context.haplotype_index = haplotype;
                report.contexts.push(context);
                if !fits(&report) {
                    report.contexts.pop();
                    report.omitted_context_occurrences += 1;
                }
                limit(
                    &mut report,
                    "Context/guide evidence exceeded retained report admission",
                );
            }
        }
    }
    // Every query sees the same explicit occurrence roster, in native batches of64.
    let queries: Vec<_> = report
        .contexts
        .iter()
        .flat_map(|c| {
            c.guides.iter().flat_map(move |g| {
                g.candidates
                    .iter()
                    .filter(|g| g.passes_filters && g.concrete)
                    .map(move |g| (c.id.clone(), g.clone()))
            })
        })
        .take(request.limits.max_queries + 1)
        .collect();
    if queries.len() > request.limits.max_queries {
        limit(
            &mut report,
            "Guide-query cap reached; remaining retained guides were not screened",
        );
    }
    for (context_id, guide) in queries.into_iter().take(request.limits.max_queries) {
        report.work.queries_attempted += 1;
        let context_count = report.contexts.len();
        for start in (0..context_count).step_by(64) {
            // Admit before copying context DNA into native reference documents.
            let admitted = report.contexts[start..(start + 64).min(context_count)]
                .iter()
                .try_fold(0usize, |n, c| {
                    n.checked_add(c.sequence.len()).ok_or(Error::TooLarge)
                })?;
            if admitted == 0 {
                continue;
            }
            let Some(grant) = screening_admission(&mut report, admitted)? else {
                continue;
            };
            let selected = report.contexts[start..(start + 64).min(context_count)]
                .iter()
                .filter(|c| !c.sequence.is_empty())
                .map(|c| {
                    Ok(crispr::ReferenceInput {
                        id: c.id.clone(),
                        molecule: Molecule::dna(&c.id, &c.sequence, Topology::Linear)?,
                        build: None,
                        accession: None,
                    })
                })
                .collect::<Result<Vec<_>, Error>>()?;
            screen_admitted(
                &mut report,
                &selected,
                &context_id,
                &guide,
                ScreeningDomain::SelectedAlleleContexts,
                grant,
            )?;
        }
        screen(
            &mut report,
            references,
            &context_id,
            &guide,
            ScreeningDomain::SuppliedReferenceRecords,
        )?;
    }
    report.work.allele_base_admission = decode.allele_bases;
    report.work.record_admission_bytes = decode.record_admission_bytes;
    report.emitted_contexts = report.contexts.len();
    for context in &report.contexts {
        match context.state {
            ContextState::Assessed => report.assessed_contexts += 1,
            ContextState::Unsupported { .. } => report.unsupported_contexts += 1,
            ContextState::Limited { .. } => report.limited_contexts += 1,
        }
    }
    report.complete &= report.unsupported_contexts == 0
        && report.limited_contexts == 0
        && report.omitted_context_occurrences == 0;
    report.seal()?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}
