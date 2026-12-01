use super::model::*;
use crate::{
    cloning::pcr::{collection_binding, primers},
    documents::workspace::Workspace,
    encoding::bounded_json,
    material::{lineage, run},
    sequence::analysis::{self, ExactSearchBudget, Primer, TemplateView},
};
use collagene_model::Error;
use collagene_oligo_binding::{Budget, BudgetLimits, Status};
use serde::Serialize;

pub fn revision(workspace: &Workspace, request: &Request) -> Result<String, Error> {
    request.preflight(workspace)?;
    bounded_json::hash(&(
        ENGINE,
        lineage::workspace_receipt_fingerprint(workspace)?,
        request,
    ))
}
fn reserve(usage: &mut Usage, amount: usize, limit: usize) -> bool {
    if usage
        .total_work_charge
        .checked_add(amount)
        .is_none_or(|v| v > limit)
    {
        return false;
    }
    usage.advisory_reserved_work += amount;
    usage.total_work_charge += amount;
    true
}
struct Retention {
    held: usize,
    maximum: usize,
}
impl Retention {
    fn retain(&mut self, value: &impl Serialize) -> bool {
        let Ok(bytes) = bounded_json::size(value, self.maximum.saturating_sub(self.held)) else {
            return false;
        };
        self.held += bytes;
        true
    }
}
fn display_name(value: &str) -> String {
    let mut end = value.len().min(256);
    while !value.is_char_boundary(end) {
        end -= 1
    }
    value[..end].to_string()
}
fn primer(request: &Request, index: usize) -> Result<Primer, Error> {
    let o = &request.collection.oligos[index];
    Primer::new(
        &o.id,
        &o.ordered.as_str()[o.declared_tail_length..],
        &o.ordered.as_str()[..o.declared_tail_length],
    )
}
#[cfg(not(target_arch = "wasm32"))]
pub fn assess(workspace: &Workspace, request: &Request) -> Result<Report, Error> {
    workspace.validate()?;
    let context_revision = revision(workspace, request)?;
    let n = request.collection.oligos.len();
    let count = n * (n + 1) / 2;
    let rows = n + count + request.references.len() * (1 + count);
    // Admit the complete status roster and bounded error strings before allocating it.
    let request_bytes = bounded_json::size(request, 256 * 1024)?;
    let roster = rows
        .checked_mul(448)
        .and_then(|v| v.checked_add(request_bytes + 16 * 1024))
        .ok_or(Error::TooLarge)?;
    if roster > request.limits.max_report_bytes {
        return Err(Error::Unsupported("Pool status roster exceeds report allowance; reduce selected interactions/references or increase the bounded report limit".into()));
    }
    let mut report = Report {
        engine: ENGINE.into(),
        context_revision,
        workspace_fingerprint: lineage::workspace_receipt_fingerprint(workspace)?,
        request: request.clone(),
        singles: (0..n)
            .map(|i| Single {
                oligo_index: i,
                state: State::Unsearched,
                analysis: None,
            })
            .collect(),
        interactions: vec![],
        references: vec![],
        scans: vec![],
        amplicons: vec![],
        usage: Usage::default(),
        structures: super::energy::StructureReview::pending(request),
        complete: false,
        scope: SCOPE.into(),
        report_revision: String::new(),
    };
    for a in 0..n {
        for b in a..n {
            report.interactions.push(Interaction {
                a,
                b,
                state: State::Unsearched,
                screen: None,
            });
        }
    }
    for (i, r) in request.references.iter().enumerate() {
        let m = run::resolve(workspace, &r.event)?;
        report.references.push(ReferenceReview {
            reference_index: i,
            name: display_name(&m.name),
            name_complete: m.name.len() <= 256,
            state: State::Unsearched,
            binding: None,
        });
        for row in &report.interactions {
            report.scans.push(Scan {
                reference_index: i,
                a: row.a,
                b: row.b,
                state: State::Unsearched,
                found: 0,
                retained: 0,
            });
        }
    }
    let base = bounded_json::size(&report, request.limits.max_report_bytes)?;
    let mut retention = Retention {
        held: base + rows * 256 + 4096,
        maximum: request.limits.max_report_bytes,
    };
    if retention.held > retention.maximum {
        return Err(Error::TooLarge);
    }
    let primers = (0..n)
        .map(|i| primer(request, i))
        .collect::<Result<Vec<_>, _>>()?;
    for (i, p) in primers.iter().enumerate() {
        let length = p.annealing.len() + p.tail.len();
        let work = 2 * (2 * length - 1) * length + 64 * length;
        if !reserve(&mut report.usage, work, request.limits.max_work) {
            report.singles[i].state = State::LimitedWork;
            continue;
        }
        let value = primers::analyze_primer(p, &request.conditions)?;
        if retention.retain(&value) {
            report.singles[i].state = State::Complete;
            report.singles[i].analysis = Some(value);
        } else {
            report.singles[i].state = State::LimitedOutput;
        }
    }
    for row in &mut report.interactions {
        if row.a == row.b {
            let single = &report.singles[row.a];
            row.state = single.state.clone();
            if let Some(a) = &single.analysis {
                if retention.retain(&a.homodimer) {
                    row.screen = Some(a.homodimer.clone());
                } else {
                    row.state = State::LimitedOutput;
                }
            }
            continue;
        }
        let a = &primers[row.a];
        let b = &primers[row.b];
        let al = a.annealing.len() + a.tail.len();
        let bl = b.annealing.len() + b.tail.len();
        if !reserve(
            &mut report.usage,
            (al + bl - 1) * al + 64 * (al + bl),
            request.limits.max_work,
        ) {
            row.state = State::LimitedWork;
            continue;
        }
        let value = primers::heterodimer(a, b)?;
        if retention.retain(&value) {
            row.state = State::Complete;
            row.screen = Some(value);
        } else {
            row.state = State::LimitedOutput;
        }
    }
    // One persistent matching ledger across every selected reference; no per-source reset.
    let mut matcher = Budget::new(BudgetLimits {
        work: (request.limits.max_work - report.usage.total_work_charge) as u64,
        hits: request.limits.max_hits,
        output_charge: (request.limits.max_report_bytes - retention.held)
            .min(collagene_oligo_binding::MAX_OUTPUT_CHARGE),
    })?;
    for (i, r) in request.references.iter().enumerate() {
        let source = run::resolve(workspace, &r.event)?;
        let admission = Budget::admission_cost(&source.sequence, &request.collection)?;
        if admission.work > matcher.limits().work.saturating_sub(matcher.used().work) {
            report.references[i].state = State::LimitedWork;
            continue;
        }
        // Thermodynamic overlay is bounded separately from the matcher's measured work.
        // Reserve remaining overlay capacity before invoking it, and keep the charge.
        let thermo = (request.limits.max_hits - matcher.used().hits) * primers::MAX_OLIGO * 64
            + source.sequence.len() * 2;
        // Reserve against the global remainder INCLUDING earlier actual matcher work.
        if !reserve(
            &mut report.usage,
            thermo,
            request.limits.max_work - matcher.used().work as usize,
        ) {
            report.references[i].state = State::LimitedWork;
            continue;
        }
        matcher.restrict_remaining_work(
            (request.limits.max_work - report.usage.total_work_charge)
                .saturating_sub(matcher.used().work as usize) as u64,
        );
        if admission.work > matcher.limits().work.saturating_sub(matcher.used().work) {
            report.references[i].state = State::LimitedWork;
            continue;
        }
        bounded_json::preflight(&(source, &request.collection), 16 * 1024 * 1024)?;
        let request = collection_binding::Request {
            source: source.clone(),
            collection: request.collection.clone(),
            options: request.binding_options.clone(),
            budget: matcher.limits(),
            conditions: request.conditions.clone(),
        };
        let value = collection_binding::assess_with_budget(&request, &mut matcher)?;
        let complete = value
            .search
            .oligos
            .iter()
            .all(|o| o.status == Status::Complete);
        let work_limited = value.search.oligos.iter().any(|o| {
            matches!(
                o.status,
                Status::Unsearched | Status::Limited(collagene_oligo_binding::Limit::Work)
            )
        });
        if retention.retain(&value) {
            report.references[i].state = if complete {
                State::Complete
            } else if work_limited {
                State::LimitedWork
            } else {
                State::LimitedOutput
            };
            report.references[i].binding = Some(value);
        } else {
            report.references[i].state = State::LimitedOutput;
        }
    }
    report.usage.matching_actual = matcher.used().work;
    report.usage.total_work_charge += matcher.used().work as usize;
    let remaining = request.limits.max_work - report.usage.total_work_charge;
    // Canonical exact-PCR work includes its source/product materialization charges.
    let mut exact = if remaining > 0 {
        Some(ExactSearchBudget::new(remaining)?)
    } else {
        None
    };
    let mut products_by_geometry = std::collections::BTreeMap::new();
    for (index, scan) in report.scans.iter_mut().enumerate() {
        let Some(budget) = exact.as_mut() else {
            scan.state = State::LimitedWork;
            continue;
        };
        if budget.remaining() == 0 {
            scan.state = State::LimitedWork;
            continue;
        }
        let source = run::resolve(workspace, &request.references[scan.reference_index].event)?;
        match analysis::simulate_pcr_geometry_view_with_budget(
            TemplateView::reference(source),
            &primers[scan.a],
            &primers[scan.b],
            budget,
        ) {
            Err(error) => {
                scan.state = if budget.remaining() == 0 {
                    State::LimitedWork
                } else {
                    State::Unsupported(error.to_string().chars().take(200).collect())
                };
            }
            Ok(products) => {
                scan.state = State::Complete;
                for geometry in products {
                    let p = geometry.product;
                    let mut roles = vec![];
                    for witness in &p.primer_witnesses {
                        let forward = if witness.forward_index == 0 {
                            scan.a
                        } else {
                            scan.b
                        };
                        let reverse = if witness.reverse_index == 0 {
                            scan.a
                        } else {
                            scan.b
                        };
                        // Self products are represented only in their dedicated self-pair job.
                        if scan.a != scan.b && forward == reverse {
                            continue;
                        }
                        if roles.iter().any(|role: &AmpliconRole| {
                            role.forward_index == forward && role.reverse_index == reverse
                        }) {
                            continue;
                        }
                        let intended_indices = request
                            .intended
                            .iter()
                            .enumerate()
                            .filter_map(|(i, t)| {
                                (t.reference_id == request.references[scan.reference_index].id
                                    && t.forward_id == request.collection.oligos[forward].id
                                    && t.reverse_id == request.collection.oligos[reverse].id
                                    && t.template_start == p.forward_start
                                    && t.template_length == geometry.template_length)
                                    .then_some(i)
                            })
                            .collect();
                        roles.push(AmpliconRole {
                            scan_index: index,
                            forward_index: forward,
                            reverse_index: reverse,
                            intended_indices,
                        });
                    }
                    if roles.is_empty() {
                        continue;
                    }
                    scan.found += 1;
                    let intended = roles
                        .iter()
                        .flat_map(|r| r.intended_indices.iter().copied())
                        .collect::<std::collections::BTreeSet<_>>()
                        .into_iter()
                        .collect();
                    let key = (
                        scan.reference_index,
                        p.forward_start,
                        p.reverse_start,
                        geometry.template_length,
                        geometry.forward_tail_length,
                        geometry.reverse_tail_length,
                        blake3::hash(p.sequence.as_str().as_bytes())
                            .to_hex()
                            .to_string(),
                    );
                    if let Some(existing) = products_by_geometry.get(&key).copied() {
                        if !retention.retain(&roles) {
                            scan.state = State::LimitedOutput;
                            continue;
                        }
                        let product: &mut Amplicon = &mut report.amplicons[existing];
                        if product.roles.len() + roles.len() > 16384 {
                            return Err(Error::TooLarge);
                        }
                        let intents: std::collections::BTreeSet<_> = product
                            .intended_indices
                            .iter()
                            .copied()
                            .chain(
                                roles
                                    .iter()
                                    .flat_map(|r| r.intended_indices.iter().copied()),
                            )
                            .collect();
                        product.roles.extend(roles);
                        product.intended_indices = intents.into_iter().collect();
                        scan.retained += 1;
                        continue;
                    }
                    let value = Amplicon {
                        roles,
                        reference_index: scan.reference_index,
                        forward_start: p.forward_start,
                        reverse_start: p.reverse_start,
                        template_length: geometry.template_length,
                        crosses_origin: p.crosses_origin,
                        intended_indices: intended,
                        sequence: p.sequence,
                    };
                    if report.amplicons.len() >= request.limits.max_products
                        || !retention.retain(&value)
                    {
                        scan.state = State::LimitedOutput;
                        continue;
                    }
                    scan.retained += 1;
                    products_by_geometry.insert(key, report.amplicons.len());
                    report.amplicons.push(value);
                }
            }
        }
    }
    report.usage.exact_pcr_work_charge = exact.as_ref().map_or(0, ExactSearchBudget::used);
    report.usage.total_work_charge += report.usage.exact_pcr_work_charge;
    if request.structures.is_some() {
        let remaining_work = request.limits.max_work - report.usage.total_work_charge;
        let available = retention.maximum.saturating_sub(retention.held);
        let mut review = super::energy::assess(request, available, remaining_work)?;
        report.usage.reference_energy_work_charge =
            usize::try_from(review.usage.work_charge).map_err(|_| Error::TooLarge)?;
        report.usage.total_work_charge = report
            .usage
            .total_work_charge
            .checked_add(report.usage.reference_energy_work_charge)
            .ok_or(Error::TooLarge)?;
        if !retention.retain(&review) {
            // The compact floor was admitted before all other detail. Dropping
            // optional traces never changes a native PCR/source result.
            review.result = super::energy::StructureResult::Unavailable {
                reason: super::energy::StructureUnavailable::ParentOutput,
            };
        }
        report.structures = Some(review);
    }
    report.complete = report.singles.iter().all(|r| r.state == State::Complete)
        && report
            .interactions
            .iter()
            .all(|r| r.state == State::Complete)
        && report.references.iter().all(|r| r.state == State::Complete)
        && report.scans.iter().all(|r| r.state == State::Complete)
        && report
            .structures
            .as_ref()
            .is_none_or(|s| s.search_complete());
    report.report_revision = report.content_revision()?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}
