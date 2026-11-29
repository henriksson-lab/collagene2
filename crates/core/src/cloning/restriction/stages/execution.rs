//! Same native tracked cleavage kernels, one shared ledger, every pool operand.
use super::*;
use crate::chemistry::tracked_duplex::{
    self, CheckedDigestOptions, CleavageBudget, DigestAdmission, TrackedDuplex,
};
use collagene_model::Molecule;

pub(crate) struct Fresh {
    pub report: Report,
    pub selected: Option<TrackedDuplex>,
    pub source_top_start: Option<usize>,
}
struct Operand {
    path: Vec<usize>,
    top_start: usize,
    tracked: TrackedDuplex,
}
fn summary(operand: &Operand) -> Result<Fragment, Error> {
    Ok(Fragment {
        path: operand.path.clone(),
        source_top_start: operand.top_start,
        duplex: operand.tracked.duplex.summary()?,
        modifications: operand.tracked.summary()?,
    })
}
pub(crate) fn simulate(
    source: &Molecule,
    tracked: TrackedDuplex,
    request: &Request,
    budget: &mut CleavageBudget,
) -> Result<Fresh, Error> {
    source.validate()?;
    if source.sequence.is_empty() {
        return Err(bad("empty source"));
    }
    tracked.validate()?;
    if source.sequence != tracked.top || source.topology != tracked.topology {
        return Err(bad(
            "actual tracked top/reference correspondence is unavailable",
        ));
    }
    if source.sequence.len() > 1_000_000 {
        return Err(Error::TooLarge);
    }
    let catalogue = catalog::builtin_catalog()?;
    request.validate_for(&catalogue)?;
    let prepared = prepare(&catalogue, request)?;
    let cited = prepared
        .iter()
        .flat_map(|stage| stage.actions.iter())
        .flat_map(|action| {
            action
                .heat_instruction
                .iter()
                .flat_map(|i| i.citations.iter())
                .chain(
                    action
                        .cleanup_guidance
                        .iter()
                        .flat_map(|g| g.citations.iter()),
                )
        })
        .map(|c| c.source.as_str())
        .collect::<std::collections::BTreeSet<_>>();
    let sources = catalogue
        .edition()
        .sources
        .iter()
        .filter(|source| cited.contains(source.id.as_str()))
        .collect::<Vec<_>>();
    let source_duplex = tracked.duplex.summary()?;
    bytes(
        &(request, &sources, &source_duplex),
        request.limits.max_report_bytes.saturating_sub(1024),
    )?;
    let sources = sources.into_iter().cloned().collect();
    let source_revision = source.revision();
    let source_state_revision = tracked.state_revision()?;
    let mut report = Report {
        engine_version:ENGINE_VERSION.into(),context_revision:context(&source_revision,&source_state_revision,request)?,
        source_revision,source_state_revision,source_duplex,sources,request:request.clone(),stages:Vec::new(),products:Vec::new(),complete:true,
        conditions_resolved:true,selected:None,materialized_bytes:0,cleavage_work:0,
        warnings:vec!["Complete cleavage remains a declared model. Fragment alternatives are not probabilities or isolated products; cleanup and exact heat instructions are explicit completion assumptions, not measured removal of enzyme activity. All surviving DNA is retained.".into()],
    };
    let initial_work = budget.used();
    let mut admission = DigestAdmission::new(request.limits.max_materialized_bytes)?;
    let mut pool = vec![Operand {
        path: Vec::new(),
        top_start: 0,
        tracked,
    }];
    for (stage_index, (stage, prepared)) in request.stages.iter().zip(prepared).enumerate() {
        let conditions = stage
            .conditions
            .as_ref()
            .map(|options| conditions::assess(&catalogue, &stage.selection, options))
            .transpose()?;
        report.conditions_resolved &= conditions
            .as_ref()
            .is_some_and(|e| e.documentary_status == conditions::EvidenceStatus::Known);
        let mut evidence = StageReport {
            stage_index,
            carried_enzyme_ids: prepared.carried,
            added_enzyme_ids: prepared.added,
            conditions,
            actions: prepared.actions,
            parents: Vec::new(),
        };
        let enzymes = if request.mode == Mode::AssumedComplete {
            Some(stage.selection.assumed_cleavage_enzymes(&catalogue)?)
        } else {
            None
        };
        let mut next = Vec::new();
        for operand in std::mem::take(&mut pool) {
            let mut parent = Parent {
                path: operand.path.clone(),
                state_revision: operand.tracked.state_revision()?,
                complete: false,
                products_determined: false,
                checked: None,
                products: Vec::new(),
            };
            if !report.complete {
                bytes(
                    &(&report, &evidence, &parent),
                    request.limits.max_report_bytes,
                )?;
                evidence.parents.push(parent);
                continue;
            }
            let maximum = request.limits.max_fragments.saturating_sub(next.len());
            let result = if let Some(enzymes) = &enzymes {
                tracked_duplex::digest_pool_with_budget(
                    &operand.tracked,
                    enzymes,
                    budget,
                    &mut admission,
                    maximum,
                )
            } else {
                let options = CheckedDigestOptions {
                    selection: stage.selection.clone(),
                    max_comparisons: 100_000_000,
                    max_sites: 4096,
                };
                tracked_duplex::checked_digest_pool_with_budget(
                    &operand.tracked,
                    &options,
                    budget,
                    &mut admission,
                    maximum,
                )
                .map(|mut checked| {
                    parent.complete = checked.complete;
                    parent.products_determined = checked.products_determined;
                    let fragments = std::mem::take(&mut checked.fragments);
                    parent.checked = Some(tracked_duplex::CheckedCleavageEvidence {
                        engine_version: checked.engine_version,
                        profile_version: checked.profile_version,
                        profile_revision: checked.profile_revision,
                        source_revision: checked.source_revision,
                        options: checked.options,
                        complete: checked.complete,
                        products_determined: checked.products_determined,
                        comparisons: checked.comparisons,
                        sites: checked.sites,
                        warnings: checked.warnings,
                        limits: checked.limits,
                    });
                    fragments
                })
            };
            match result {
                Ok(fragments) => {
                    if request.mode == Mode::AssumedComplete {
                        parent.complete = true;
                        parent.products_determined = true;
                    }
                    if !parent.complete || !parent.products_determined {
                        report.complete = false;
                        report.warnings.push(format!("Stage {} has unresolved/limited checked cleavage; the whole downstream pool is withheld.",stage_index+1));
                    } else {
                        for (fragment_index, fragment) in fragments.into_iter().enumerate() {
                            let mut path = operand.path.clone();
                            path.push(fragment_index);
                            let top_start = operand
                                .top_start
                                .checked_add(fragment.top_start)
                                .ok_or(Error::TooLarge)?
                                % source.sequence.len();
                            let child = Operand {
                                path,
                                top_start,
                                tracked: fragment.duplex,
                            };
                            parent.products.push(summary(&child)?);
                            next.push(child);
                        }
                    }
                }
                Err(Error::TooLarge) => {
                    report.complete = false;
                    report.warnings.push(format!("Stage {} exhausted the shared cleavage, pool or material-copy bound. Unexamined branches are not absent products.",stage_index+1));
                }
                Err(Error::Unsupported(reason)) => {
                    report.complete = false;
                    report.warnings.push(format!(
                        "Stage {} cannot establish a physical pool: {reason}",
                        stage_index + 1
                    ));
                }
                Err(error) => return Err(error),
            }
            // Borrowed aggregate admission precedes retaining this row. The
            // checked kernel's independently bounded temporary report is moved,
            // never cloned into one report per intermediate product.
            bytes(
                &(&report, &evidence, &parent),
                request.limits.max_report_bytes,
            )?;
            evidence.parents.push(parent);
        }
        bytes(&(&report, &evidence), request.limits.max_report_bytes)?;
        report.stages.push(evidence);
        if !report.complete {
            break;
        }
        pool = next;
    }
    let mut selected = None;
    let mut selected_start = None;
    if report.complete {
        for operand in &pool {
            let fragment = report
                .stages
                .last()
                .and_then(|stage| {
                    stage
                        .parents
                        .iter()
                        .flat_map(|parent| parent.products.iter())
                        .find(|fragment| fragment.path == operand.path)
                })
                .ok_or_else(|| bad("fresh final pool lacks its actual stage summary"))?;
            admission.charge(bytes(
                &(fragment, &operand.tracked),
                request.limits.max_materialized_bytes,
            )?)?;
            bytes(
                &(&report, fragment, &operand.tracked),
                request.limits.max_report_bytes.saturating_sub(64),
            )?;
            let product = Product {
                fragment: fragment.clone(),
                state: operand.tracked.clone(),
            };
            report.products.push(product);
        }
        if let Some(index) = pool
            .iter()
            .position(|operand| operand.path == request.selected_path)
        {
            report.selected = Some(index);
            let actual = pool.swap_remove(index);
            selected_start = Some(actual.top_start);
            selected = Some(actual.tracked);
        }
    }
    report.conditions_resolved &= report.stages.len() == request.stages.len();
    report.materialized_bytes = admission.used();
    report.cleavage_work = budget
        .used()
        .checked_sub(initial_work)
        .ok_or(Error::TooLarge)?;
    report.validate_documentary()?;
    Ok(Fresh {
        report,
        selected,
        source_top_start: selected_start,
    })
}
