//! Immutable-source construct QC, assembly-standard and oligo-collection tools.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, output},
    },
    session::references::DocumentRef,
};
use collagene_core::cloning::{
    assembly::standards,
    pcr::{collection_binding, primers},
};
use collagene_core::construct_qc;
use collagene_model::Molecule;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::json;

fn default_page() -> usize {
    25
}
fn page(total: usize, start: usize, count: usize) -> Result<usize, ErrorData> {
    if !(1..=100).contains(&count) || start > total {
        return Err(bad(
            "page size must be 1..100 and offset cannot exceed the retained result count",
        ));
    }
    Ok(start.saturating_add(count).min(total))
}
/// Explicit bounded catalogue summaries or one exact full definition.
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StandardDiscoveryQuery {
    pub query: StandardDiscovery,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub enum StandardDiscovery {
    Page {
        start: usize,
        count: usize,
    },
    Profile {
        profile_id: String,
        profile_identity: String,
    },
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ConstructQcQuery {
    pub document: DocumentRef,
    pub options: construct_qc::Options,
    #[serde(default)]
    pub finding_start: usize,
    #[serde(default = "default_page")]
    pub max_findings: usize,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StandardAxis {
    pub id: String,
    pub document: DocumentRef,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StandardQuery {
    pub profile_id: String,
    pub profile_identity: String,
    pub phase_id: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, StandardAxis, 128>")]
    pub axes: Vec<StandardAxis>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, collagene_assembly_standards::input::Item, 128>"
    )]
    pub items: Vec<collagene_assembly_standards::input::Item>,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, collagene_assembly_standards::input::Context, 16>"
    )]
    pub contexts: Vec<collagene_assembly_standards::input::Context>,
    pub limits: collagene_assembly_standards::assessment::Limits,
    #[serde(default)]
    pub finding_start: usize,
    #[serde(default = "default_page")]
    pub max_findings: usize,
}
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct OligoCollectionQuery {
    pub document: DocumentRef,
    pub collection: collagene_oligo_binding::Collection,
    pub options: collagene_oligo_binding::Options,
    pub budget: collagene_oligo_binding::BudgetLimits,
    pub conditions: primers::ThermoConditions,
    #[serde(default)]
    pub hit_start: usize,
    #[serde(default = "default_page")]
    pub max_hits: usize,
}
/// Snapshot admission before owned copies. Scientific interpretation remains in
/// the core owners; repeated document references share this aggregate charge.
fn source_preflight(sources: &[&Molecule]) -> Result<(), ErrorData> {
    collagene_model::bounds::model_preflight(sources).map_err(bad)?;
    let mut bases = 0_usize;
    for source in sources {
        bases = bases
            .checked_add(source.sequence.len())
            .ok_or_else(|| bad("source snapshot size overflow"))?;
        if bases > crate::session::MAX_STORE_BYTES {
            return Err(bad(
                "source snapshots exceed the ordinary session byte bound",
            ));
        }
    }
    Ok(())
}

#[tool_router(router = design_checks_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Check declared construct structure against an exact immutable nucleotide document, annotations, genetic code and explicit source/revision-bound annotation/reference/fusion/junction assumptions, declared initiation-context patterns and optional bounded ORF scans. Returns paged coordinates/findings and a complete bounded JSON artifact. Pass/fail/indeterminate are individual structural checks, never expression, packaging, titre, experimental QC or annotation truth. No sequence edits or persistent writes."
    )]
    pub(crate) async fn check_construct_qc(
        &self,
        Parameters(args): Parameters<ConstructQcQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        page(usize::MAX, args.finding_start, args.max_findings)?;
        let server = self.clone();
        self.compute(move || {
            let molecule = {
                let store = server.session.store.lock().unwrap();
                let molecule = store.document(&args.document)?;
                args.options.validate(molecule).map_err(bad)?;
                source_preflight(&[molecule])?;
                molecule.clone()
            };
            let report = construct_qc::assess(&molecule, &args.options).map_err(bad)?;
            let end = page(report.findings.len(), args.finding_start, args.max_findings)?;
            let artifact_id = server.session.text_artifact(
                bounded_json_limit(&report, construct_qc::MAX_REPORT_BYTES)?,
                "application/json", "construct-qc.json",
            )?;
            output(json!({"document":args.document,"engine_version":report.engine_version,
                "context_revision":report.context_revision,"source_revision":report.source_revision,
                "annotations_revision":report.annotations_revision,"options_revision":report.options_revision,
                "references_revision":report.references_revision,"report_revision":report.report_revision,
                "finding_count":report.findings.len(),"finding_start":args.finding_start,
                "next_start":end,"done":end==report.findings.len(),
                "findings":&report.findings[args.finding_start..end],
                "counts":{"pass":report.findings.iter().filter(|f|f.verdict==construct_qc::Verdict::Pass).count(),
                    "fail":report.findings.iter().filter(|f|f.verdict==construct_qc::Verdict::Fail).count(),
                    "indeterminate":report.findings.iter().filter(|f|f.verdict==construct_qc::Verdict::Indeterminate).count(),
                    "informational":report.findings.iter().filter(|f|f.verdict==construct_qc::Verdict::Informational).count()},
                "statement":report.statement,"artifact_id":artifact_id,"persistence":"session only"}))
        }).await
    }

    #[tool(
        description = "Discover installed assembly-standard profiles using an explicit query. Page{start,count} returns 1..32 compact identity/scope/phase summaries and exact catalogue pins; Profile{profile_id,profile_identity} returns the full exact definition and source evidence. Use an advertised identity, not a floating name. No default query or implicit phase. Documentary sequence-format scope only; no assembly simulation, physical eligibility, whole-toolkit or host compliance."
    )]
    pub(crate) async fn list_assembly_standards(
        &self,
        Parameters(args): Parameters<StandardDiscoveryQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        match &args.query {
            StandardDiscovery::Page { count, .. } if !(1..=32).contains(count) => {
                return Err(bad("catalogue page count must be 1..32"));
            }
            StandardDiscovery::Profile {
                profile_id,
                profile_identity,
            } if profile_id.is_empty()
                || profile_id.len() > 128
                || profile_identity.len() != 64
                || !profile_identity
                    .bytes()
                    .all(|byte| byte.is_ascii_hexdigit()) =>
            {
                return Err(bad("full discovery requires an exact advertised identity"));
            }
            _ => {}
        }
        self.compute(move || {
            let profiles = standards::catalogue().map_err(bad)?;
            if profiles.len() > standards::MAX_CATALOGUE_PROFILES {
                return Err(bad("assembly-standard catalogue exceeds its discovery bound"));
            }
            let authority = "Installed documentary sequence-format profiles only; no experimental success or complete-standard compliance";
            let response = match args.query {
                StandardDiscovery::Page { start, count } => {
                    if start > profiles.len() {
                        return Err(bad("catalogue offset exceeds installed profile count"));
                    }
                    let end = start.saturating_add(count).min(profiles.len());
                    let page = profiles[start..end].iter().map(|profile| {
                        json!({
                            "profile_id": profile.profile_id,
                            "profile_identity": profile.profile_identity,
                            "name": profile.name,
                            "scope": profile.scope,
                            "definition_revision": profile.definition.revision,
                            "catalog_pin": profile.catalog_pin,
                            "phase_ids": profile.definition.phases.iter()
                                .map(|phase| phase.id.as_str()).collect::<Vec<_>>(),
                        })
                    }).collect::<Vec<_>>();
                    json!({
                        "profile_count": profiles.len(),
                        "start": start,
                        "next_start": end,
                        "done": end == profiles.len(),
                        "profiles": page,
                        "authority": authority,
                    })
                }
                StandardDiscovery::Profile { profile_id, profile_identity } => {
                    let profile = profiles.iter().find(|profile| {
                        profile.profile_id == profile_id
                            && profile.profile_identity == profile_identity
                    }).ok_or_else(|| bad("profile identity is not currently advertised"))?;
                    json!({
                        "profile_count": profiles.len(),
                        "profile": profile,
                        "authority": authority,
                    })
                }
            };
            bounded_json_limit(&response, 512 * 1024)?;
            output(response)
        }).await
    }

    #[tool(
        description = "Check explicitly declared items and contexts against one exact discovered assembly-standard profile identity and required phase. Each immutable source axis is retained once; items reference axis IDs and explicit forward intervals/orientation/body offsets. Contexts explicitly declare their class, actual axis, interval, orientation and item IDs; circular layout is never inferred from labels or equal DNA. Returns paged typed findings, native mapped source intervals, phase-specific successors and full bounded JSON evidence. Only the selected phase scope is checked; no physical assembly, function, full toolkit compliance, edits or persistence."
    )]
    pub(crate) async fn check_assembly_standard(
        &self,
        Parameters(args): Parameters<StandardQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        page(usize::MAX, args.finding_start, args.max_findings)?;
        collagene_core::encoding::bounded_json::preflight(&args, 16 * 1024 * 1024).map_err(bad)?;
        if args.axes.len() > 128 || args.items.len() > 128 || args.contexts.len() > 16 {
            return Err(bad("at most 128 axes/items and 16 explicit contexts"));
        }
        let server = self.clone();
        self.compute(move || {
            let axes = {
                let store = server.session.store.lock().unwrap();
                let sources = args.axes.iter().map(|axis| store.document(&axis.document))
                    .collect::<Result<Vec<_>, _>>()?;
                source_preflight(&sources)?;
                // Borrowed aggregate admission before snapshots are cloned. The
                // tuple includes the query and every source, with 64 KiB reserved
                // for the native request's field/axis framing (at most 128 axes).
                collagene_core::encoding::bounded_json::preflight(
                    &(&args,&sources),16*1024*1024-64*1024,
                ).map_err(bad)?;
                let bases = sources.iter().try_fold(0usize, |n, molecule| {
                    n.checked_add(molecule.sequence.len()).ok_or_else(|| bad("axis size overflow"))
                })?;
                if bases > 2_000_000 {
                    return Err(bad("standard axes exceed the aggregate 2 million base bound"));
                }
                args.axes.iter().zip(sources).map(|(axis, molecule)| standards::SourceAxis {
                    id: axis.id.clone(), molecule: molecule.clone(),
                }).collect()
            };
            let request = standards::Request {
                profile_id: args.profile_id, profile_identity: args.profile_identity,
                phase_id: args.phase_id, axes, items: args.items, contexts: args.contexts,
                limits: args.limits,
            };
            let report = standards::assess(&request).map_err(bad)?;
            let end = page(report.evaluation.assessment.findings.len(), args.finding_start, args.max_findings)?;
            let mut findings = Vec::with_capacity(end - args.finding_start);
            for (offset, finding) in report.evaluation.assessment.findings[args.finding_start..end].iter().enumerate() {
                let source_spans = report.map_finding(args.finding_start + offset).map_err(bad)?;
                findings.push(json!({"finding":finding,"source_spans":source_spans}));
            }
            let artifact_id = server.session.text_artifact(
                bounded_json_limit(&report, standards::MAX_REPORT_BYTES)?,
                "application/json", "assembly-standard.json",
            )?;
            output(json!({"engine_version":report.evaluation.engine_version,"context_revision":report.evaluation.context_revision,
                "profile":report.profile,"phase_id":report.evaluation.assessment.phase_id,
                "sources":report.evaluation.sources,"axes":args.axes,"input":report.evaluation.assessment.input,
                "report_revision":report.evaluation.report_revision,"assessment_revision":report.evaluation.assessment.request_revision,
                "outcome":report.evaluation.assessment.outcome,"complete":report.evaluation.assessment.complete,
                "violations_observed":report.evaluation.assessment.violations_observed,
                "indeterminate_observed":report.evaluation.assessment.indeterminate_observed,
                "advisories_observed":report.evaluation.assessment.advisories_observed,
                "budgets_hit":report.evaluation.assessment.budgets_hit,
                "finding_count":report.evaluation.assessment.findings.len(),"finding_start":args.finding_start,
                "next_start":end,"done":end==report.evaluation.assessment.findings.len(),"findings":findings,
                "successors":report.evaluation.successors,"artifact_id":artifact_id,"persistence":"session only",
                "authority":report.evaluation.assessment.authority}))
        }).await
    }

    #[tool(
        description = "Search a declared bounded oligo collection against one exact immutable source document using the embedded ungapped 3-prime-anchored annealing-suffix model. Returns paged original-coordinate footprints and score/mismatch/certainty evidence, native work/completeness limits, explicit solution conditions, separate annealing/whole-oligo thermodynamics and full JSON artifact. Perfect-duplex Tm uses the explicit sodium or mixed-ion model and retains its applicability and correction evidence. The single internal DNA-mismatch model supports only sodium at pH7 with two distinct equal-concentration strands; mixed-ion mismatches remain unavailable. Declared tails stay separate; unsupported mismatch/ambiguous thermodynamics are unavailable, never silent perfect matches. Whole-oligo Tm is a hypothetical perfect duplex, not actual binding; no PCR, kinetics, calibrated probability, sequence edits or persistence."
    )]
    pub(crate) async fn search_oligo_collection(
        &self,
        Parameters(args): Parameters<OligoCollectionQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        page(usize::MAX, args.hit_start, args.max_hits)?;
        args.collection.validate().map_err(bad)?;
        args.options.validate().map_err(bad)?;
        let server = self.clone();
        self.compute(move || {
            let source = {
                let store = server.session.store.lock().unwrap();
                let source = store.document(&args.document)?;
                source_preflight(&[source])?;
                source.clone()
            };
            let request = collection_binding::Request {source,collection:args.collection,options:args.options,budget:args.budget,conditions:args.conditions};
            let report = collection_binding::assess(&request).map_err(bad)?;
            let end = page(report.search.hits.len(),args.hit_start,args.max_hits)?;
            let hits = report.search.hits[args.hit_start..end].iter().enumerate().map(|(page_index,hit)| {
                let index = args.hit_start + page_index;
                let thermodynamics = report.thermodynamics.iter().find(|t|t.hit_index==index);
                json!({"hit_index":index,"oligo_index":hit.oligo_index,"oligo_id":hit.oligo_id,
                    "orientation":hit.orientation,"three_prime_source_position":hit.three_prime_source_position,
                    "source_start":hit.source_start,"length":hit.length,"crosses_origin":hit.crosses_origin,
                    "declared_tail_length":hit.declared_tail_length,"extra_unpaired_length":hit.extra_unpaired_length,
                    "annealing_start":hit.annealing_start,"minimum_mismatches":hit.minimum_mismatches,
                    "maximum_mismatches":hit.maximum_mismatches,"minimum_score":hit.minimum_score,
                    "maximum_score":hit.maximum_score,"three_prime_certain":hit.three_prime_certain,
                    "three_prime_possible":hit.three_prime_possible,"certainly_admissible":hit.certainly_admissible,
                    "score_scope":hit.score_scope,"thermodynamics":thermodynamics})
            }).collect::<Vec<_>>();
            let artifact_id = server.session.text_artifact(bounded_json_limit(&report,collection_binding::MAX_REPORT_BYTES)?,"application/json","oligo-collection-binding.json")?;
            output(json!({"document":args.document,"engine_version":report.engine_version,
                "context_revision":report.context_revision,"source_revision":report.source_revision,
                "report_revision":report.report_revision,"collection_hash":report.search.collection_hash,
                "options_hash":report.search.options_hash,"source_content_hash":report.search.source_content_hash,
                "model":report.search.model,"complete":report.search.complete,"conditions":report.conditions,
                "search_engine_version":report.search.engine_version,
                "budget_limits":report.search.budget_limits,"budget_before":report.search.budget_before,
                "budget_after":report.search.budget_after,"hit_count":report.search.hits.len(),
                "oligo_count":report.search.oligos.len(),
                "oligo_progress":report.search.oligos.iter().take(100).collect::<Vec<_>>(),
                "oligo_progress_truncated":report.search.oligos.len()>100,
                "hit_start":args.hit_start,"next_start":end,"done":end==report.search.hits.len(),
                "hits":hits,"warnings":report.warnings,"artifact_id":artifact_id,"persistence":"session only",
                "authority":"Sequence search and explicitly scoped perfect-duplex or isolated internal mismatch equilibrium thermodynamics; no PCR extension, experimental binding, calibrated probability or cloning success"}))
        }).await
    }
}
