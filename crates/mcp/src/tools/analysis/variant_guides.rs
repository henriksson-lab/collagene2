//! Native assessment over the actual immutable VCF/BCF collection.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::{DocumentRef, EvidenceRef},
};
use collagene_core::{review::variants::guides as native, sequence::crispr};
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::json;

#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Source {
    pub id: String,
    pub document: DocumentRef,
    /// Documentary declarations, never proof of reference-build identity.
    pub build: Option<String>,
    pub accession: Option<String>,
}
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub collection: EvidenceRef,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Source, 64>")]
    pub references: Vec<Source>,
    pub request: native::Request,
    pub context_start: usize,
    pub max_contexts: usize,
}
#[tool_router(router = variant_guides_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Assess a supplied VCF/BCF collection roster for guide/PAM and selected-context/reference-record mismatch/bulge matches. References are exact immutable DocumentRefs with explicit contig/window coordinate mapping. Choose independent ALT contexts or fully phased sample GT contexts; explicit PS is conservative, optional implicit phase is contig-local VCF convention. Missing/unphased/overlapping/symbolic calls remain unsupported, never REF or invented haplotypes. Same-locus other-allele matches are not automatically undesirable genomic off-targets. Returns paged contexts/guides, actual work/reservation counters and a complete bounded JSON artifact/export. No whole-genome completeness, build confirmation, external aligner, edit, physical cleavage or efficiency claim."
    )]
    pub(crate) async fn assess_variant_guide_batch(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        args.request.validate().map_err(bad)?;
        if args.references.is_empty()
            || args.references.len() > 64
            || !(1..=8).contains(&args.max_contexts)
            || args.context_start > args.request.limits.max_contexts
            || args.references.len() != args.request.mappings.len()
        {
            return Err(bad(
                "Select 1..64 exact source references and a context page of 1..8",
            ));
        }
        let mut source_ids = std::collections::BTreeSet::new();
        for source in &args.references {
            let mapping = args
                .request
                .mappings
                .iter()
                .find(|m| m.id == source.id)
                .ok_or_else(|| bad("Source role has no explicit native mapping"))?;
            if !source_ids.insert(source.id.as_str())
                || source.document.revision != mapping.expected_reference_revision
            {
                return Err(bad("Repeated source role or mismatched source revision"));
            }
        }
        bounded_json_size(&args, native::MAX_REQUEST_BYTES + (256 << 10))?;
        let server = self.clone();
        self.compute(move || {
            let (collection, references) = {
                let store = server.session.store.lock().unwrap();
                let collection = store.variants(&args.collection)?;
                if collection.source_blake3() != args.request.source_blake3 {
                    return Err(bad("Actual collection and requested collection hash differ"));
                }
                let borrowed = args.references.iter().map(|source| {
                    store.document(&source.document).map(|molecule| (source, molecule))
                }).collect::<Result<Vec<_>, _>>()?;
                let molecules = borrowed.iter().map(|(_, molecule)| *molecule).collect::<Vec<_>>();
                collagene_model::bounds::model_preflight(&molecules).map_err(bad)?;
                let admission = borrowed.iter().map(|(source, molecule)| {
                    (&source.id, molecule, &source.build, &source.accession)
                }).collect::<Vec<_>>();
                bounded_json_size(&admission, 32 << 20)?;
                let mut bases = 0usize;
                for (_, molecule) in &borrowed {
                    bases = bases.checked_add(molecule.sequence.len()).filter(|n| *n <= 20_000_000)
                        .ok_or_else(|| bad("Aggregate supplied reference bases exceed 20M"))?;
                }
                let references = borrowed.into_iter().map(|(source, molecule)| {
                    crispr::ReferenceInput {
                        id: source.id.clone(),
                        molecule: molecule.clone(),
                        build: source.build.clone(),
                        accession: source.accession.clone(),
                    }
                }).collect::<Vec<_>>();
                (collection, references)
            };
            let context = native::revision(&references, &args.request).map_err(bad)?;
            let report = native::assess(&collection, &references, &args.request).map_err(bad)?;
            report.validate_request(&references, &args.request).map_err(bad)?;
            if args.context_start > report.contexts.len() {
                return Err(bad("Context offset exceeds retained contexts"));
            }
            let end = args.context_start.saturating_add(args.max_contexts).min(report.contexts.len());
            let contexts = report.contexts[args.context_start..end].iter().map(|row| {
                let guides = row.guides.as_ref().map(|g| g.candidates.iter().take(4).collect::<Vec<_>>());
                json!({
                    "id": row.id,
                    "request_index": row.request_index,
                    "mapping_id": row.mapping_id,
                    "haplotype_index": row.haplotype_index,
                    "phase": row.phase,
                    "calls": row.calls,
                    "state": row.state,
                    "reference_start": row.reference_start,
                    "reference_end": row.reference_end,
                    "context_bases": row.sequence.len(),
                    "segments": row.segments,
                    "replaced_reference": row.replaced_reference,
                    "guide_count": row.guides.as_ref().map_or(0, |g| g.candidates.len()),
                    "guide_search_complete": row.guides.as_ref().is_some_and(|g| g.complete),
                    "guides": guides,
                    "guide_preview_truncated": row.guides.as_ref().is_some_and(|g| g.candidates.len() > 4),
                })
            }).collect::<Vec<_>>();
            let screening = report.screenings.iter().take(8).map(|screening| {
                let hits = screening.report.hits.iter().take(4).map(|hit| {
                    json!({
                        "id": hit.id,
                        "reference_index": hit.reference_index,
                        "guide_positions": hit.guide_positions,
                        "pam_positions": hit.pam_positions,
                        "reverse": hit.reverse,
                        "min_mismatches": hit.min_mismatches,
                        "max_mismatches": hit.max_mismatches,
                        "pam_sequence": hit.pam_sequence,
                        "pam_certain": hit.pam_certain,
                        "definite": hit.definite,
                        "alignment_complete": hit.alignment.complete,
                        "alignment_count": hit.alignment.alignments.len(),
                        "alignment_paths_in_full_artifact": true,
                    })
                }).collect::<Vec<_>>();
                json!({
                    "context_id": screening.context_id,
                    "guide_id": screening.guide_id,
                    "domain": screening.domain,
                    "reference_count": screening.report.references.len(),
                    "hit_count": screening.report.hits.len(),
                    "complete": screening.report.complete,
                    "hits": hits,
                    "hit_preview_truncated": screening.report.hits.len() > 4,
                    "limits": screening.report.limits,
                })
            }).collect::<Vec<_>>();
            let mut summary = json!({
                "collection": args.collection,
                "references": args.references,
                "context_revision": context,
                "report_revision": report.report_revision,
                "complete": report.complete,
                "requested_contexts": report.requested_contexts,
                "expected_context_occurrences": report.expected_context_occurrences,
                "emitted_contexts": report.emitted_contexts,
                "context_counts": report.context_counts,
                "assessed_contexts": report.assessed_contexts,
                "unsupported_contexts": report.unsupported_contexts,
                "limited_contexts": report.limited_contexts,
                "omitted_context_occurrences": report.omitted_context_occurrences,
                "work": report.work,
                "limits": report.limits,
                "notices": report.notices,
                "context_start": args.context_start,
                "next_start": end,
                "context_page_complete": end == report.contexts.len(),
                "contexts": contexts,
                "screening_count": report.screenings.len(),
                "screening_preview": screening,
                "screening_preview_truncated": report.screenings.len() > 8,
                "whole_genome_coverage": false,
                "measured_haplotype_claim": false,
                "physical_material_authority": false,
            });
            bounded_json_size(&summary, 1024 * 1024 - 1024)?;
            let artifact = server.session.text_artifact(
                bounded_json_limit(&report, native::MAX_REPORT_BYTES)?,
                "application/json",
                "variant-guide-batch.json",
            )?;
            summary["artifact_id"] = json!(artifact);
            output(summary)
        }).await
    }
}
