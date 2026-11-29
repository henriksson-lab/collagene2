//! Immutable source/independent-target access to native prime-guide geometry.
use crate::{
    server::{
        CollageneServer, EmptyRequest,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::DocumentRef,
};
use collagene_core::sequence::crispr::{
    design_export::{DesignKind, ExportFormat},
    prime_editing as native,
};
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub source: DocumentRef,
    pub target: DocumentRef,
    pub request: native::Request,
    pub origin_start: usize,
    pub max_origins: usize,
    pub format: ExportFormat,
}
fn metadata(format: ExportFormat) -> (&'static str, &'static str) {
    match format {
        ExportFormat::Json => ("application/json", "prime-guide.json"),
        ExportFormat::RnaFasta => ("text/plain", "prime-guide-rna.fasta"),
        ExportFormat::DnaFasta => ("text/plain", "prime-guide-dna-encoding.fasta"),
        ExportFormat::Csv => ("text/csv", "prime-guide-dna-encoding.csv"),
        ExportFormat::Tsv => ("text/tab-separated-values", "prime-guide-dna-encoding.tsv"),
        ExportFormat::Html => ("text/html", "prime-guide.html"),
        ExportFormat::Pdf => ("application/pdf", "prime-guide.pdf"),
    }
}
#[tool_router(router = prime_editing_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Discover exact installed prime-guide reference geometry profiles and source-backed scaffold facts. Returns profile pins, exact guide-profile association, declared H840A nick offset, scaffold RNA and primary citations. Structural sequence facts do not establish catalytic activity. No efficiency, repair, PE3 secondary nick or physical product is implied."
    )]
    pub(crate) async fn list_prime_editing_profiles(
        &self,
        Parameters(_): Parameters<EmptyRequest>,
    ) -> Result<CallToolResult, ErrorData> {
        let profiles = native::profiles().map_err(bad)?;
        bounded_json_size(&profiles, 128 << 10)?;
        output(json!({
            "engine_version": native::ENGINE_VERSION, "profiles": profiles,
            "limits": {"request_bytes": native::MAX_REQUEST_BYTES, "report_bytes": native::MAX_REPORT_BYTES, "rna_bases": native::MAX_RNA_BASES, "work": native::MAX_WORK},
            "statement": native::STATEMENT,
        }))
    }
    #[tool(
        description = "Design a conditional prime-guide RNA on an immutable source and independent target using the exact selected SpCas9 guide, pinned prime profile, literal reference edit and explicit PBS/RTT/post-edit homology lengths. Returns individual literal checks including target mismatch, declared nick geometry, spacer-scaffold-RTT-PBS components and paged native origins. Complete JSON and requested native RNA/DNA FASTA, SequenceDesign CSV/TSV, HTML or PDF export publish atomically. RNA retains U; DNA encodings have no Primer/annealing authority. No document, material, physical nick or repair product is created; no editing-efficiency or success probability."
    )]
    pub(crate) async fn design_prime_guide(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        if !(1..=100).contains(&args.max_origins) {
            return Err(bad("Choose an origin page size1..100"));
        }
        if args.source.id == args.target.id && args.source.revision == args.target.revision {
            return Err(bad("Choose a separate independent target"));
        }
        let server = self.clone();
        self.compute(move || {
            let (source, target) = {
                let store = server.session.store.lock().unwrap();
                let source = store.document(&args.source)?;
                let target = store.document(&args.target)?;
                args.request.preflight(source, target).map_err(bad)?;
                bounded_json_size(&(source, target, &args.request), 32 << 20)?;
                (source.clone(), target.clone())
            };
            let report = native::assess(&source, &target, &args.request).map_err(bad)?;
            report
                .validate_request(&source, &target, &args.request)
                .map_err(bad)?;
            if args.origin_start > report.rna.len() {
                return Err(bad("Origin page exceeds the actual RNA"));
            }
            let end = args
                .origin_start
                .saturating_add(args.max_origins)
                .min(report.rna.len());
            let origins = report.components.iter().flat_map(|component| {
                        component.origins.iter().enumerate().map(move |(offset, origin)| json!({
                            "rna_index": component.start + offset, "component": component.kind, "origin": origin,
                        }))
                    }).skip(args.origin_start).take(end - args.origin_start).collect::<Vec<_>>();
            let components = report
                .components
                .iter()
                .map(|component| {
                    json!({
                        "kind": component.kind, "start": component.start, "end": component.end,
                        "rna": &report.rna[component.start..component.end],
                    })
                })
                .collect::<Vec<_>>();
            let exported = report
                .export(&source, &target, &args.request, args.format)
                .map_err(bad)?;
            let export_context =
                native::export_revision(&source, &target, &args.request, args.format).map_err(bad)?;
            exported.validate_binding(&export_context).map_err(bad)?;
            let (mime, filename) = metadata(args.format);
            if exported.kind != DesignKind::PrimeGuide
                || exported.mime != mime
                || exported.filename != filename
            {
                return Err(bad("Native prime export kind/metadata changed"));
            }
            let mut summary = json!({
                "source": args.source, "target": args.target, "context_revision": report.context_revision,
                "report_revision": report.report_revision, "profile": report.profile.pin,
                "checks": report.checks, "nick": report.nick, "components": components,
                "rna_length": report.rna.len(), "origin_start": args.origin_start, "next_origin_start": end,
                "origins_done": end == report.rna.len(), "origins": origins, "work_used": report.work_used,
                "statement": report.statement, "format": args.format, "export_context_revision": export_context,
                "export_revision": exported.export_revision, "mutation": "none", "physical_product_created": false,
            });
            bounded_json_size(&summary, 512 * 1024 - 2048)?;
            let text = if args.format == ExportFormat::Json {
                String::from_utf8(exported.bytes.clone()).map_err(bad)?
            } else {
                bounded_json_limit(&report, native::MAX_REPORT_BYTES)?
            };
            let (artifact, export) = server.session.scientific_export_artifacts(
                text,
                "prime-guide.json",
                exported.bytes,
                mime,
                filename,
            )?;
            summary["artifact_id"] = json!(artifact);
            summary["export_artifact_id"] = json!(export);
            output(summary)
        }).await
    }
}
