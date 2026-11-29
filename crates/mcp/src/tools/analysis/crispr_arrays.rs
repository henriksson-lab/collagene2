//! Explicit ordered array occurrences on immutable reference roles.
use crate::{
    server::{
        CollageneServer, EmptyRequest,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::DocumentRef,
};
use collagene_core::sequence::crispr::{
    ReferenceBorrow, ReferenceInput, arrays as native,
    design_export::{DesignKind, ExportFormat},
};
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::json;
#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Source {
    pub id: String,
    pub document: DocumentRef,
}
#[derive(Clone, Debug, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub sources: Vec<Source>,
    pub request: native::Request,
    pub row_start: usize,
    pub max_rows: usize,
    pub component_start: usize,
    pub max_components: usize,
    pub format: ExportFormat,
}
fn metadata(format: ExportFormat) -> (&'static str, &'static str) {
    match format {
        ExportFormat::Json => ("application/json", "crispr-array.json"),
        ExportFormat::RnaFasta => ("text/plain", "crispr-array-rna.fasta"),
        ExportFormat::DnaFasta => ("text/plain", "crispr-array-dna-encoding.fasta"),
        ExportFormat::Csv => ("text/csv", "crispr-array-dna-encoding.csv"),
        ExportFormat::Tsv => ("text/tab-separated-values", "crispr-array-dna-encoding.tsv"),
        ExportFormat::Html => ("text/html", "crispr-array.html"),
        ExportFormat::Pdf => ("application/pdf", "crispr-array.pdf"),
    }
}
#[tool_router(router = crispr_arrays_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Discover pinned source-backed CRISPR array architectures. Current profile is explicit AsCpf1 array1: the exact 19nt repeat before each 23nt spacer, no terminal repeat. Returns exact source facts/citations and guide-profile association. Architecture does not establish processing, expression, activity, specificity or a physical construct."
    )]
    pub(crate) async fn list_crispr_array_profiles(
        &self,
        Parameters(_): Parameters<EmptyRequest>,
    ) -> Result<CallToolResult, ErrorData> {
        let profiles = native::profiles().map_err(bad)?;
        bounded_json_size(&profiles, 128 << 10)?;
        output(
            json!({"engine_version":native::ENGINE_VERSION,"profiles":profiles,"statement":native::STATEMENT,"limits":{"guides":native::MAX_GUIDES,"request_bytes":native::MAX_REQUEST_BYTES,"report_bytes":native::MAX_REPORT_BYTES,"source_bytes":native::MAX_SOURCE_BYTES,"source_bases":native::MAX_SOURCE_BASES}}),
        )
    }
    #[tool(
        description = "Assess an explicitly ordered CRISPR array from immutable named source DocumentRefs and exact selected source-bound guide occurrences. Repeated guides remain separate occurrences; sources must exactly match used roles. Returns paged rows and components with native source-call positions, complete JSON evidence and requested native export, atomically. Unsupported/uncertain occurrences stay at their original indices and suppress the entire sequence; diagnostic JSON/HTML/PDF remain available, while sequence/table export refuses. RNA retains U; DNA tables are SequenceDesign, never proven PCR primers. No source mutation, vector, promoter, terminator or physical material is created; processing and activity remain unassessed."
    )]
    pub(crate) async fn design_crispr_array(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        if args.sources.is_empty()
            || args.sources.len() > native::MAX_GUIDES
            || !(1..=64).contains(&args.max_rows)
            || !(1..=64).contains(&args.max_components)
        {
            return Err(bad("Choose bounded source and row/component page rosters"));
        }
        args.request.validate_shape().map_err(bad)?;
        bounded_json_size(&args, native::MAX_REQUEST_BYTES + 64 * 1024)?;
        let server = self.clone();
        self.compute(move || {
            let sources: Vec<ReferenceInput> = {
                let store = server.session.store.lock().unwrap();
                let borrowed = args
                    .sources
                    .iter()
                    .map(|source| {
                        Ok(ReferenceBorrow {
                            id: &source.id,
                            molecule: store.document(&source.document)?,
                            build: None,
                            accession: None,
                        })
                    })
                    .collect::<Result<Vec<_>, ErrorData>>()?;
                native::preflight(&borrowed, &args.request).map_err(bad)?;
                // All roles/models/actual aggregate bytes have passed admission.
                borrowed
                    .iter()
                    .map(|source| ReferenceInput {
                        id: source.id.into(),
                        molecule: source.molecule.clone(),
                        build: None,
                        accession: None,
                    })
                    .collect()
            };
            let borrowed = sources
                .iter()
                .map(|source| ReferenceBorrow {
                    id: &source.id,
                    molecule: &source.molecule,
                    build: None,
                    accession: None,
                })
                .collect::<Vec<_>>();
            let report = native::assess(&borrowed, &args.request).map_err(bad)?;
            report
                .validate_request(&borrowed, &args.request)
                .map_err(bad)?;
            let components = report
                .output
                .as_ref()
                .map_or(&[][..], |output| output.components.as_slice());
            if args.row_start > report.rows.len() || args.component_start > components.len() {
                return Err(bad("Array page exceeds the actual retained roster"));
            }
            let row_end = args
                .row_start
                .saturating_add(args.max_rows)
                .min(report.rows.len());
            let component_end = args
                .component_start
                .saturating_add(args.max_components)
                .min(components.len());
            let page = match &report.output {
                Some(output) => components[args.component_start..component_end]
                    .iter()
                    .map(|component| json!({
                        "occurrence_index": component.occurrence_index,
                        "kind": component.kind,
                        "start": component.start,
                        "end": component.end,
                        "rna": &output.rna[component.start..component.end],
                        "source_calls": component.source_calls,
                    }))
                    .collect::<Vec<_>>(),
                None => vec![],
            };
            let exported = report
                .export(&borrowed, &args.request, args.format)
                .map_err(bad)?;
            let context = native::export_revision(&borrowed, &args.request, args.format).map_err(bad)?;
            exported.validate_binding(&context).map_err(bad)?;
            let (mime, filename) = metadata(args.format);
            if exported.kind != DesignKind::CrisprArray
                || exported.mime != mime
                || exported.filename != filename
            {
                return Err(bad("Native array export kind/metadata changed"));
            }
            let mut summary = json!({
                "engine_version":report.engine_version,"context_revision":report.context_revision,"report_revision":report.report_revision,
                "profile":report.profile.pin,"sources":args.sources.iter().map(|source|json!({"id":source.id,"document":source.document})).collect::<Vec<_>>(),
                "source_collection_revision":report.source_collection_revision,"constructable_sequence":report.output.is_some(),
                "row_start":args.row_start,"next_row_start":row_end,"rows_done":row_end==report.rows.len(),"total_rows":report.rows.len(),"rows":&report.rows[args.row_start..row_end],
                "component_start":args.component_start,"next_component_start":component_end,"components_done":component_end==components.len(),"total_components":components.len(),"components":page,
                "rna_length":report.output.as_ref().map(|output|output.rna.len()),"work_used":report.work_used,"statement":report.statement,
                "format":args.format,"export_context_revision":context,"export_revision":exported.export_revision,"mutation":"none","physical_product_created":false,
            });
            bounded_json_size(&summary, 512 * 1024 - 2048)?;
            let text = if args.format == ExportFormat::Json {
                String::from_utf8(exported.bytes.clone()).map_err(bad)?
            } else {
                bounded_json_limit(&report, native::MAX_REPORT_BYTES)?
            };
            let (artifact, export) = server.session.scientific_export_artifacts(
                text,
                "crispr-array.json",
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
