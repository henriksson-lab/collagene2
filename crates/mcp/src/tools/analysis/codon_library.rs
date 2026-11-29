//! Source-bound finite mixture design; no sampling or physical stock promotion.
use crate::{
    server::{
        CollageneServer,
        response::{bad, bounded_json_limit, bounded_json_size, output},
    },
    session::references::DocumentRef,
};
use collagene_core::sequence::codon_library as native;
use rmcp::{
    ErrorData, handler::server::wrapper::Parameters, model::CallToolResult, tool, tool_router,
};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Query {
    pub document: DocumentRef,
    pub request: native::Request,
    pub position_start: usize,
    pub max_positions: usize,
    pub alternative_start: usize,
    pub max_alternatives: usize,
    pub oligo_start: usize,
    pub max_oligos: usize,
    pub oligo_format: native::ExportFormat,
}
#[tool_router(router=codon_library_router,vis="pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Design and inspect exact finite degenerate-codon mixtures on one immutable DNA source. Supply an explicit coding Location/frame/genetic code,1..20 ordered codon positions with requested amino-acid sets, Nnk/Nns/TwentyTwoC or explicit IUPAC pools, and a source-bound oligo window/orientation. Counts are exact decimal strings: distinct DNA unions, requested/off-target/stop coverage, positionwise residue signatures, pool overlaps and separately capped template oligos. Retains the exact code table and actual source calls, plus up to16 bounded exhaustive single-codon alternatives per position. No uniform mixture, sampling, expression, synthesis balance, PCR annealing or success probability is assumed. Returns bounded pages, complete JSON and actual CSV/TSV mixture-oligo artifact when the template roster fits. Does not mutate or install documents/material. Use SequenceDesign purpose when importing the exported oligo table; no annealing domain is declared."
    )]
    pub(crate) async fn design_codon_library(
        &self,
        Parameters(args): Parameters<Query>,
    ) -> Result<CallToolResult, ErrorData> {
        if !(1..=10).contains(&args.max_positions)
            || !(1..=16).contains(&args.max_alternatives)
            || args.alternative_start > 16
            || !(1..=20).contains(&args.max_oligos)
        {
            return Err(bad(
                "Choose position pages1..10, alternative pages1..16 and oligo pages1..20",
            ));
        }
        args.request.validate_shape().map_err(bad)?;
        let server = self.clone();
        self.compute(move|| {
            let source={let store=server.session.store.lock().unwrap();let source=store.document(&args.document)?;
                args.request.preflight(source).map_err(bad)?;
                bounded_json_size(&(source,&args.request),32<<20)?;
                source.clone()
            };
            let report=native::assess(&source,&args.request).map_err(bad)?;
            report.validate_request(&source,&args.request).map_err(bad)?;
            if args.position_start>report.positions.len() {return Err(bad("Position page exceeds the retained roster"));}
            let position_end=args.position_start.saturating_add(args.max_positions).min(report.positions.len());
            let positions=report.positions[args.position_start..position_end].iter().map(|row| {
                let alternative_start=args.alternative_start.min(row.alternatives.len());
                let end=alternative_start.saturating_add(args.max_alternatives).min(row.alternatives.len());
                json!({"intent":row.intent,"original_codon":row.original_codon,"original_residue":row.original_residue,
                    "source_calls":row.source_calls,"patterns":row.patterns,"coverage":row.coverage,
                    "alternatives_count":row.alternatives.len(),"alternative_start":args.alternative_start,"alternative_offset_outside_retained":args.alternative_start>row.alternatives.len(),"next_alternative_start":end,
                    "alternatives_done":end==row.alternatives.len(),"alternatives":&row.alternatives[alternative_start..end],
                    "alternatives_examined":row.alternatives_examined,"alternatives_complete":row.alternatives_complete})
            }).collect::<Vec<_>>();
            let (oligo_count,oligos,output_refusal)=match &report.output {
                native::OligoOutput::Available {oligos}=>{
                    if args.oligo_start>oligos.len(){return Err(bad("Oligo page exceeds the retained roster"));}
                    let end=args.oligo_start.saturating_add(args.max_oligos).min(oligos.len());
                    (oligos.len(),serde_json::to_value(&oligos[args.oligo_start..end]).map_err(bad)?,serde_json::Value::Null)
                }
                native::OligoOutput::Refused {required,limit}=>{
                    if args.oligo_start!=0 {return Err(bad("No oligo roster was materialized"));}
                    (0,json!([]),json!({"required_templates":required,"limit":limit}))
                }
            };
            let exported=if matches!(&report.output,native::OligoOutput::Available {..}) {Some(report.export(&source,&args.request,args.oligo_format).map_err(bad)?)} else {None};
            let mut summary=json!({"document":args.document,"engine_version":report.engine_version,"context_revision":report.context_revision,
                "report_revision":report.report_revision,"code":report.code,"sources":report.sources,"totals":report.totals,
                "position_count":report.positions.len(),"position_start":args.position_start,"next_position_start":position_end,"positions_done":position_end==report.positions.len(),"positions":positions,
                "oligo_count":oligo_count,"oligo_start":args.oligo_start,"next_oligo_start":args.oligo_start.saturating_add(args.max_oligos).min(oligo_count),"oligos_done":args.oligo_start.saturating_add(args.max_oligos)>=oligo_count,
                "oligos":oligos,"oligo_output_refusal":output_refusal,"alternatives_complete":report.alternatives_complete,
                "work_used":report.work_used,"work_scope":"codon membership evaluations and retained-alternative comparisons; not total runtime work",
                "statement":report.statement,"mutation":"none","oligo_purpose":"SequenceDesign"});
            bounded_json_size(&summary,512*1024-2048)?;
            // Both artifacts are bounded before either session publication.
            let text=bounded_json_limit(&report,native::MAX_REPORT_BYTES)?;
            if let Some(exported)=&exported {bounded_json_size(exported,native::MAX_REPORT_BYTES)?;}
            if let Some(exported)=exported {
                let (artifact,oligo_artifact)=server.session.paired_text_artifacts([
                    (text,"application/json","codon-library.json"),
                    (exported.text,match exported.format {native::ExportFormat::Csv=>"text/csv",native::ExportFormat::Tsv=>"text/tab-separated-values"},match exported.format {native::ExportFormat::Csv=>"codon-library-oligos.csv",native::ExportFormat::Tsv=>"codon-library-oligos.tsv"}),
                ])?;
                summary["artifact_id"]=json!(artifact);summary["oligo_artifact_id"]=json!(oligo_artifact);
                summary["oligo_export_revision"]=json!(exported.export_revision);
            }else {
                summary["artifact_id"]=json!(server.session.text_artifact(text,"application/json","codon-library.json")?);
                summary["oligo_artifact_id"]=serde_json::Value::Null;
            }
            output(summary)
        }).await
    }
}
