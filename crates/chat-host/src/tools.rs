//! Small model-facing requests over the existing native MCP owners.
//! Document identity, resource limits and ordinary defaults are supplied here.
use collagene_core::{
    cloning::pcr::primers::{self, design::PrimerSearchSettings},
    sequence::{
        analysis::Primer,
        search::{SearchMode, SearchOptions},
        translation,
    },
    tracks::view::{KnownCdsPolicy, SelectedTranslation, TrackOptions},
};
use serde::{Deserialize, de::DeserializeOwned};
use serde_json::{Value, json};

pub const BASIC_TOOLS: &[&str] = &[
    "plan_construct",
    "search_document",
    "view_tracks",
    "read_sequence_region",
    "translate_cds",
    "translate_sequence",
    "lookup_enzyme_catalog",
    "inspect_restriction",
    "read_artifact",
];

/// Tools whose model-facing source alias is resolved by the owning session.
pub(crate) fn document_scoped(name: &str) -> bool {
    matches!(
        name,
        "search_document"
            | "view_tracks"
            | "inspect_restriction"
            | "read_sequence_region"
            | "translate_cds"
            | "translate_sequence"
            | "find_orfs"
            | "resolve_primer"
            | "analyze_primer"
            | "design_primers"
            | "simulate_pcr"
            | "simulate_end_repair"
    )
}
fn integer(description: &str, minimum: usize, maximum: usize) -> Value {
    json!({"type":"integer","description":description,"minimum":minimum,"maximum":maximum})
}
fn text(description: &str, maximum: usize) -> Value {
    json!({"type":"string","description":description,"maxLength":maximum})
}
fn boolean(description: &str) -> Value {
    json!({"type":"boolean","description":description})
}
fn choice(values: &[&str]) -> Value {
    json!({"type":"string","enum":values})
}
fn dna(description: &str) -> Value {
    json!({"type":"string","description":description,"maxLength":200,"pattern":"^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]*$"})
}
fn primer_schema() -> Value {
    json!({"type":"object","properties":{"annealing":dna("Explicit 3′ annealing domain, 5′→3′; do not guess the split."),"tail":dna("Optional 5′ extension, written 5′→3′."),"name":text("Short primer name; optional.",64)},"required":["annealing"],"additionalProperties":false})
}

/// The shape is MCP's ordinary definition shape; the provider owns its conversion.
/// No unknown tool falls back to an unbounded or document-bearing native schema.
pub fn definition(name: &str, native: &Value) -> Result<Value, String> {
    if native["name"].as_str() != Some(name) {
        return Err("Chat definition does not match its native tool.".into());
    }
    if name == "plan_construct" {
        let mut schema = serde_json::to_value(schemars::schema_for!(
            collagene_core::planning::construct::Request
        ))
        .map_err(|error| error.to_string())?;
        if let Some(object) = schema.as_object_mut() {
            object.remove("$schema");
            object.remove("title");
        }
        return Ok(json!({"name":name,
            "description":"First tool for cloning design. For deletion between annotations use region kind between_features with upstream/downstream feature indices: native code computes the gap. Empty edit insert deletes its region. Native code generates steps/primers and attaches the workflow to the answer; do not read raw workflow artifacts. Unresolved results stay unverified.",
            "inputSchema":schema}));
    }
    let (description, mut properties, required) = match name {
        "list_documents" => (
            "List the documents explicitly available in this chat.",
            json!({}),
            vec![],
        ),
        "search_document" => (
            "Find sequence, annotations, primers or catalog restriction sites in the selected source. Coordinates are zero-based half-open.",
            json!({
            "query":text("Sequence or annotation/enzyme text to find.",4096),
            "mode":choice(&["All","Sequence","Annotations","Primers","Enzymes"]),
            "both_strands":boolean("Search both strands; defaults to true.")}),
            vec!["query"],
        ),
        "view_tracks" => (
            "Inspect selected-source annotations/primers in a zero-based half-open interval. Omit the interval for the first 10,000 source bases. Optional CDS or selected-frame translation; cuts use inspect_restriction.",
            json!({
            "start":integer("First reference base, zero-based.",0,10_000_000),
            "end":integer("Exclusive end; at most 10,000 bases after start. Circular intervals may cross zero once.",1,20_000_000),
            "translate_cds":boolean("Include annotated CDS translation findings."),
            "frame":integer("Translate the selected interval in frame 0, 1 or 2 from its own 5′ end.",0,2),
            "reverse":boolean("Use the reverse strand for selected-frame translation.")}),
            vec![],
        ),
        "read_sequence_region" => (
            "Read up to 4,000 literal bases of the current reference strand. Zero-based half-open coordinates; split circular reads at zero.",
            json!({
            "start":integer("First base, zero-based.",0,10_000_000),"end":integer("Exclusive end.",1,10_000_000)}),
            vec!["start", "end"],
        ),
        "translate_cds" | "resolve_primer" => (
            if name == "translate_cds" {
                "Check translation, frame and stop codons of one annotated CDS in the selected source."
            } else {
                "Resolve an annotated primer's actual sequence/domains from the selected source; this does not establish available oligo stock."
            },
            json!({"feature_index":integer("Feature index supplied by current source context or inspection.",0,99_999)}),
            vec!["feature_index"],
        ),
        "lookup_enzyme_catalog" => (
            "Look up current catalog enzyme, formulation or host identities. Names/aliases remain distinct; use returned offsets for more results.",
            json!({
            "query":text("Name, alias or exact catalog identity.",128),"mode":choice(&["Search","Enzyme","Formulation","Host"]),"offset":integer("Returned next_offset for another page; omit initially.",0,1000)}),
            vec!["query"],
        ),
        "inspect_restriction" => (
            "Inspect selected-source recognition sites, signed strand cuts and assumed-complete digest fragments. Native lookup resolves enzyme ambiguity; activity is not established.",
            json!({
            "enzymes":{"type":"array","items":text("Exact enzyme ID or uniquely resolved name.",128),"minItems":1,"maxItems":16},
            "site_start":integer("Returned next_site_start for another site page; omit initially.",0,10_000),
            "fragment_start":integer("Returned next_fragment_start for another fragment page; omit initially.",0,10_000)}),
            vec!["enzymes"],
        ),
        "read_artifact" => (
            "Read an exact small page of a retained native report. Follow next_start until done; do not reconstruct omitted content.",
            json!({
            "artifact_id":text("Artifact identity returned by an earlier tool.",64),"start":integer("Returned next_start; omit for first page.",0,100_000_000),"max_bytes":integer("Page bytes; defaults to 2,048.",1,2048)}),
            vec!["artifact_id"],
        ),
        "translate_sequence" => (
            "Translate the selected source in one frame. Use translate_cds for CDS qualifiers and view_tracks for a selected interval.",
            json!({
            "frame":integer("Frame offset 0, 1 or 2.",0,2),"reverse":boolean("Translate reverse complement."),"genetic_code":integer("NCBI genetic code; defaults to standard code 1.",1,33)}),
            vec![],
        ),
        "find_orfs" => (
            "Find bounded ORF candidates in the selected source. These are predictions, not proof of gene identity.",
            json!({
            "min_amino_acids":integer("Shortest candidate to report; defaults to 20.",1,100_000),"both_strands":boolean("Defaults to true."),"genetic_code":integer("NCBI code; defaults to 1.",1,33)}),
            vec![],
        ),
        "analyze_primer" => (
            "Analyze an explicitly resolved primer and optional partner against the selected source using native default thermodynamic conditions. Do not invent annealing/tail boundaries.",
            json!({"primer":primer_schema(),"partner":primer_schema()}),
            vec!["primer"],
        ),
        "simulate_pcr" => (
            "Reconstruct exact PCR candidates on the selected source from explicit resolved primer domains. Returns competing products/completeness; no experimental success is inferred.",
            json!({"forward":primer_schema(),"reverse":primer_schema()}),
            vec!["forward", "reverse"],
        ),
        "design_primers" => (
            "Design native primer candidates for an exact selected-source interval. Zero-based half-open boundaries; optional 5′ tails are additions, not synthesis orders.",
            json!({
            "start":integer("First retained base, zero-based.",0,10_000_000),"end":integer("Exclusive end; may cross a circular origin once.",1,20_000_000),
            "forward_tail":dna("Optional forward-primer 5′ extension."),"reverse_tail":dna("Optional reverse-primer 5′ extension, in oligo orientation."),
            "target_tm_c":{"type":"number","minimum":0,"maximum":100,"description":"Desired annealing-domain Tm; defaults to 60 °C."}}),
            vec!["start", "end"],
        ),
        "simulate_end_repair" => (
            "Preview fill-in or chew-back of one current-source digest fragment. This particular native preview supports the factual starter enzyme set; inspect_restriction covers the full catalog.",
            json!({
            "enzymes":{"type":"array","items":text("Starter enzyme name.",64),"minItems":1,"maxItems":16},"fragment_index":integer("Digest fragment index.",0,10_000),"method":choice(&["FillFivePrimeOverhangs","RemoveThreePrimeOverhangs","Blunt"])}),
            vec!["enzymes", "fragment_index", "method"],
        ),
        "resolve_enzyme_evidence" => (
            "Read supplier evidence for an exact formulation and condition. Buffer, temperature and methylation facts retain their original assay context.",
            json!({
            "formulation":text("Exact formulation ID/name/alias, not merely an enzyme family.",128),"condition":choice(&["temperature","buffer","methylation"]),
            "buffer":text("Exact buffer identity for buffer activity.",128),"temperature_c":{"type":"number","minimum":-20,"maximum":100},
            "system":choice(&["dam","dcm","cp_g"]),"context":text("Exact assay context, when requested by a previous result.",128)}),
            vec!["formulation", "condition"],
        ),
        _ => return Err(format!("Tool {name} has no chat interface.")),
    };
    if document_scoped(name) {
        properties["source"] = text("Available source alias; omit for current.", 32);
    }
    Ok(
        json!({"name":name,"description":description,"inputSchema":{"type":"object","properties":properties,"required":required,"additionalProperties":false}}),
    )
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Empty {}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Search {
    query: String,
    #[serde(default = "all_sources")]
    mode: SearchMode,
    #[serde(default = "yes")]
    both_strands: bool,
}
fn all_sources() -> SearchMode {
    SearchMode::All
}
fn yes() -> bool {
    true
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Region {
    start: usize,
    end: usize,
}
impl Region {
    fn validate(&self, maximum: usize, source_length: usize) -> Result<(), String> {
        if self.end <= self.start
            || self.start >= source_length
            || self.end - self.start > maximum.min(source_length)
            || self.end > source_length.saturating_mul(2)
        {
            return Err(format!(
                "Use a nonempty interval of at most {maximum} bases."
            ));
        }
        Ok(())
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct View {
    #[serde(default)]
    start: usize,
    #[serde(default)]
    end: Option<usize>,
    #[serde(default)]
    translate_cds: bool,
    #[serde(default)]
    frame: Option<u8>,
    #[serde(default)]
    reverse: bool,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Feature {
    feature_index: usize,
}
#[derive(Default, Deserialize)]
enum LookupMode {
    #[default]
    Search,
    Enzyme,
    Formulation,
    Host,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Lookup {
    query: String,
    #[serde(default)]
    mode: LookupMode,
    #[serde(default)]
    offset: usize,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Digest {
    enzymes: Vec<String>,
    #[serde(default)]
    site_start: usize,
    #[serde(default)]
    fragment_start: usize,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Artifact {
    artifact_id: String,
    #[serde(default)]
    start: usize,
    #[serde(default = "artifact_page")]
    max_bytes: usize,
}
fn artifact_page() -> usize {
    2048
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Translate {
    #[serde(default)]
    frame: u8,
    #[serde(default)]
    reverse: bool,
    #[serde(default = "standard_code")]
    genetic_code: u8,
}
fn standard_code() -> u8 {
    1
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Orfs {
    #[serde(default = "orf_length")]
    min_amino_acids: usize,
    #[serde(default = "yes")]
    both_strands: bool,
    #[serde(default = "standard_code")]
    genetic_code: u8,
}
fn orf_length() -> usize {
    20
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Oligo {
    annealing: String,
    #[serde(default)]
    tail: String,
    #[serde(default)]
    name: Option<String>,
}
impl Oligo {
    fn resolve(self, name: &str) -> Result<Primer, String> {
        if self.annealing.len() < 8
            || self.annealing.len() + self.tail.len() > 200
            || self
                .name
                .as_ref()
                .is_some_and(|s| s.len() > 64 || s.chars().any(char::is_control))
        {
            return Err("Use a resolved primer with at least 8 annealing bases and at most 200 ordered bases.".into());
        }
        Primer::new(
            self.name.as_deref().unwrap_or(name),
            &self.annealing,
            &self.tail,
        )
        .map_err(|e| e.to_string())
    }
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Analyze {
    primer: Oligo,
    #[serde(default)]
    partner: Option<Oligo>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Pcr {
    forward: Oligo,
    reverse: Oligo,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Design {
    start: usize,
    end: usize,
    #[serde(default)]
    forward_tail: String,
    #[serde(default)]
    reverse_tail: String,
    #[serde(default)]
    target_tm_c: Option<f64>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Repair {
    enzymes: Vec<String>,
    fragment_index: usize,
    method: collagene_core::chemistry::EndRepairMethod,
}
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum Condition {
    Temperature,
    Buffer,
    Methylation,
}
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum Methylation {
    Dam,
    Dcm,
    CpG,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Evidence {
    formulation: String,
    condition: Condition,
    #[serde(default)]
    buffer: Option<String>,
    #[serde(default)]
    temperature_c: Option<f64>,
    #[serde(default)]
    system: Option<Methylation>,
    #[serde(default)]
    context: Option<String>,
}
fn parse<T: DeserializeOwned>(name: &str, args: Value) -> Result<T, String> {
    serde_json::from_value(args).map_err(|e| format!("Invalid {name} arguments: {e}"))
}
fn reference(document: &Value) -> Result<Value, String> {
    if document["id"]
        .as_str()
        .is_none_or(|s| s.is_empty() || s.len() > 256)
        || document["revision"]
            .as_str()
            .is_none_or(|s| s.is_empty() || s.len() > 256)
    {
        return Err("The selected source reference is unavailable.".into());
    }
    Ok(json!({"id":document["id"],"revision":document["revision"]}))
}
fn enzymes(values: &[String]) -> Result<(), String> {
    if values.is_empty()
        || values.len() > 16
        || values
            .iter()
            .any(|s| s.is_empty() || s.len() > 128 || s.chars().any(char::is_control))
    {
        return Err("Choose 1–16 explicit enzyme identities.".into());
    }
    Ok(())
}

/// Bind compact requests to one host-owned immutable document. Native MCP remains
/// responsible for scientific validation, alias resolution and algorithm execution.
pub fn prepare(
    name: &str,
    args: Value,
    document: &Value,
    source_length: usize,
) -> Result<Value, String> {
    if name.len() > 128
        || !args.is_object()
        || serde_json::to_vec(&args).map_err(|e| e.to_string())?.len() > 16 * 1024
    {
        return Err("Use a bounded JSON object of chat tool arguments.".into());
    }
    let document = reference(document)?;
    if source_length == 0 || source_length > collagene_model::MAX_SEQUENCE_LEN {
        return Err("The selected source length is unavailable.".into());
    }
    match name {
        "plan_construct" => {
            let request: collagene_core::planning::construct::Request = parse(name, args)?;
            Ok(json!({"request":request}))
        }
        "list_documents" => {
            let _: Empty = parse(name, args)?;
            Ok(json!({}))
        }
        "search_document" => {
            let a: Search = parse(name, args)?;
            let options = SearchOptions {
                query: a.query,
                mode: a.mode,
                both_strands: a.both_strands,
                max_hits: 40,
                ..Default::default()
            };
            options.validate().map_err(|e| e.to_string())?;
            Ok(json!({"document":document,"options":options}))
        }
        "view_tracks" => {
            let a: View = parse(name, args)?;
            let end = a
                .end
                .unwrap_or_else(|| a.start.saturating_add(10_000).min(source_length));
            Region {
                start: a.start,
                end,
            }
            .validate(10_000, source_length)?;
            if a.frame.is_some_and(|v| v > 2) || a.reverse && a.frame.is_none() {
                return Err(
                    "Selected translation needs frame 0, 1 or 2; reverse requires a frame.".into(),
                );
            }
            let options = TrackOptions {
                known_cds: if a.translate_cds {
                    KnownCdsPolicy::Validated
                } else {
                    KnownCdsPolicy::Off
                },
                selected_translation: a.frame.map(|frame| SelectedTranslation {
                    start: a.start,
                    end,
                    reverse: a.reverse,
                    frame,
                }),
                max_items: 40,
                max_residues: 600,
                max_work_units: 500_000,
                ..Default::default()
            };
            Ok(json!({"document":document,"window":{"start":a.start,"end":end},"options":options}))
        }
        "read_sequence_region" => {
            let a: Region = parse(name, args)?;
            a.validate(4000, source_length)?;
            if a.end > source_length {
                return Err("Split circular sequence reads at the source origin.".into());
            }
            Ok(json!({"document":document,"start":a.start,"end":a.end}))
        }
        "translate_cds" | "resolve_primer" => {
            let a: Feature = parse(name, args)?;
            if a.feature_index >= 100_000 {
                return Err("Choose an actual current-source feature index.".into());
            }
            Ok(json!({"document":document,"feature_index":a.feature_index}))
        }
        "lookup_enzyme_catalog" => {
            let a: Lookup = parse(name, args)?;
            if a.query.len() > 128 || a.offset > 1000 || a.query.chars().any(char::is_control) {
                return Err(
                    "Use a catalog query of at most 128 characters and a returned page offset."
                        .into(),
                );
            }
            let mode = match a.mode {
                LookupMode::Search => "Search",
                LookupMode::Enzyme => "Enzyme",
                LookupMode::Formulation => "Formulation",
                LookupMode::Host => "Host",
            };
            Ok(json!({"query":a.query,"mode":mode,"offset":a.offset,"limit":10,"catalog_pin":null}))
        }
        "inspect_restriction" => {
            let a: Digest = parse(name, args)?;
            enzymes(&a.enzymes)?;
            if a.site_start > 10_000 || a.fragment_start > 10_000 {
                return Err("Use the returned restriction continuation offsets.".into());
            }
            Ok(
                json!({"document":document,"source_role":"current","enzymes":a.enzymes,"catalog_pin":null,"origin":null,"workspace":null,
                "options":collagene_core::cloning::restriction::inspection::InspectionOptions::default(),"site_start":a.site_start,"max_sites":20,"fragment_start":a.fragment_start,"max_fragments":20}),
            )
        }
        "read_artifact" => {
            let a: Artifact = parse(name, args)?;
            if a.artifact_id.len() != 64
                || !a.artifact_id.bytes().all(|b| b.is_ascii_hexdigit())
                || a.max_bytes == 0
                || a.max_bytes > 2048
                || a.start > 100_000_000
            {
                return Err(
                    "Use a returned artifact ID, continuation start and at most 2,048 bytes."
                        .into(),
                );
            }
            Ok(json!({"artifact_id":a.artifact_id,"start":a.start,"max_bytes":a.max_bytes}))
        }
        "translate_sequence" => {
            let a: Translate = parse(name, args)?;
            if a.frame > 2 {
                return Err("Choose translation frame 0, 1 or 2.".into());
            }
            translation::CodeDescriptor::for_id(a.genetic_code).map_err(|e| e.to_string())?;
            let options = translation::TranslationOptions {
                frame: a.frame,
                reverse: a.reverse,
                genetic_code: a.genetic_code,
                ..Default::default()
            };
            Ok(json!({"document":document,"options":options}))
        }
        "find_orfs" => {
            let a: Orfs = parse(name, args)?;
            if a.min_amino_acids == 0 || a.min_amino_acids > 100_000 {
                return Err("Use an ORF minimum of 1–100,000 amino acids.".into());
            }
            translation::CodeDescriptor::for_id(a.genetic_code).map_err(|e| e.to_string())?;
            let options = translation::OrfOptions {
                min_amino_acids: a.min_amino_acids,
                both_strands: a.both_strands,
                genetic_code: a.genetic_code,
                max_orfs: 40,
                ..Default::default()
            };
            Ok(json!({"document":document,"options":options}))
        }
        "analyze_primer" => {
            let a: Analyze = parse(name, args)?;
            let partner = a
                .partner
                .map(|primer| primer.resolve("partner"))
                .transpose()?;
            Ok(
                json!({"document":document,"primer":a.primer.resolve("primer")?,"partner":partner,"conditions":primers::ThermoConditions::default(),"binding_options":primers::BindingOptions::default()}),
            )
        }
        "simulate_pcr" => {
            let a: Pcr = parse(name, args)?;
            Ok(
                json!({"document":document,"forward":a.forward.resolve("forward")?,"reverse":a.reverse.resolve("reverse")?}),
            )
        }
        "design_primers" => {
            let a: Design = parse(name, args)?;
            Region {
                start: a.start,
                end: a.end,
            }
            .validate(1_000_000, source_length)?;
            let mut settings = PrimerSearchSettings::default();
            if let Some(tm) = a.target_tm_c {
                if !(0.0..=100.0).contains(&tm) {
                    return Err("Use a target annealing Tm from 0 to 100 °C.".into());
                }
                settings.criteria.target_tm_c = tm;
            }
            settings.criteria.max_pairs = 10;
            let options = settings
                .fixed_interval(a.start, a.end, a.forward_tail, a.reverse_tail)
                .map_err(|e| e.to_string())?;
            Ok(json!({"document":document,"options":options}))
        }
        "simulate_end_repair" => {
            let a: Repair = parse(name, args)?;
            enzymes(&a.enzymes)?;
            if a.fragment_index > 10_000 {
                return Err("Choose an actual digest fragment index.".into());
            }
            Ok(
                json!({"document":document,"enzymes":a.enzymes,"fragment_index":a.fragment_index,"method":a.method}),
            )
        }
        "resolve_enzyme_evidence" => {
            let a: Evidence = parse(name, args)?;
            if a.formulation.is_empty()
                || a.formulation.len() > 128
                || a.context.as_ref().is_some_and(|s| s.len() > 128)
            {
                return Err("Use a bounded exact formulation identity and assay context.".into());
            }
            let condition = match a.condition {
                Condition::Temperature
                    if a.buffer.is_none() && a.temperature_c.is_none() && a.system.is_none() =>
                {
                    json!({"kind":"incubation_temperature"})
                }
                Condition::Buffer if a.system.is_none() => {
                    let buffer = a
                        .buffer
                        .filter(|s| !s.is_empty() && s.len() <= 128)
                        .ok_or("Buffer activity requires an exact buffer identity.")?;
                    let temp = a
                        .temperature_c
                        .filter(|t| t.is_finite() && (-20.0..=100.0).contains(t))
                        .ok_or("Buffer activity requires temperature_c.")?;
                    json!({"kind":"buffer_activity","buffer":buffer,"temperature_milli_c":(temp*1000.0).round() as i32})
                }
                Condition::Methylation if a.buffer.is_none() && a.temperature_c.is_none() => {
                    let system = match a
                        .system
                        .ok_or("Methylation evidence requires system dam, dcm or cp_g.")?
                    {
                        Methylation::Dam => "dam",
                        Methylation::Dcm => "dcm",
                        Methylation::CpG => "cp_g",
                    };
                    json!({"kind":"methylation","system":system})
                }
                _ => {
                    return Err(
                        "Supply only the fields belonging to the selected evidence condition."
                            .into(),
                    );
                }
            };
            Ok(
                json!({"formulation":a.formulation,"condition":condition,"context":a.context,"catalog_pin":null}),
            )
        }
        _ => Err(format!("Tool {name} has no chat interface.")),
    }
}

#[cfg(test)]
mod tests;
