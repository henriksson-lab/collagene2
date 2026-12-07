//! Bounded projections of native results. Scientific completeness stays native;
//! presentation omissions are recorded separately and full evidence stays native.
use super::MAX_TOOL_RESULT_BYTES;
use serde_json::{Map, Value, json};
use std::{collections::BTreeSet, io::Write};

const DATA_BYTES: usize = MAX_TOOL_RESULT_BYTES - 4096;
const FIELD_BYTES: usize = 4096;
const ROW_BYTES: usize = 8192;
const COMMON: &[&str] = &[
    "document",
    "source",
    "source_revision",
    "source_length",
    "topology",
    "engine_version",
    "engine",
    "version",
    "catalog_pin",
    "catalog_schema_version",
    "catalog_edition",
    "catalog_content_hash",
    "catalog_resource_uri",
    "batch_revision",
    "geometry_revision",
    "options_revision",
    "context_revision",
    "report_revision",
    "artifact_id",
    "authority",
    "complete",
    "search_complete",
    "scan_complete",
    "recognition_coverage_complete",
    "products_determined",
    "search_truncated",
    "display_truncated",
    "preview_truncated",
    "count",
    "total",
    "hit_count",
    "site_count",
    "fragment_count",
    "binding_count",
    "item_count",
];

struct Counter {
    bytes: usize,
    limit: usize,
}
impl Write for Counter {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.bytes = self
            .bytes
            .checked_add(bytes.len())
            .filter(|n| *n <= self.limit)
            .ok_or_else(|| std::io::Error::other("card budget"))?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
fn fits(value: &impl serde::Serialize, limit: usize) -> bool {
    serde_json::to_writer(Counter { bytes: 0, limit }, value).is_ok()
}
pub(super) fn within_budget(value: &Value) -> bool {
    fits(value, MAX_TOOL_RESULT_BYTES)
}
fn refresh_omissions(source: &Value, row: &mut Value) {
    let omitted = source
        .as_object()
        .into_iter()
        .flat_map(|fields| fields.keys())
        .filter(|key| row.get(key.as_str()).is_none())
        .cloned()
        .collect::<Vec<_>>();
    if omitted.is_empty() {
        row.as_object_mut().unwrap().remove("omitted_fields");
        row.as_object_mut().unwrap().remove("omitted_field_count");
    } else {
        row["omitted_field_count"] = json!(omitted.len());
        row["omitted_fields"] = json!(omitted.into_iter().take(12).collect::<Vec<_>>());
    }
}
fn small_fields(value: &Value, fields: &[&str]) -> Value {
    let mut result = Map::new();
    let mut omitted = BTreeSet::new();
    for key in fields {
        let Some(field) = value.get(*key) else {
            continue;
        };
        if fits(field, FIELD_BYTES) {
            result.insert((*key).into(), field.clone());
            if !fits(&result, ROW_BYTES - 1024) {
                result.remove(*key);
                omitted.insert((*key).to_owned());
            }
        } else {
            omitted.insert((*key).to_owned());
        }
    }
    if let Some(fields) = value.as_object() {
        omitted.extend(
            fields
                .keys()
                .filter(|key| !result.contains_key(*key))
                .cloned(),
        );
    }
    if !omitted.is_empty() {
        result.insert("omitted_field_count".into(), json!(omitted.len()));
        result.insert(
            "omitted_fields".into(),
            json!(omitted.into_iter().take(12).collect::<Vec<_>>()),
        );
    }
    Value::Object(result)
}
fn primer_analysis(value: &Value) -> Value {
    small_fields(
        value,
        &[
            "name",
            "annealing",
            "tail",
            "ordered_sequence",
            "tm",
            "tm_unavailable",
            "annealing_gc",
            "ordered_gc",
            "homopolymer_run",
            "hairpin",
            "homodimer",
            "warnings",
        ],
    )
}
fn primer_candidate(value: &Value) -> Value {
    let mut row = small_fields(value, &["primer", "site", "location"]);
    if let Some(analysis) = value.get("analysis") {
        row["analysis"] = primer_analysis(analysis);
    }
    refresh_omissions(value, &mut row);
    row
}
fn primer_pair(value: &Value) -> Value {
    let mut row = small_fields(
        value,
        &[
            "candidate_id",
            "heterodimer",
            "tm_difference_c",
            "score",
            "template_span_length",
            "ordered_product_length",
        ],
    );
    for key in ["forward", "reverse"] {
        if let Some(candidate) = value.get(key) {
            row[key] = primer_candidate(candidate);
        }
    }
    refresh_omissions(value, &mut row);
    row
}

pub(super) struct Card {
    data: Map<String, Value>,
    collections: Map<String, Value>,
    continuations: Map<String, Value>,
    omitted: BTreeSet<String>,
}
impl Card {
    fn new() -> Self {
        Self {
            data: Map::new(),
            collections: Map::new(),
            continuations: Map::new(),
            omitted: BTreeSet::new(),
        }
    }
    fn omitted(&mut self, key: &str) {
        self.omitted.insert(key.into());
    }
    fn field(&mut self, source: &Value, key: &str) {
        if self.data.contains_key(key) {
            return;
        }
        let Some(value) = source.get(key) else { return };
        if let Some(rows) = value.as_array() {
            self.rows(source, key, rows.len().min(8), Value::clone);
            return;
        }
        if !fits(value, FIELD_BYTES) {
            self.omitted(key);
            return;
        }
        self.data.insert(key.into(), value.clone());
        if !fits(&self.data, DATA_BYTES) {
            self.data.remove(key);
            self.omitted(key);
        }
    }
    fn value(&mut self, key: &str, value: Value) {
        if !fits(&value, ROW_BYTES) {
            self.omitted(key);
            return;
        }
        self.data.insert(key.into(), value);
        if !fits(&self.data, DATA_BYTES) {
            self.data.remove(key);
            self.omitted(key);
        }
    }
    fn fields(&mut self, source: &Value, fields: &[&str]) {
        for key in fields {
            self.field(source, key);
        }
    }
    fn rows(
        &mut self,
        source: &Value,
        key: &str,
        limit: usize,
        project: impl Fn(&Value) -> Value,
    ) -> usize {
        let Some(rows) = source.get(key).and_then(Value::as_array) else {
            return 0;
        };
        let mut shown = Vec::new();
        self.data.insert(key.into(), json!([]));
        for row in rows.iter().take(limit) {
            let row = project(row);
            if !fits(&row, ROW_BYTES) {
                break;
            }
            shown.push(row);
            self.data.insert(key.into(), json!(shown));
            if !fits(&self.data, DATA_BYTES) {
                shown.pop();
                self.data.insert(key.into(), json!(shown));
                break;
            }
        }
        let count = shown.len();
        if self.collections.len() < 8 {
            self.collections.insert(
                key.into(),
                json!({"native_page_items":rows.len(),"shown":count,"omitted":rows.len()-count}),
            );
        }
        if count < rows.len() {
            self.omitted(key);
        }
        count
    }
    fn continuation(
        &mut self,
        name: &str,
        arguments: &Value,
        source: &Value,
        key: &str,
        offset: &str,
        next: &str,
        done: &str,
        shown: usize,
    ) {
        let Some(rows) = source[key].as_array() else {
            return;
        };
        let start = source[offset].as_u64().unwrap_or(0);
        let next = if shown < rows.len() {
            if shown == 0 {
                return;
            }
            start.checked_add(shown as u64)
        } else if source[done] == false {
            source[next].as_u64()
        } else {
            None
        };
        if let Some(next) = next.filter(|next| *next > start) {
            let mut arguments = arguments.clone();
            arguments[offset] = json!(next);
            self.continuations
                .insert(key.into(), json!({"tool":name,"arguments":arguments}));
        }
    }
    pub(super) fn finish(
        mut self,
        document: &Value,
        artifact: Option<String>,
        artifact_error: Option<String>,
    ) -> Result<Value, String> {
        if let Some(id) = &artifact {
            self.data.insert("artifact_id".into(), json!(id));
        }
        let omitted_count = self.omitted.len();
        let mut presentation = json!({"kind":"bounded_native_card","fields_compacted":true,"bound_document":document,
            "omitted_field_count":omitted_count,"omitted_fields":self.omitted.into_iter().take(12).collect::<Vec<_>>(),"collections":self.collections,
            "continue_with":self.continuations,"full_evidence_artifact_id":artifact});
        if let Some(message) = artifact_error {
            presentation["full_evidence_unavailable"] = json!(message);
        }
        self.data.insert("presentation".into(), presentation);
        if !fits(&self.data, MAX_TOOL_RESULT_BYTES) {
            // Fixed-size fallback metadata, preserving all already bounded facts.
            let artifact = self.data.get("artifact_id").cloned().unwrap_or(Value::Null);
            self.data.insert("presentation".into(), json!({"kind":"bounded_native_card","omitted_field_count":omitted_count,
                "additional_presentation_metadata_omitted":true,"full_evidence_artifact_id":artifact}));
        }
        if !fits(&self.data, MAX_TOOL_RESULT_BYTES) {
            return Err("Native result card exceeds its bounded envelope; request a smaller explicit region or page.".into());
        }
        Ok(Value::Object(self.data))
    }
}

pub(super) fn project(name: &str, result: &Value, arguments: &Value) -> Card {
    let mut card = Card::new();
    card.fields(result, COMMON);
    match name {
        "plan_construct" => {
            card.fields(
                result,
                &[
                    "request_fingerprint",
                    "method",
                    "target",
                    "step_count",
                    "steps_complete",
                    "workflow_attached",
                ],
            );
            if let Some(edit) = result.get("edit").filter(|edit| !edit.is_null()) {
                card.value(
                    "edit",
                    small_fields(
                        edit,
                        &[
                            "source",
                            "revision",
                            "start",
                            "end",
                            "removed_bases",
                            "inserted_bases",
                            "unassessed_features",
                        ],
                    ),
                );
                card.value(
                    "affected_feature_count",
                    json!(edit["affected_features"].as_array().map_or(0, Vec::len)),
                );
                card.rows(edit, "affected_features", 8, |feature| {
                    small_fields(
                        feature,
                        &[
                            "index",
                            "label",
                            "kind",
                            "feature_bases",
                            "removed_bases",
                            "partly_removed",
                            "inserted_inside",
                        ],
                    )
                });
            }
            if let Some(assessment) = result.get("assessment") {
                card.value(
                    "assessment",
                    small_fields(assessment, &["status", "detail", "product"]),
                );
            }
            if let Some(verification) = result.get("verification") {
                if verification.is_null() {
                    card.value("verification", Value::Null);
                } else {
                    card.value(
                        "verification",
                        small_fields(
                            verification,
                            &[
                                "status",
                                "engine_version",
                                "plan_revision",
                                "target_revision",
                                "exhaustive_alternative_search",
                                "finding_count",
                                "findings_truncated",
                                "assumptions_truncated",
                            ],
                        ),
                    );
                    let findings = json!({"verification_findings":verification["findings"]});
                    card.rows(&findings, "verification_findings", 6, |row| {
                        small_fields(
                            row,
                            &[
                                "rule",
                                "verdict",
                                "scope",
                                "message",
                                "subjects",
                                "coordinates",
                            ],
                        )
                    });
                }
            }
            card.rows(result, "used_sources", 8, |row| {
                small_fields(row, &["id", "revision", "name"])
            });
            card.rows(result, "contributions", 32, |row| {
                small_fields(
                    row,
                    &[
                        "source",
                        "revision",
                        "start",
                        "end",
                        "reverse",
                        "component_id",
                        "request_parts",
                    ],
                )
            });
            card.rows(result, "steps", 32, |row| {
                small_fields(row, &["index", "kind", "operation"])
            });
        }
        "translate_cds" => {
            card.fields(
                result,
                &[
                    "feature_index",
                    "codon_start",
                    "has_terminal_stop",
                    "internal_stops",
                    "trailing_bases",
                    "unresolved_codons",
                    "possible_stop_codons",
                    "complete_under_model",
                    "stored_translation_matches",
                ],
            );
            if let Some(code) = result.get("code") {
                card.value("genetic_code", code.clone());
            }
            if let Some(length) = result.get("amino_acids") {
                card.value("protein_length", length.clone());
            }
            card.data
                .insert("coordinate_convention".into(), json!("one-based inclusive"));
            if let Ok(location) =
                serde_json::from_value::<collagene_model::Location>(result["location"].clone())
            {
                let spans = location.spans();
                let mapped = spans.iter().map(|(start,end,reverse)|json!({"first_base":start+1,"last_base":end,"strand":if *reverse {"reverse"} else {"forward"}})).collect::<Vec<_>>();
                card.rows(&json!({"spans":mapped}), "spans", 32, Value::clone);
            } else {
                card.omitted("location");
            }
        }
        "lookup_enzyme_catalog" => {
            card.fields(
                result,
                &[
                    "mode",
                    "query",
                    "status",
                    "offset",
                    "next_offset",
                    "done",
                    "parental_template_treatment_profiles",
                ],
            );
            for key in ["enzymes", "formulations", "hosts"] {
                let shown = card.rows(result, key, 10, |row| match key {
                    "enzymes" => small_fields(
                        row,
                        &["id", "name", "recognition", "mechanism", "requirement"],
                    ),
                    "formulations" => {
                        let mut row_card = small_fields(
                            row,
                            &[
                                "id",
                                "name",
                                "enzyme",
                                "vendor",
                                "product_code",
                                "formulation_scope",
                            ],
                        );
                        row_card["assay_evidence_count"] =
                            json!(row["evidence"].as_array().map(Vec::len));
                        row_card["setup_evidence_available"] = json!(!row["setup"].is_null());
                        row_card
                    }
                    _ => small_fields(
                        row,
                        &[
                            "id",
                            "name",
                            "species",
                            "vendor",
                            "product_code",
                            "host_scope",
                            "dam",
                            "dcm",
                            "cpg",
                            "qualifiers",
                        ],
                    ),
                });
                card.continuation(
                    name,
                    arguments,
                    result,
                    key,
                    "offset",
                    "next_offset",
                    "done",
                    shown,
                );
            }
            if let Some(sources) = result["sources"].as_array() {
                card.data
                    .insert("evidence_source_count".into(), json!(sources.len()));
            }
        }
        "inspect_restriction" | "scan_restriction" => {
            card.fields(
                result,
                &[
                    "source_role",
                    "enzymes",
                    "options",
                    "comparisons",
                    "limits",
                    "ref_top_lengths",
                    "enzyme_counts",
                    "catalog_batch_revision",
                    "catalog_engine_version",
                    "site_start",
                    "next_site_start",
                    "sites_done",
                    "fragment_start",
                    "next_fragment_start",
                    "fragments_done",
                    "origin_revision",
                    "origin_status",
                    "origin_findings",
                ],
            );
            let shown = card.rows(result, "sites", 20, |row| {
                small_fields(
                    row,
                    &[
                        "index",
                        "enzyme_index",
                        "id",
                        "enzyme",
                        "enzyme_id",
                        "name",
                        "spans",
                        "recognition_length",
                        "start",
                        "end",
                        "length",
                        "reverse",
                        "crosses_origin",
                        "recognition",
                        "recognition_start",
                        "recognition_end",
                        "recognition_reverse",
                        "certain",
                        "certainty",
                        "parts",
                        "cuts",
                        "placements",
                        "diagnostics",
                    ],
                )
            });
            card.continuation(
                name,
                arguments,
                result,
                "sites",
                "site_start",
                "next_site_start",
                "sites_done",
                shown,
            );
            let shown = card.rows(result, "fragments", 10, |row| {
                small_fields(
                    row,
                    &[
                        "index",
                        "id",
                        "length",
                        "duplex",
                        "bottom_start",
                        "start",
                        "end",
                        "top_start",
                        "top_end",
                        "wraps",
                        "left",
                        "right",
                        "five_prime",
                        "three_prime",
                        "ends",
                        "complete",
                        "selectable",
                        "diagnostics",
                    ],
                )
            });
            card.continuation(
                name,
                arguments,
                result,
                "fragments",
                "fragment_start",
                "next_fragment_start",
                "fragments_done",
                shown,
            );
        }
        "search_document" => {
            card.fields(result, &["options", "work", "rows"]);
            card.rows(result, "hits", 20, |row| {
                small_fields(
                    row,
                    &[
                        "id",
                        "kind",
                        "label",
                        "parts",
                        "feature_index",
                        "enzyme",
                        "cuts",
                        "certain",
                        "label_preview_truncated",
                        "parts_preview_truncated",
                    ],
                )
            });
        }
        "view_tracks" => {
            card.fields(result, &["window", "options", "work"]);
            card.rows(result, "items", 20, |row| {
                small_fields(
                    row,
                    &[
                        "id",
                        "kind",
                        "label",
                        "parts",
                        "reverse",
                        "source_feature",
                        "enzyme",
                        "certain",
                        "cuts",
                        "frame",
                        "protein",
                        "residues",
                        "parts_preview_truncated",
                        "residues_preview_truncated",
                    ],
                )
            });
        }
        "analyze_primer" => {
            if let Some(analysis) = result.get("analysis") {
                card.value("analysis", primer_analysis(analysis));
            }
            card.fields(result, &["heterodimer", "binding_options"]);
            card.rows(result, "bindings", 10, |row| {
                small_fields(
                    row,
                    &[
                        "start",
                        "length",
                        "reverse",
                        "crosses_origin",
                        "certain",
                        "mismatches",
                        "ambiguous_positions",
                        "three_prime_exact",
                        "location",
                    ],
                )
            });
        }
        "resolve_primer" => {
            if let Some(resolved) = result.get("resolved") {
                card.value(
                    "resolved",
                    small_fields(
                        resolved,
                        &[
                            "source_revision",
                            "feature_index",
                            "primer",
                            "sequence_origin",
                            "warnings",
                        ],
                    ),
                );
            }
        }
        "design_primers" => {
            card.fields(
                result,
                &[
                    "options",
                    "limit",
                    "placements_examined",
                    "evaluated_pairs",
                    "rejected_pairs",
                    "rejection_counts",
                ],
            );
            card.rows(result, "pairs", 3, primer_pair);
        }
        _ => {
            // Other advanced native tools already return small summaries. Keep
            // bounded whole values, with explicit omissions rather than text clipping.
            if let Some(fields) = result.as_object() {
                for key in fields.keys() {
                    card.field(result, key);
                }
            }
        }
    }
    card.fields(result, &["warnings", "diagnostics"]);
    if let Some(fields) = result.as_object() {
        for key in fields.keys().filter(|key| !card.data.contains_key(*key)) {
            card.omitted.insert(key.clone());
        }
    }
    card
}

#[cfg(test)]
mod tests;
