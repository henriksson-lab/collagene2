//! Actual SDK over memory pipes; no browser, HTTP, user files or scientific process.
use collagene_mcp::server::CollageneServer;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;

async fn call(c: &Client, name: &str, args: Value) -> Value {
    let r = c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(r.is_error, Some(true), "{name}: {:?}", r.content);
    r.structured_content.unwrap()
}
async fn artifact_text(c: &Client, artifact_id: &Value) -> String {
    let mut text = String::new();
    let mut start = 0;
    loop {
        let chunk = call(
            c,
            "read_artifact",
            json!({"artifact_id":artifact_id,"start":start,"max_bytes":16384}),
        )
        .await;
        text.push_str(chunk["text"].as_str().unwrap());
        assert!(text.len() < 4 * 1024 * 1024);
        if chunk["done"] == true {
            return text;
        }
        start = chunk["next_start"].as_u64().unwrap();
    }
}
async fn reject(c: &Client, name: &str, args: Value) {
    match c
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
    {
        Ok(r) => assert_eq!(r.is_error, Some(true)),
        Err(rmcp::service::ServiceError::McpError(e)) => assert_eq!(e.code.0, -32602),
        Err(e) => panic!("unexpected transport failure: {e}"),
    }
}

#[tokio::test]
async fn antibody_tools_keep_explicit_limits_exact_sources_full_artifacts_and_readonly_state() {
    use collagene_core::antibody_numbering::{
        self as n, domain_candidates as d, domain_tracks as t,
    };
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let c = ().serve(b).await.unwrap();
    let tools = c.list_all_tools().await.unwrap();
    assert_eq!(tools.len(), collagene_mcp::CURRENT_TOOL_COUNT);
    for name in [
        "list_antibody_profiles",
        "analyze_antibody",
        "analyze_alignment_antibody",
    ] {
        assert!(tools.iter().any(|t| t.name == name));
    }
    let discovery = call(&c, "list_antibody_profiles", json!({})).await;
    let profiles = discovery["profiles"].as_array().unwrap();
    let human = profiles
        .iter()
        .find(|p| p["references"]["corpus"]["id"] == "ogrdb-human-ig-vj")
        .unwrap();
    let mouse = profiles
        .iter()
        .find(|p| p["references"]["corpus"]["id"] == "ogrdb-mouse-c57bl6-igh-v5")
        .unwrap();
    assert!(
        human["numbering_schemes"]
            .as_array()
            .unwrap()
            .iter()
            .any(|scheme| scheme == "AHo2001")
    );
    assert_eq!(human["v_references"], 354);
    assert_eq!(human["j_references"], 23);
    assert_eq!(mouse["v_references"], 95);
    assert_eq!(mouse["j_references"], 4);
    assert_eq!(mouse["references"]["loci"], json!(["Heavy"]));
    assert_eq!(
        mouse["numbering_schemes"],
        json!(["Imgt", "Kabat1991", "Chothia1997"])
    );
    assert_eq!(
        mouse["region_definitions"],
        json!(["Imgt", "Kabat1991", "ChothiaCanonical", "North2011"])
    );
    for definition in ["ChothiaCanonical", "North2011", "AbM"] {
        assert!(
            human["region_definitions"]
                .as_array()
                .unwrap()
                .iter()
                .any(|d| d == definition)
        );
    }
    let seq = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVWGQGTLVTVSS";
    let imported = call(
        &c,
        "import_compat_sequence",
        json!({"text":format!(">source\n{seq}\n"),"profile":{"Fasta":{"alphabet":"Protein"}}}),
    )
    .await;
    let doc = json!({"id":imported["documents"][0]["id"],"revision":imported["documents"][0]["revision"]});
    let before = call(&c, "list_documents", json!({})).await;
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::Imgt,
        region_definition: t::RegionDefinition::Imgt,
    };
    let options = d::Options {
        references: n::v_mapping::ReferenceSelection {
            corpus: n::references::pin(n::references::HUMAN_IG_ID).unwrap(),
            loci: vec![
                n::v_mapping::Locus::Heavy,
                n::v_mapping::Locus::Kappa,
                n::v_mapping::Locus::Lambda,
            ],
        },
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 1,
    };
    let mut limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: 4,
    };
    let r = call(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options,"limits":limits,"selection":selection}),
    )
    .await;
    assert_eq!(r["retained_candidates"], 1);
    assert_eq!(r["source_revision"], doc["revision"]);
    let mut text = String::new();
    let mut start = 0;
    loop {
        let chunk = call(
            &c,
            "read_artifact",
            json!({"artifact_id":r["artifact_id"],"start":start,"max_bytes":16384}),
        )
        .await;
        text.push_str(chunk["text"].as_str().unwrap());
        if chunk["done"] == true {
            break;
        }
        start = chunk["next_start"].as_u64().unwrap();
        assert!(text.len() < 4 * 1024 * 1024);
    }
    let report: t::Report = serde_json::from_str(&text).unwrap();
    report
        .validate_binding(r["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(
        report.tracks[0]
            .residues
            .iter()
            .map(|r| r.residue)
            .collect::<String>(),
        seq
    );
    limits.max_candidates = 0;
    let counts = call(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options,"limits":limits,"selection":selection}),
    )
    .await;
    assert_eq!(counts["retained_candidates"], 0);
    assert_eq!(counts["pair_retention_truncated"], true);
    assert_eq!(
        counts["qualified_pairs_in_retained_v"],
        r["qualified_pairs_in_retained_v"]
    );
    let mut stale = doc.clone();
    stale["revision"] = json!("f".repeat(64));
    reject(
        &c,
        "analyze_antibody",
        json!({"document":stale,"options":options,"limits":limits,"selection":selection}),
    )
    .await;
    limits.max_candidates = 65;
    reject(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options,"limits":limits,"selection":selection}),
    )
    .await;
    reject(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options}),
    )
    .await;
    assert_eq!(call(&c, "list_documents", json!({})).await, before);
    limits.max_candidates = 4;
    let mut alternate = selection.clone();
    alternate.numbering_scheme = t::NumberingScheme::Kabat1991;
    let mixed = call(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options,"limits":limits,"selection":alternate}),
    )
    .await;
    assert_eq!(mixed["selection"]["numbering_scheme"], "Kabat1991");
    assert_eq!(mixed["candidates"][0]["unassigned_residues"], 8);
    assert_eq!(mixed["candidates"][0]["unassigned_regions"], 0);
    reject(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options,"limits":limits}),
    )
    .await;
    let mut canonical = selection.clone();
    canonical.region_definition = t::RegionDefinition::ChothiaCanonical;
    let canonical_result = call(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options,"limits":limits,"selection":canonical}),
    )
    .await;
    assert_eq!(
        canonical_result["selection"]["region_definition"],
        "ChothiaCanonical"
    );
    assert_eq!(canonical_result["candidates"][0]["unassigned_residues"], 0);
    assert_eq!(canonical_result["candidates"][0]["unassigned_regions"], 8);
    let north = t::Selection {
        numbering_scheme: t::NumberingScheme::Kabat1991,
        region_definition: t::RegionDefinition::North2011,
    };
    let north_result = call(
        &c,
        "analyze_antibody",
        json!({"document":doc,"options":options,"limits":limits,"selection":north}),
    )
    .await;
    assert_eq!(north_result["selection"]["region_definition"], "North2011");
    assert_ne!(
        north_result["context_revision"],
        canonical_result["context_revision"]
    );
    let north_report: t::Report =
        serde_json::from_str(&artifact_text(&c, &north_result["artifact_id"]).await).unwrap();
    north_report
        .validate_binding(north_result["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(north_report.selection, north);
    assert_eq!(north_report.tracks[0].unassigned_residues, 8);
    assert_eq!(north_report.tracks[0].unassigned_regions, 0);
    for (i, start, end) in [(0, 22, 35), (1, 49, 59), (2, 96, 104)] {
        assert_eq!(
            north_report.tracks[0].cdrs[i].status,
            t::CdrStatus::Mapped { start, end }
        );
    }
    // Analyze alignment evidence directly; do not forge an extracted document ref.
    use base64::{Engine as _, engine::general_purpose::STANDARD};
    let input = format!(">row-a\n--{seq}--\n>row-b\n--{seq}--\n");
    let imported=call(&c,"import_alignment",json!({"data_base64":STANDARD.encode(input.as_bytes()),"format":"AlignedFasta","alphabet":"Protein","name":"Antibody row fixture"})).await;
    limits.max_candidates = 4;
    let alignment_before=call(&c,"read_alignment",json!({"alignment":imported["alignment"],"row_start":0,"max_rows":2,"column_start":0,"max_columns":200})).await;
    let row = imported["rows"][0]["id"].clone();
    let ar = call(
        &c,
        "analyze_alignment_antibody",
        json!({"alignment":imported["alignment"],"row_id":row,"options":options,"limits":limits,"selection":canonical}),
    )
    .await;
    assert_eq!(ar["retained_candidates"], 1);
    assert_eq!(
        ar["source"]["alignment_revision"],
        imported["alignment"]["revision"]
    );
    let mut text = String::new();
    let mut start = 0;
    loop {
        let chunk = call(
            &c,
            "read_artifact",
            json!({"artifact_id":ar["artifact_id"],"start":start,"max_bytes":16384}),
        )
        .await;
        text.push_str(chunk["text"].as_str().unwrap());
        if chunk["done"] == true {
            break;
        }
        start = chunk["next_start"].as_u64().unwrap();
        assert!(text.len() < 4 * 1024 * 1024);
    }
    let full: collagene_core::protein::antibody_alignment::Report =
        serde_json::from_str(&text).unwrap();
    full.validate_binding(ar["context_revision"].as_str().unwrap())
        .unwrap();
    assert!(full.at_column(0, 0).is_none());
    assert_eq!(full.at_column(0, 2).unwrap().source_index, 0);
    let other=call(&c,"analyze_alignment_antibody",json!({"alignment":imported["alignment"],"row_id":imported["rows"][1]["id"],"options":options,"limits":limits,"selection":canonical})).await;
    assert_ne!(ar["context_revision"], other["context_revision"]);
    reject(&c,"analyze_alignment_antibody",json!({"alignment":imported["alignment"],"row_id":"unknown","options":options,"limits":limits,"selection":canonical})).await;
    let mut stale = imported["alignment"].clone();
    stale["revision"] = json!("f".repeat(64));
    reject(
        &c,
        "analyze_alignment_antibody",
        json!({"alignment":stale,"row_id":row,"options":options,"limits":limits,"selection":canonical}),
    )
    .await;
    let north_alignment = call(&c, "analyze_alignment_antibody", json!({"alignment":imported["alignment"],"row_id":row,"options":options,"limits":limits,"selection":north})).await;
    assert_eq!(
        north_alignment["selection"]["region_definition"],
        "North2011"
    );
    let north_full: collagene_core::protein::antibody_alignment::Report =
        serde_json::from_str(&artifact_text(&c, &north_alignment["artifact_id"]).await).unwrap();
    north_full
        .validate_binding(north_alignment["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(north_full.analysis.selection, north);
    assert_eq!(north_full.at_column(0, 24).unwrap().source_index, 22);
    assert_eq!(
        north_full.at_column(0, 24).unwrap().region,
        Some(t::Region::Cdr1)
    );
    assert_eq!(north_full.at_column(0, 98).unwrap().source_index, 96);
    assert_eq!(
        north_full.at_column(0, 98).unwrap().region,
        Some(t::Region::Cdr3)
    );
    assert!(north_full.at_column(0, 98).unwrap().assignment.is_none());
    assert_eq!(call(&c,"read_alignment",json!({"alignment":imported["alignment"],"row_start":0,"max_rows":2,"column_start":0,"max_columns":200})).await,alignment_before);
    assert_eq!(call(&c, "list_documents", json!({})).await, before);
    c.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn mouse_antibody_sdk_binds_explicit_heavy_reference_scope_and_refuses_extrapolation() {
    use collagene_core::antibody_numbering::{
        self as n, domain_candidates as d, domain_tracks as t,
    };
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    // Captured canonical V + authored ARDY loop + captured J/FR4. This tests
    // conditional routing and identity, not biological classification accuracy.
    let sequence = "QIQLQQSGPELVKPGASVKISCKASGYTFTDYYINWVKQRPGQGLEWIGWIYPGSGNTKYNEKFKGKATLTVDTSSSTAYMQLSSLTSEDSAVYFCARDYWGTGTTVTVSS";
    let imported = call(
        &client,
        "import_compat_sequence",
        json!({
            "text":format!(">synthetic_mouse_reference_query\n{sequence}\n"),
            "profile":{"Fasta":{"alphabet":"Protein"}}
        }),
    )
    .await;
    let document = json!({"id":imported["documents"][0]["id"],"revision":imported["documents"][0]["revision"]});
    let before = call(&client, "list_documents", json!({})).await;
    let options = d::Options {
        references: n::v_mapping::ReferenceSelection {
            corpus: n::references::pin(n::references::MOUSE_IGH_ID).unwrap(),
            loci: vec![n::v_mapping::Locus::Heavy],
        },
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 1,
    };
    let limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: 4,
    };
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::Imgt,
        region_definition: t::RegionDefinition::Imgt,
    };
    let arguments =
        json!({"document":document,"options":options,"limits":limits,"selection":selection});
    let output = call(&client, "analyze_antibody", arguments.clone()).await;
    assert!(output["retained_candidates"].as_u64().unwrap() > 0);
    assert_eq!(
        output["references"],
        serde_json::to_value(&options.references).unwrap()
    );
    let report: t::Report =
        serde_json::from_str(&artifact_text(&client, &output["artifact_id"]).await).unwrap();
    assert_eq!(report.evidence.options.references, options.references);
    assert_eq!(report.evidence.v_evidence.selection, options.references);
    assert_eq!(
        report.evidence.v_evidence.mappings[0]
            .training_alleles
            .len(),
        92
    );
    assert_eq!(
        report.evidence.v_evidence.mappings[0].omitted_alleles.len(),
        3
    );
    assert!(
        report
            .tracks
            .iter()
            .all(|track| track.locus == n::v_mapping::Locus::Heavy)
    );
    report
        .validate_binding(output["context_revision"].as_str().unwrap())
        .unwrap();
    let mut light = arguments.clone();
    light["options"]["references"]["loci"] = json!(["Kappa"]);
    reject(&client, "analyze_antibody", light).await;
    let mut admitted = arguments.clone();
    admitted["selection"] =
        json!({"numbering_scheme":"Kabat1991", "region_definition":"North2011"});
    let result = call(&client, "analyze_antibody", admitted).await;
    let alternate: t::Report =
        serde_json::from_str(&artifact_text(&client, &result["artifact_id"]).await).unwrap();
    alternate
        .validate_binding(result["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(alternate.evidence, report.evidence);
    assert!(
        alternate
            .tracks
            .iter()
            .any(
                |track| track.residues.iter().any(|row| row.source_index == 21
                    && row
                        .assignment
                        .as_ref()
                        .is_some_and(|a| a.position.to_string() == "22"))
            )
    );
    let mut unsupported = arguments.clone();
    unsupported["selection"]["numbering_scheme"] = "AHo2001".into();
    reject(&client, "analyze_antibody", unsupported).await;
    let mut unsupported = arguments.clone();
    unsupported["selection"]["region_definition"] = "AbM".into();
    reject(&client, "analyze_antibody", unsupported).await;
    let mut unknown_corpus = arguments.clone();
    unknown_corpus["options"]["references"]["corpus"]["id"] = "uninstalled-mouse-corpus".into();
    reject(&client, "analyze_antibody", unknown_corpus).await;
    let mut stale = arguments;
    stale["document"]["revision"] = json!("0".repeat(64));
    reject(&client, "analyze_antibody", stale).await;
    assert!(output.get("species_prediction").is_none());
    assert!(output.get("confidence").is_none());
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn mouse_lambda_sdk_discovers_exact_sources_and_retains_frame_omission_and_end_alternatives()
{
    use collagene_core::antibody_numbering::{
        self as n, domain_candidates as d, domain_tracks as t,
    };
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    let profiles = call(&client, "list_antibody_profiles", json!({})).await;
    let profile = profiles["profiles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|profile| profile["references"]["corpus"]["id"] == "ogrdb-mouse-c57bl6j-lambda-v1")
        .unwrap();
    assert_eq!(profile["references"]["loci"], json!(["Lambda"]));
    assert_eq!(profile["v_references"], 3);
    assert_eq!(profile["j_references"], 6);
    assert_eq!(profile["sources"][0]["set_ref"], "OGRDB:C57BL/6J IGLV.1");
    assert_eq!(
        profile["sources"][1]["set_ref"],
        "OGRDB:IGLJ (all strains).1"
    );
    assert!(
        profile["reference_diagnostics"]
            .as_array()
            .unwrap()
            .iter()
            .any(|note| note.as_str().unwrap().contains("opaque"))
    );
    let corpus =
        n::references::load(&n::references::pin(n::references::MOUSE_IGL_ID).unwrap()).unwrap();
    let prefix = corpus
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGLV-DXAF")
        .unwrap()
        .aligned_protein
        .replace('-', "");
    let sequence = format!("{prefix}ARDYFGGGTRLTVLD");
    let imported=call(&client,"import_compat_sequence",json!({"text":format!(">declared lambda reference mosaic\n{sequence}\n"),"profile":{"Fasta":{"alphabet":"Protein"}}})).await;
    let document = json!({"id":imported["documents"][0]["id"],"revision":imported["documents"][0]["revision"]});
    let before = call(&client, "list_documents", json!({})).await;
    let options = d::Options {
        references: serde_json::from_value(profile["references"].clone()).unwrap(),
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 64,
        max_fr4_mismatches: 3,
    };
    let limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: d::MAX_CANDIDATES,
    };
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::Imgt,
        region_definition: t::RegionDefinition::Imgt,
    };
    let args = json!({"document":document,"options":options,"limits":limits,"selection":selection});
    let result = call(&client, "analyze_antibody", args.clone()).await;
    let report: t::Report =
        serde_json::from_str(&artifact_text(&client, &result["artifact_id"]).await).unwrap();
    report
        .validate_binding(result["context_revision"].as_str().unwrap())
        .unwrap();
    let j_start = prefix.len() + 4;
    let lengths = report
        .evidence
        .candidates
        .iter()
        .filter(|candidate| {
            candidate.v_endpoint == prefix.len() && candidate.cdr3.anchors.j_anchor_index == j_start
        })
        .map(|candidate| candidate.fr4.len())
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(
        lengths,
        [10, 11]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()
    );
    assert!(
        report
            .evidence
            .reference_diagnostics
            .iter()
            .any(|note| note.contains("UWMQ"))
    );
    let mut wrong = args.clone();
    wrong["options"]["references"]["loci"] = json!(["Kappa"]);
    reject(&client, "analyze_antibody", wrong).await;
    let mut alternate_args = args.clone();
    alternate_args["selection"]["numbering_scheme"] = json!("Chothia1997");
    let result = call(&client, "analyze_antibody", alternate_args).await;
    let alternate: t::Report =
        serde_json::from_str(&artifact_text(&client, &result["artifact_id"]).await).unwrap();
    alternate
        .validate_binding(result["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(alternate.evidence, report.evidence);
    let actual = alternate
        .evidence
        .candidates
        .iter()
        .find(|candidate| {
            candidate.v_endpoint == prefix.len()
                && candidate.cdr3.anchors.j_anchor_index == j_start
                && candidate.fr4.len() == 11
        })
        .unwrap();
    let tail = alternate
        .tracks
        .iter()
        .find(|track| track.candidate_id == actual.id)
        .unwrap();
    let last = tail.residues.last().unwrap();
    assert_eq!((last.source_index, last.residue), (j_start + 10, 'D'));
    assert!(last.assignment.is_none());
    assert_eq!(last.region, Some(t::Region::Fr4));
    assert!(tail.issues.iter().any(|issue| matches!(&issue.issue, n::alternate_tracks::IssueKind::UnresolvedJCorrespondence { source_index, reference_position } if *source_index == j_start + 10 && reference_position.to_string() == "128")));
    let mut unsupported = args.clone();
    unsupported["selection"]["numbering_scheme"] = json!("Martin2008");
    reject(&client, "analyze_antibody", unsupported).await;
    let mut stale = args;
    stale["document"]["revision"] = json!("0".repeat(64));
    reject(&client, "analyze_antibody", stale).await;
    assert_eq!(call(&client, "list_documents", json!({})).await, before);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn martin_abm_discovery_and_actual_source_artifact_keep_numbering_independent() {
    use collagene_core::antibody_numbering::{
        self as n, domain_candidates as d, domain_tracks as t,
    };
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    let discovery = call(&client, "list_antibody_profiles", json!({})).await;
    let human = discovery["profiles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["references"]["corpus"]["id"] == "ogrdb-human-ig-vj")
        .unwrap();
    assert!(
        human["numbering_schemes"]
            .as_array()
            .unwrap()
            .iter()
            .any(|s| s == "Martin2008")
    );
    assert!(
        human["region_definitions"]
            .as_array()
            .unwrap()
            .iter()
            .any(|s| s == "AbM")
    );
    let sequence = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVAAADAWGQGTLVTVSS";
    let imported = call(
        &client,
        "import_compat_sequence",
        json!({
            "text":format!(">Martin independent source\n{sequence}\n"),
            "profile":{"Fasta":{"alphabet":"Protein"}}
        }),
    )
    .await;
    let document = json!({"id":imported["documents"][0]["id"],"revision":imported["documents"][0]["revision"]});
    let inventory = call(&client, "list_documents", json!({})).await;
    let options = d::Options {
        references: n::v_mapping::ReferenceSelection::human_all(),
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 1,
    };
    let limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: 4,
    };
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::Martin2008,
        region_definition: t::RegionDefinition::AbM,
    };
    let args = json!({"document":document,"options":options,"limits":limits,"selection":selection});
    let response = call(&client, "analyze_antibody", args.clone()).await;
    let report: t::Report =
        serde_json::from_str(&artifact_text(&client, &response["artifact_id"]).await).unwrap();
    report
        .validate_binding(response["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(report.selection, selection);
    assert_eq!(
        report.tracks[0].cdrs[0].status,
        t::CdrStatus::Mapped { start: 25, end: 35 }
    );
    assert_eq!(
        report.tracks[0]
            .residues
            .iter()
            .find(|r| r.source_index == 83)
            .unwrap()
            .assignment
            .as_ref()
            .unwrap()
            .position
            .to_string(),
        "80"
    );
    let mut changed = args.clone();
    changed["selection"]["region_definition"] = json!("Imgt");
    let imgt = call(&client, "analyze_antibody", changed).await;
    assert_ne!(response["context_revision"], imgt["context_revision"]);
    let other: t::Report =
        serde_json::from_str(&artifact_text(&client, &imgt["artifact_id"]).await).unwrap();
    assert_eq!(report.evidence, other.evidence);
    assert_eq!(
        report.tracks[0]
            .residues
            .iter()
            .map(|r| &r.assignment)
            .collect::<Vec<_>>(),
        other.tracks[0]
            .residues
            .iter()
            .map(|r| &r.assignment)
            .collect::<Vec<_>>()
    );
    let mut stale = args;
    stale["document"]["revision"] = json!("0".repeat(64));
    reject(&client, "analyze_antibody", stale).await;
    assert_eq!(call(&client, "list_documents", json!({})).await, inventory);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn discovery_supplies_exact_rhesus_and_tcr_pins_for_source_bound_readonly_analysis() {
    use collagene_core::antibody_numbering::{
        self as n, domain_candidates as d, domain_tracks as t,
    };
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    let catalogue = call(&client, "list_antibody_profiles", json!({})).await;
    let profiles = catalogue["profiles"].as_array().unwrap();
    let profile = profiles
        .iter()
        .find(|profile| profile["references"]["corpus"]["id"] == n::references::rhesus_lambda::ID)
        .unwrap();
    assert_eq!(profile["taxonomy"]["taxonomy_id"], "NCBITAXON:9544");
    assert_eq!(profile["v_references"], 398);
    assert_eq!(profile["j_references"], 14);
    assert_eq!(profile["references"]["loci"], json!(["Lambda"]));
    assert_eq!(
        profile["sources"][0]["excluded"].as_array().unwrap().len(),
        25
    );
    assert_eq!(profile["numbering_schemes"], json!(["Imgt"]));
    let human_tcr = profiles
        .iter()
        .find(|profile| profile["references"]["corpus"]["id"] == n::references::HUMAN_TCR_ID)
        .unwrap();
    assert_eq!(human_tcr["numbering_schemes"], json!(["Imgt"]));
    assert_eq!(human_tcr["region_definitions"], json!(["Imgt"]));
    let references: n::v_mapping::ReferenceSelection =
        serde_json::from_value(profile["references"].clone()).unwrap();
    let corpus = n::references::load(&references.corpus).unwrap();
    // Both literal components are documented provider-true/ORF coding records;
    // using them is no claim of a functional rearranged receptor.
    let v = corpus
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGLV0-5QRY*05")
        .unwrap();
    let j = corpus
        .j_entries()
        .iter()
        .find(|entry| entry.label == "IGLJ0-YXJH*01")
        .unwrap();
    let peptide = format!(
        "{}ARDY{}",
        v.aligned_protein.replace('-', ""),
        j.fr4_protein
    );
    let imported = call(
        &client,
        "import_compat_sequence",
        json!({
            "text": format!(">declared source-reference mosaic\n{peptide}\n"),
            "profile": {"Fasta": {"alphabet": "Protein"}},
        }),
    )
    .await;
    let document = json!({
        "id": imported["documents"][0]["id"],
        "revision": imported["documents"][0]["revision"],
    });
    let inventory = call(&client, "list_documents", json!({})).await;
    let options = d::Options {
        references,
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 0,
    };
    let limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: d::MAX_CANDIDATES,
    };
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::Imgt,
        region_definition: t::RegionDefinition::Imgt,
    };
    let args =
        json!({"document": document, "options": options, "limits": limits, "selection": selection});
    let response = call(&client, "analyze_antibody", args.clone()).await;
    let report: t::Report =
        serde_json::from_str(&artifact_text(&client, &response["artifact_id"]).await).unwrap();
    assert_eq!(report.evidence.options.references, options.references);
    assert_eq!(
        report.evidence.v_evidence.mappings[0]
            .training_alleles
            .len(),
        398
    );
    assert!(
        report
            .evidence
            .candidates
            .iter()
            .flat_map(|candidate| &candidate.j_matches)
            .any(|matched| matched.allele_refs.contains(&j.allele_ref))
    );
    assert!(
        report
            .tracks
            .iter()
            .all(|track| track.locus == n::v_mapping::Locus::Lambda)
    );
    let mut stale = args.clone();
    stale["options"]["references"]["corpus"]["content_hash"] = json!("0".repeat(64));
    reject(&client, "analyze_antibody", stale).await;
    let mut cross_locus = args;
    cross_locus["options"]["references"]["loci"] = json!(["Heavy"]);
    reject(&client, "analyze_antibody", cross_locus).await;
    assert_eq!(call(&client, "list_documents", json!({})).await, inventory);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn aho_mcp_keeps_actual_primary_internal_anchor_and_refuses_tcr_substitution() {
    use collagene_core::antibody_numbering::{
        self as n, domain_candidates as d, domain_tracks as t,
    };
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    let catalogue = call(&client, "list_antibody_profiles", json!({})).await;
    let human = catalogue["profiles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["references"]["corpus"]["id"] == n::references::HUMAN_IG_ID)
        .unwrap();
    let mut references: n::v_mapping::ReferenceSelection =
        serde_json::from_value(human["references"].clone()).unwrap();
    references.loci = vec![n::v_mapping::Locus::Heavy];
    // Same exact native owner fixture: source28 F is independently established
    // by the admitted primary heavy gap28 class as AHo31, not total-loop fitting.
    let peptide = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARDYGMDVAAADAWGQGTLVTVSS";
    assert_eq!(peptide.as_bytes()[28], b'F');
    let imported = call(
        &client,
        "import_compat_sequence",
        json!({
            "text": format!(">declared AHo reference fixture\n{peptide}\n"),
            "profile": {"Fasta": {"alphabet": "Protein"}},
        }),
    )
    .await;
    let document = json!({"id": imported["documents"][0]["id"], "revision": imported["documents"][0]["revision"]});
    let inventory = call(&client, "list_documents", json!({})).await;
    let options = d::Options {
        references,
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 1,
    };
    let limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: d::MAX_CANDIDATES,
    };
    let selection = t::Selection {
        numbering_scheme: t::NumberingScheme::AHo2001,
        region_definition: t::RegionDefinition::Imgt,
    };
    let args =
        json!({"document": document, "options": options, "limits": limits, "selection": selection});
    let response = call(&client, "analyze_antibody", args.clone()).await;
    let report: t::Report =
        serde_json::from_str(&artifact_text(&client, &response["artifact_id"]).await).unwrap();
    report
        .validate_binding(response["context_revision"].as_str().unwrap())
        .unwrap();
    assert_eq!(report.selection, selection);
    assert!(report.tracks.iter().flat_map(|track| &track.residues).any(|row| {
        row.source_index == 28 && row.assignment.as_ref().is_some_and(|assignment| {
            assignment.position == n::Position { number: 31, insertion: n::Insertion::None }
                && matches!(&assignment.evidence, t::AssignmentEvidence::PrimaryAHoAnchor { fact_id } if fact_id == "primary-heavy-gap28")
        })
    }));
    let tcr = catalogue["profiles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["references"]["corpus"]["id"] == n::references::HUMAN_TCR_ID)
        .unwrap();
    let mut unsupported = args;
    unsupported["options"]["references"] = tcr["references"].clone();
    reject(&client, "analyze_antibody", unsupported).await;
    assert_eq!(call(&client, "list_documents", json!({})).await, inventory);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn exact_full_imgt_ig_scopes_are_discoverable_and_analyze_without_taxonomy_substitution() {
    use collagene_core::antibody_numbering::{
        self as n, domain_candidates as d, domain_tracks as t,
    };
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    let discovery = call(&client, "list_antibody_profiles", json!({})).await;
    let profiles = discovery["profiles"].as_array().unwrap();
    assert_eq!(profiles.len(), 12);
    let bytes = serde_json::to_vec(&discovery).unwrap().len();
    assert!(bytes > 512 * 1024 && bytes <= 1024 * 1024);
    for (id, taxon, v, j) in [
        (n::references::imgt_ig::RAT_ID, "NCBITAXON:10116", 329, 12),
        (n::references::imgt_ig::RABBIT_ID, "NCBITAXON:9986", 134, 25),
        (n::references::imgt_ig::PIG_ID, "NCBITAXON:9823", 64, 19),
        (n::references::imgt_ig::MOUSE_ID, "NCBITAXON:10090", 644, 21),
        (n::references::imgt_ig::ALPACA_ID, "NCBITAXON:30538", 74, 6),
        (n::references::imgt_ig::RHESUS_ID, "NCBITAXON:9544", 400, 22),
    ] {
        let profile = profiles
            .iter()
            .find(|profile| profile["references"]["corpus"]["id"] == id)
            .unwrap();
        let selection: n::v_mapping::ReferenceSelection =
            serde_json::from_value(profile["references"].clone()).unwrap();
        selection.validate().unwrap();
        assert_eq!(profile["taxonomy"]["taxonomy_id"], taxon);
        assert_eq!(profile["license"], "CC-BY-4.0");
        assert_eq!(profile["v_references"], v);
        assert_eq!(profile["j_references"], j);
        assert_eq!(
            profile["references"]["loci"],
            if id == n::references::imgt_ig::ALPACA_ID {
                json!(["Heavy"])
            } else {
                json!(["Heavy", "Kappa", "Lambda"])
            }
        );
        assert_eq!(
            profile["numbering_schemes"],
            if id == n::references::imgt_ig::MOUSE_ID {
                json!(["Imgt", "Kabat1991", "Chothia1997"])
            } else {
                json!(["Imgt"])
            }
        );
        assert!(profile["source_policy"].get("PinnedColumns").is_some());
    }
    let pig = profiles
        .iter()
        .find(|profile| profile["references"]["corpus"]["id"] == n::references::imgt_ig::PIG_ID)
        .unwrap();
    let mut references: n::v_mapping::ReferenceSelection =
        serde_json::from_value(pig["references"].clone()).unwrap();
    // This existing literal lambda query declares its locus independently of
    // the full source discovery roster; no first-model/label-based inference.
    references.loci = vec![n::v_mapping::Locus::Lambda];
    let corpus = n::references::load(&references.corpus).unwrap();
    let v = corpus
        .v_entries()
        .iter()
        .find(|entry| entry.label == "IGLV2-6*01")
        .unwrap();
    let j = corpus
        .j_entries()
        .iter()
        .find(|entry| entry.label == "IGLJ2*01")
        .unwrap();
    let protein = format!(
        "{}ARDY{}",
        v.aligned_protein.replace('-', ""),
        j.fr4_protein
    );
    let imported = call(&client, "import_compat_sequence", json!({
        "text": format!(">explicit reference mosaic, not a biological species assertion\n{protein}\n"),
        "profile": {"Fasta": {"alphabet": "Protein"}},
    })).await;
    let inventory = call(&client, "list_documents", json!({})).await;
    let options = d::Options {
        references,
        v_scoring: n::v_mapping::Scoring {
            observed_reward: 5,
            frequency_bonus: 8,
            unseen_penalty: -6,
            gap_open: -12,
            gap_extend: -2,
            minimum_score: 300,
        },
        min_cdr3_residues: 2,
        max_cdr3_residues: 60,
        max_fr4_mismatches: 0,
    };
    let limits = d::Limits {
        v_mapping: n::v_mapping::Limits {
            max_cells: n::profile::MAX_CELLS,
            max_endpoints_per_locus: n::profile::MAX_ENDPOINTS,
            max_trace_states: n::profile::MAX_TRACE_STATES,
        },
        max_scan_windows: d::MAX_SCAN_WINDOWS,
        max_candidates: d::MAX_CANDIDATES,
    };
    let args = json!({
        "document": {"id": imported["documents"][0]["id"], "revision": imported["documents"][0]["revision"]},
        "options": options, "limits": limits,
        "selection": {"numbering_scheme": "Imgt", "region_definition": "Imgt"},
    });
    let response = call(&client, "analyze_antibody", args.clone()).await;
    let report: t::Report =
        serde_json::from_str(&artifact_text(&client, &response["artifact_id"]).await).unwrap();
    assert_eq!(report.evidence.options.references, options.references);
    assert_eq!(
        report.evidence.v_evidence.mappings[0]
            .training_alleles
            .len(),
        20
    );
    assert_eq!(
        report.evidence.v_evidence.mappings[0].omitted_alleles.len(),
        3
    );
    let mut mismatched_pin = args;
    mismatched_pin["options"]["references"]["corpus"]["id"] = n::references::imgt_ig::RAT_ID.into();
    reject(&client, "analyze_antibody", mismatched_pin).await;
    assert_eq!(call(&client, "list_documents", json!({})).await, inventory);
    client.cancel().await.unwrap();
    server.await.unwrap();
}
