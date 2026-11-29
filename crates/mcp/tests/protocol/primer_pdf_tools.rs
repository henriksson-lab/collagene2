use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    cloning::pcr::primers::{
        BindingOptions, ThermoConditions,
        design::{Criteria, PrimerSearchSettings},
    },
    sequence::analysis::Primer,
};
use collagene_mcp::server::CollageneServer;
use rmcp::{ServiceExt, model::CallToolRequestParams};
use serde_json::{Value, json};

#[tokio::test]
async fn primer_evidence_design_pdf_artifacts_and_provider_selection_contracts() {
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    macro_rules! call {
        ($name:expr,$args:expr) => {{
            let args: Value = $args;
            let result = client
                .call_tool(
                    CallToolRequestParams::new($name)
                        .with_arguments(args.as_object().unwrap().clone()),
                )
                .await
                .unwrap();
            assert_ne!(
                result.is_error,
                Some(true),
                "{}: {:?}",
                $name,
                result.content
            );
            result.structured_content.unwrap()
        }};
    }
    macro_rules! reject {
        ($name:expr,$args:expr) => {{
            let args: Value = $args;
            let result = client
                .call_tool(
                    CallToolRequestParams::new($name)
                        .with_arguments(args.as_object().unwrap().clone()),
                )
                .await;
            assert!(
                result.is_err() || result.unwrap().is_error == Some(true),
                "accepted invalid {}",
                $name
            );
        }};
    }
    let tools = client.list_all_tools().await.unwrap();
    assert_eq!(tools.len(), collagene_mcp::CURRENT_TOOL_COUNT);
    for name in [
        "analyze_primer",
        "design_primers",
        "list_source_sequences",
        "export_protocol_pdf",
    ] {
        assert!(tools.iter().any(|t| t.name == name));
    }
    let schema = &tools
        .iter()
        .find(|t| t.name == "import_url")
        .unwrap()
        .input_schema;
    assert!(schema["properties"].get("sequence_id").is_some());
    assert!(
        !schema["required"]
            .as_array()
            .unwrap()
            .contains(&json!("sequence_id"))
    );
    let imported = call!(
        "import_document",
        json!({"text":">template\nACGACCCCGGGGTAAC\n>left\nAAAACCCC\n>right\nCCCCGGGG\n>target\nAAAACCCCGGGG\n"})
    );
    let reference = |name: &str| {
        let d = imported["documents"]
            .as_array()
            .unwrap()
            .iter()
            .find(|d| d["name"] == name)
            .unwrap();
        json!({"id":d["id"],"revision":d["revision"]})
    };
    let source = reference("template");
    let primer = Primer::new("forward", "ACGA", "GG").unwrap();
    let query = json!({"document":source,"primer":primer,"conditions":ThermoConditions::default(),"binding_options":BindingOptions::default(),"partner":Primer::new("reverse","GTTA","CC").unwrap()});
    let report = call!("analyze_primer", query.clone());
    assert_eq!(report["analysis"]["ordered_sequence"], "GGACGA");
    assert_eq!(report["analysis"]["annealing_gc"]["minimum_fraction"], 0.5);
    assert_eq!(report["binding_count"], 1);
    assert_eq!(report["bindings"][0]["start"], 0);
    assert_eq!(report["bindings"][0]["three_prime_exact"], 4);
    assert_eq!(report["search_truncated"], false);
    let evidence = call!(
        "read_artifact",
        json!({"artifact_id":report["artifact_id"],"start":0,"max_bytes":16384})
    );
    let evidence: Value = serde_json::from_str(evidence["text"].as_str().unwrap()).unwrap();
    assert_eq!(evidence["document"], source);
    assert!(evidence["engine_version"].is_string());
    let mixed_conditions = ThermoConditions {
        model: collagene_core::cloning::pcr::primers::thermodynamics::SaltModel::Owczarzy2008 {
            sodium_molar: 0.0,
            potassium_molar: 0.05,
            protonated_tris_molar: 0.005,
            magnesium: collagene_core::cloning::pcr::primers::thermodynamics::Magnesium::Free {
                molar: 0.0015,
            },
        },
        total_strand_molar: 500e-9,
    };
    let mixed = call!(
        "analyze_primer",
        json!({"document":source,"primer":Primer::new("mixed buffer","ACGACCCCGGGGTAAC","").unwrap(),"conditions":mixed_conditions,"binding_options":BindingOptions::default(),"partner":null})
    );
    let mixed_tm = &mixed["analysis"]["tm"];
    assert_eq!(mixed_tm["paired_length"], 16);
    assert_eq!(
        mixed_tm["correction"]["ReciprocalTemperature"]["branch"],
        "CompetingIons"
    );
    assert_eq!(
        mixed_tm["correction"]["ReciprocalTemperature"]["free_magnesium_molar"],
        0.0015
    );
    assert!(mixed_tm["parameter_revision"].as_str().unwrap().len() == 64);
    assert!(mixed_tm.get("salt_corrected_delta_s").is_none());
    reject!(
        "analyze_primer",
        json!({"document":source,"primer":primer,"conditions":{"sodium_molar":0.05,"total_strand_molar":500e-9},"binding_options":BindingOptions::default(),"partner":null})
    );
    let mut stale = query;
    stale["document"]["revision"] = json!("stale");
    reject!("analyze_primer", stale);
    let options = PrimerSearchSettings {
        min_length: 8,
        max_length: 8,
        criteria: Criteria {
            target_tm_c: 20.,
            max_tm_difference_c: 100.,
            min_gc_fraction: 0.,
            max_gc_fraction: 1.,
            max_homopolymer: 20,
            max_three_prime_complementarity: 20,
            ..Default::default()
        },
    }
    .fixed_interval(0, 16, "AA".into(), "TT".into())
    .unwrap();
    let design = call!(
        "design_primers",
        json!({"document":source,"options":options})
    );
    assert_eq!(design["count"], 1);
    assert_eq!(
        design["pairs"][0]["forward"]["primer"]["annealing"]["bases"],
        "ACGACCCC"
    );
    assert_eq!(
        design["pairs"][0]["reverse"]["primer"]["annealing"]["bases"],
        "GTTACCCC"
    );
    assert_eq!(design["pairs"][0]["ordered_product_length"], 20);
    let mut ignored_old_position = serde_json::to_value(&options).unwrap();
    ignored_old_position["target_start"] = json!(0);
    reject!(
        "design_primers",
        json!({"document":source,"options":ignored_old_position})
    );
    reject!(
        "design_primers",
        json!({"document":source,"options":{
            "target_start":0,"target_end":16,"min_length":8,"max_length":8,
            "target_tm_c":20.0,"max_tm_difference_c":100.0,
            "min_gc_fraction":0.0,"max_gc_fraction":1.0,
            "max_homopolymer":20,"max_three_prime_complementarity":20,
            "conditions":ThermoConditions::default(),"max_pairs":1,
            "forward_tail":"AA","reverse_tail":"TT"
        }})
    );
    reject!(
        "design_primers",
        json!({"document":{"id":source["id"],"revision":"stale"},"options":options})
    );
    // Invalid provider/selection combinations fail before any network access.
    reject!("list_source_sequences", json!({"url":"not-a-provider"}));
    reject!("import_url", json!({"url":"NC_001422.1","sequence_id":9}));
    let plan = call!(
        "propose_plan",
        json!({"standard": null,"name":"PCR α protocol","target":reference("target"),"inputs":[{"id":"left","document":reference("left")},{"id":"right","document":reference("right")}],"steps":[{"Overlap":{"fragments":[{"Input":"left"},{"Input":"right"}],"overlaps":[4],"circular":false}}]})
    );
    let exported = call!(
        "export_protocol_pdf",
        json!({"plan_revision":plan["plan_revision"]})
    );
    assert_eq!(exported["status"], "ConsistentUnderAssumptions");
    assert_eq!(exported["target_revision"], reference("target")["revision"]);
    assert_eq!(exported["mime_type"], "application/pdf");
    let mut encoded = String::new();
    let mut offset = 0u64;
    loop {
        let chunk = call!(
            "read_artifact",
            json!({"artifact_id":exported["artifact_id"],"start":offset,"max_bytes":16384})
        );
        assert_eq!(chunk["encoding"], "base64");
        assert_eq!(chunk["mime_type"], "application/pdf");
        encoded.push_str(chunk["text"].as_str().unwrap());
        offset = chunk["next_start"].as_u64().unwrap();
        if chunk["done"] == true {
            break;
        }
    }
    let pdf = STANDARD.decode(encoded).unwrap();
    assert!(pdf.starts_with(b"%PDF-"));
    assert!(pdf.ends_with(b"%%EOF") || pdf.ends_with(b"%%EOF\n"));
    assert_eq!(pdf.len() as u64, exported["bytes"].as_u64().unwrap());
    assert_eq!(
        blake3::hash(&pdf).to_hex().as_str(),
        exported["artifact_id"].as_str().unwrap()
    );
    assert_eq!(
        call!(
            "export_protocol_pdf",
            json!({"plan_revision":plan["plan_revision"]})
        )["artifact_id"],
        exported["artifact_id"]
    );
    reject!("export_protocol_pdf", json!({"plan_revision":"unknown"}));
    // Read-only scientific/export tools have not created product documents.
    assert_eq!(
        call!("list_documents", json!({}))["documents"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn supplied_pool_sdk_keeps_intended_roles_exact_and_exports_native_sequence_evidence() {
    use collagene_core::{
        cloning::pcr::pool,
        documents::workspace::{self, Workspace},
        material::lineage::EventBinding,
    };
    use collagene_model::{Molecule, Sequence, Topology};
    use collagene_oligo_binding::{Collection, Oligo, Options};
    let (a, b) = tokio::io::duplex(65536);
    let server = tokio::spawn(async {
        CollageneServer::default()
            .serve(a)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(b).await.unwrap();
    macro_rules! call {
        ($name:expr,$args:expr) => {{
            let args: Value = $args;
            let result = client
                .call_tool(
                    CallToolRequestParams::new($name)
                        .with_arguments(args.as_object().unwrap().clone()),
                )
                .await
                .unwrap();
            assert_ne!(result.is_error, Some(true), "{:?}", result.content);
            result.structured_content.unwrap()
        }};
    }
    let workspace = Workspace::from_documents(
        "pool",
        vec![Molecule::dna("supplied template", "AAAACCCCGGGG", Topology::Linear).unwrap()],
        0,
    )
    .unwrap();
    let bytes = workspace::save_workspace(&workspace).unwrap();
    let imported = call!(
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(&bytes)})
    );
    let reference =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    let doc = &workspace.documents[0];
    let request = pool::Request {
        collection: Collection {
            oligos: vec![
                Oligo {
                    id: "F".into(),
                    name: "forward".into(),
                    ordered: Sequence::dna("GGAAAA").unwrap(),
                    declared_tail_length: 2,
                },
                Oligo {
                    id: "R".into(),
                    name: "reverse".into(),
                    ordered: Sequence::dna("TTCCCC").unwrap(),
                    declared_tail_length: 2,
                },
            ],
        },
        references: vec![pool::Reference {
            id: "template".into(),
            event: EventBinding {
                document_id: doc.id.clone(),
                event_id: doc.head_event.clone().unwrap(),
                revision: doc.head.clone(),
            },
        }],
        intended: vec![pool::IntendedAmplicon {
            pair_id: "intended".into(),
            forward_id: "F".into(),
            reverse_id: "R".into(),
            reference_id: "template".into(),
            template_start: 0,
            template_length: 12,
        }],
        conditions: ThermoConditions::default(),
        structures: Some(pool::StructureSettings::default()),
        binding_options: Options {
            minimum_annealing_length: 4,
            maximum_extra_unpaired: 0,
            maximum_mismatches: 0,
            minimum_three_prime_pairing: 4,
            minimum_score: 8,
            ..Options::default()
        },
        limits: pool::Limits {
            max_hits: 64,
            ..pool::Limits::default()
        },
    };
    // The current contract requires the field even when energy is not requested.
    let tools = client.list_tools(Default::default()).await.unwrap().tools;
    let tool = tools
        .iter()
        .find(|tool| tool.name == "analyze_primer_pool")
        .unwrap();
    let schema = serde_json::to_value(&tool.input_schema).unwrap();
    let request_schema = &schema["properties"]["request"];
    let request_schema = if let Some(reference) = request_schema["$ref"].as_str() {
        schema
            .pointer(reference.strip_prefix('#').unwrap())
            .unwrap()
    } else {
        request_schema
    };
    assert!(
        request_schema["required"]
            .as_array()
            .unwrap()
            .iter()
            .any(|field| field == "structures")
    );
    let structure_schema = &request_schema["properties"]["structures"];
    assert!(
        structure_schema["anyOf"]
            .as_array()
            .is_some_and(|branches| branches.iter().any(|branch| branch["type"] == "null"))
            || structure_schema["type"]
                .as_array()
                .is_some_and(|types| types.iter().any(|kind| kind == "null"))
    );
    let mut no_energy = serde_json::to_value(&request).unwrap();
    no_energy["structures"] = Value::Null;
    let plain = call!(
        "analyze_primer_pool",
        json!({"workspace":reference,"request":no_energy})
    );
    assert_eq!(plain["reference_energies"], Value::Null);
    no_energy.as_object_mut().unwrap().remove("structures");
    let missing = client
        .call_tool(
            CallToolRequestParams::new("analyze_primer_pool").with_arguments(
                json!({"workspace":reference,"request":no_energy})
                    .as_object()
                    .unwrap()
                    .clone(),
            ),
        )
        .await;
    assert!(missing.is_err() || missing.unwrap().is_error == Some(true));
    let result = call!(
        "analyze_primer_pool",
        json!({"workspace":reference,"request":request})
    );
    assert_eq!(result["material_authority"], "none");
    assert_eq!(result["interaction_count"], 3);
    let mut report_text = String::new();
    let mut start = 0;
    loop {
        let artifact = call!(
            "read_artifact",
            json!({"artifact_id":result["artifact_id"],"start":start,"max_bytes":16384})
        );
        report_text.push_str(artifact["text"].as_str().unwrap());
        if artifact["done"] == true {
            break;
        }
        let next = artifact["next_start"].as_u64().unwrap();
        assert!(next > start);
        start = next;
    }
    let report: pool::Report = serde_json::from_str(&report_text).unwrap();
    report.validate_request(&workspace, &request).unwrap();
    let energy = report.structures.as_ref().unwrap();
    assert_eq!(energy.edge_count, 5);
    assert!(energy.usage.work_charge > 0);
    assert_eq!(result["reference_energies"]["edge_count"], 5);
    assert!(matches!(
        energy.edge(&request, 3).unwrap(),
        pool::StructureEdgeState::Native(_)
    ));
    let predicted = report
        .amplicons
        .iter()
        .find(|p| p.intended_indices == [0])
        .unwrap();
    assert_eq!(predicted.sequence.as_str(), "GGAAAACCCCGGGGAA");
    assert!(
        report
            .amplicons
            .iter()
            .any(|p| p.intended_indices.is_empty())
    );
    let mut stale = request;
    stale.references[0].event.revision = "0".repeat(64);
    let rejected = client
        .call_tool(
            CallToolRequestParams::new("analyze_primer_pool").with_arguments(
                json!({"workspace":reference,"request":stale})
                    .as_object()
                    .unwrap()
                    .clone(),
            ),
        )
        .await;
    assert!(rejected.is_err() || rejected.unwrap().is_error == Some(true));
    let exported = call!("export_workspace_archive", reference);
    let unchanged = call!(
        "read_artifact",
        json!({"artifact_id":exported["artifact_id"],"start":0,"max_bytes":16384})
    );
    assert_eq!(
        STANDARD
            .decode(unchanged["text"].as_str().unwrap())
            .unwrap(),
        bytes
    );
    client.cancel().await.unwrap();
    server.await.unwrap();
}
