#[path = "../../../core/tests/common/protocol_quantities.rs"]
mod fixture;
use base64::{Engine as _, engine::general_purpose::STANDARD};
use collagene_core::{
    documents::{history::DocumentHistory, transfer::Candidate, workspace},
    material::lineage as run_lineage,
    output::quantities as q,
    verification,
};
use collagene_mcp::server::CollageneServer;
use collagene_model::{Molecule, Topology};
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
async fn artifact(c: &Client, id: &Value) -> Vec<u8> {
    let mut text = String::new();
    let mut start = 0;
    let encoding;
    loop {
        let p = call(
            c,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        text.push_str(p["text"].as_str().unwrap());
        if p["done"] == true {
            encoding = p["encoding"].as_str().unwrap().to_owned();
            break;
        }
        start = p["next_start"].as_u64().unwrap();
    }
    let bytes = if encoding == "base64" {
        STANDARD.decode(text).unwrap()
    } else {
        text.into_bytes()
    };
    assert_eq!(blake3::hash(&bytes).to_hex().as_str(), id.as_str().unwrap());
    bytes
}
#[tokio::test]
async fn combined_quantity_exports_have_fresh_molecular_receipts_not_arithmetic_acceptance() {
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
    let tools = c.list_tools(Default::default()).await.unwrap();
    assert_eq!(tools.tools.len(), collagene_mcp::CURRENT_TOOL_COUNT);
    let description = tools
        .tools
        .iter()
        .find(|t| t.name == "protocol_quantities")
        .unwrap()
        .description
        .as_ref()
        .unwrap();
    assert!(description.contains("ProtocolHtml") && description.contains("ProtocolPdf"));
    for (wrong_target, missing_quantity) in [(false, false), (true, false), (false, true)] {
        let (mut w, mut r) = fixture::fixture();
        if wrong_target {
            let run = match &r.plan_source {
                q::PlanSource::SavedRun { run_id } => run_lineage::load_run(&w, run_id).unwrap(),
                _ => unreachable!(),
            };
            let wrong = Molecule::dna(
                "Independent wrong protocol target",
                "AGTCCGATGCTACGTT",
                Topology::Linear,
            )
            .unwrap();
            DocumentHistory::new("wrong-protocol-target", wrong.clone())
                .unwrap()
                .contribute(&mut w)
                .unwrap();
            let mut plan = run.plan;
            plan.target_revision = wrong.revision();
            r.plan_source = q::PlanSource::Candidate;
            r.plan_revision = collagene_core::planning::plan::DesignPlan::revision(&plan);
            r.target = fixture::pin(&w, w.documents.len() - 1);
            w.candidates.push(Candidate::new(plan));
        }
        if missing_quantity {
            r.reactions[0].final_volume = None;
        }
        let captured = q::capture(&w, &r).unwrap();
        let mut w = captured.workspace;
        fixture::advance(&mut w, 0, "Later unrelated stock head");
        let before = workspace::save_workspace(&w).unwrap();
        let imported = call(
            &c,
            "import_workspace_archive",
            json!({"data_base64":STANDARD.encode(&before)}),
        )
        .await;
        let reference =
            json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
        for format in ["ProtocolHtml", "ProtocolPdf"] {
            let e=call(&c,"protocol_quantities",json!({"workspace":reference,"task":{"Export":{"quantity_hash":captured.attachment_hash,"format":format}}})).await;
            assert_eq!(e["verified"], false);
            assert_eq!(e["arithmetic_complete"], !missing_quantity);
            assert_eq!(
                e["molecular"]["status"],
                if wrong_target {
                    "Invalid"
                } else {
                    "ConsistentUnderAssumptions"
                }
            );
            assert_eq!(
                e["molecular"]["engine_version"],
                verification::ENGINE_VERSION
            );
            assert_eq!(e["plan_revision"], r.plan_revision);
            assert_eq!(e["target"], serde_json::to_value(&r.target).unwrap());
            assert_eq!(e["inputs"], serde_json::to_value(&r.inputs).unwrap());
            assert!(e["source_workspace_fingerprint"].is_string());
            let bytes = artifact(&c, &e["artifact_id"]).await;
            if format == "ProtocolPdf" {
                assert!(bytes.starts_with(b"%PDF-"));
                assert_eq!(e["filename"], "cloning-protocol-quantities.pdf");
            } else {
                let text = String::from_utf8(bytes).unwrap();
                assert!(
                    text.contains("PCR")
                        && text.contains("template-stock")
                        && text.contains("2000/1 nL")
                        && text.contains(&r.target.event_id)
                );
                assert_eq!(e["filename"], "cloning-protocol-quantities.html");
            }
        }
        let companion=call(&c,"protocol_quantities",json!({"workspace":reference,"task":{"Export":{"quantity_hash":captured.attachment_hash,"format":"Html"}}})).await;
        assert!(companion["molecular"].is_null());
        assert!(companion["source_workspace_fingerprint"].is_null());
        assert_eq!(workspace::save_workspace(&w).unwrap(), before);
    }
    c.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn checked_digest_quantities_keep_the_exact_setup_through_sdk_protocol_exports() {
    use collagene_core::{
        chemistry::{
            methylation::MethylationState,
            tracked_duplex::{GenerationAssumptions, checked_inspection_options},
        },
        cloning::restriction::{
            catalog,
            conditions::{self, setup},
        },
        planning::plan::{DesignPlan, Operation, PlanInput, Source},
    };
    use q::units::{Rational, Volume, VolumeUnit};
    let source = Molecule::dna("Explicit original source", "AAGAATTCTT", Topology::Linear).unwrap();
    let target = Molecule::dna(
        "Independent checked-digest target",
        "AATTCTT",
        Topology::Linear,
    )
    .unwrap();
    let mut frame = workspace::Workspace::from_documents(
        "Checked quantities",
        vec![source.clone(), target.clone()],
        1,
    )
    .unwrap();
    let catalogue = catalog::builtin_catalog().unwrap();
    let volume = |n| Volume::from_unit(Rational::integer(n), VolumeUnit::Microliter).unwrap();
    let plan = DesignPlan {
        standard: None,
        name: "Declared modification-aware digest".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "source".into(),
            revision: source.revision(),
            molecule: source,
        }],
        steps: vec![
            Operation::DeclareSourceModifications {
                template: Source::Input("source".into()),
                assumptions: GenerationAssumptions {
                    host: None,
                    dam: MethylationState::Unmodified,
                    dcm: MethylationState::Unmodified,
                    cpg: MethylationState::Unmodified,
                },
            },
            Operation::CheckedDigest {
                template: Source::Step(0),
                selection: catalog::select(&catalogue, &["ecori".into()]).unwrap(),
                options: checked_inspection_options(),
                fragment_index: 1,
                conditions: Some(conditions::ReactionConditions {
                    schema_version: 2,
                    formulations: vec![conditions::ChosenFormulation {
                        enzyme_id: "ecori".into(),
                        formulation_id: Some("neb-r0101".into()),
                    }],
                    buffer: "rCutSmart".into(),
                    temperature_milli_c: 37000,
                    incubation_minutes: 60,
                    minimum_activity_percent: 1,
                    activity_context: Some("NEB unit-assay relative activity".into()),
                    temperature_context: Some("vendor recommended incubation".into()),
                    setup: Some(setup::Context {
                        final_volume: Some(volume(20)),
                        components_complete: true,
                        substrate: None,
                        components: vec![
                            setup::Component {
                                id: "enzyme".into(),
                                label: "Declared enzyme aliquot".into(),
                                volume: Some(volume(1)),
                                glycerol_fraction: Some(Rational::new(1, 2).unwrap()),
                                enzyme: Some(setup::EnzymeStock {
                                    enzyme_id: "ecori".into(),
                                    formulation_id: "neb-r0101".into(),
                                    units_per_microliter: Some(Rational::integer(10)),
                                }),
                            },
                            setup::Component {
                                id: "other".into(),
                                label: "All other declared components".into(),
                                volume: Some(volume(19)),
                                glycerol_fraction: Some(Rational::ZERO),
                                enzyme: None,
                            },
                        ],
                    }),
                }),
            },
        ],
    };
    let baseline = verification::engine::verify(&plan, &target);
    assert_eq!(baseline.product(1).unwrap().sequence, target.sequence);
    frame.candidates.push(Candidate::new(plan.clone()));
    let request = q::Request {
        name: "Checked digest quantity protocol".into(),
        plan_source: q::PlanSource::Candidate,
        plan_revision: plan.revision(),
        target: fixture::pin(&frame, 1),
        inputs: vec![run_lineage::InputEventBinding {
            input_id: "source".into(),
            event: fixture::pin(&frame, 0),
        }],
        reactions: vec![q::Reaction {
            id: "checked-digest".into(),
            step_index: 1,
            final_volume: Some(volume(20)),
            fill: q::FillPolicy::Unallocated,
            components: vec![
                q::Component {
                    id: "enzyme".into(),
                    label: "Declared enzyme aliquot".into(),
                    source: None,
                    volume: q::VolumeSpec::Direct {
                        volume: Some(volume(1)),
                    },
                },
                q::Component {
                    id: "other".into(),
                    label: "All other declared components".into(),
                    source: None,
                    volume: q::VolumeSpec::Direct {
                        volume: Some(volume(19)),
                    },
                },
            ],
        }],
    };
    let captured = q::capture(&frame, &request).unwrap();
    assert_eq!(
        captured.preview.restriction_setups[0].status,
        q::restriction_setup::Status::ExactVolumeMatch
    );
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
    let imported=call(&client,"import_workspace_archive",json!({"data_base64":STANDARD.encode(workspace::save_workspace(&captured.workspace).unwrap())})).await;
    let reference =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    for format in ["ProtocolHtml", "ProtocolPdf"] {
        let exported=call(&client,"protocol_quantities",json!({"workspace":reference,"task":{"Export":{"quantity_hash":captured.attachment_hash,"format":format}}})).await;
        assert_eq!(
            exported["molecular"]["status"],
            serde_json::to_value(&baseline.status).unwrap()
        );
        assert_eq!(exported["plan_revision"], request.plan_revision);
        assert_eq!(exported["verified"], false);
        let bytes = artifact(&client, &exported["artifact_id"]).await;
        if format == "ProtocolHtml" {
            let html = String::from_utf8(bytes).unwrap();
            assert!(html.contains("ExactVolumeMatch") && html.contains("checked-digest"));
            assert!(
                html.contains("Setup component enzyme") && html.contains("Setup component other")
            );
        } else {
            assert!(bytes.starts_with(b"%PDF-"));
        }
    }
    client.cancel().await.unwrap();
    server.await.unwrap();
}
