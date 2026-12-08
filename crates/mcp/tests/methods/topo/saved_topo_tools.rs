//! Session-scoped saved-template TOPO inspection never restores private material
//! from detached metadata or changes the independently selected target.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    documents::workspace::{self, Workspace},
    material::{
        derivation as native,
        lineage::{EventBinding, InputEventBinding},
        outputs::{self as cloning_outputs, Commit},
        run as run_material,
    },
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::Primer,
};
use collagene_mcp::server::CollageneServer;
use collagene_model::{Molecule, Topology};
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
async fn setup() -> (Client, tokio::task::JoinHandle<()>) {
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
    (().serve(b).await.unwrap(), server)
}
async fn call(client: &Client, name: &str, args: Value) -> Value {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_string())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(result.is_error, Some(true), "{name}: {:?}", result.content);
    result.structured_content.unwrap()
}
async fn reject(client: &Client, args: Value) {
    let result = client
        .call_tool(
            CallToolRequestParams::new("inspect_saved_topo")
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(result.is_err() || result.unwrap().is_error == Some(true));
}
async fn artifact(client: &Client, id: &Value) -> Value {
    let mut text = String::new();
    let mut start = 0;
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":start,"max_bytes":16384}),
        )
        .await;
        text.push_str(page["text"].as_str().unwrap());
        if page["done"] == true {
            break;
        }
        start = page["next_start"].as_u64().unwrap();
    }
    serde_json::from_str(&text).unwrap()
}
fn event(workspace: &Workspace, index: usize) -> EventBinding {
    let doc = &workspace.documents[index];
    EventBinding {
        document_id: doc.id.clone(),
        event_id: doc.head_event.clone().unwrap(),
        revision: doc.head.clone(),
    }
}
fn saved() -> Commit {
    let source =
        Molecule::dna("Original literal template", "CACCATGACG", Topology::Linear).unwrap();
    let target = Molecule::dna("Independent first PCR", "CACCATGACG", Topology::Linear).unwrap();
    let plan = DesignPlan {
        standard: None,
        name: "Recorded actual PCR".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "original".into(),
            revision: source.revision(),
            molecule: source.clone(),
        }],
        steps: vec![Operation::Pcr {
            binding: None,
            template: Source::Input("original".into()),
            forward: Primer::new("F", "CACCA", "").unwrap(),
            reverse: Primer::new("R", "CGTCA", "").unwrap(),
            template_strand: collagene_core::chemistry::Strand::Top,

            parental_template_treatment: None,
        }],
    };
    let workspace = Workspace::from_documents("Saved PCR source", vec![source, target], 1).unwrap();
    cloning_outputs::finalize(
        &workspace,
        &plan,
        event(&workspace, 1),
        vec![InputEventBinding {
            input_id: "original".into(),
            event: event(&workspace, 0),
        }],
        &cloning_outputs::Options {
            name: "Saved insert PCR".into(),
            show_prepared: false,
            save_primers: false,
            allow_incomplete: false,
        },
    )
    .unwrap()
}
fn declared_strand(role: &str, length: usize) -> collagene_core::cloning::topo::PreparedStrand {
    use collagene_core::cloning::topo::{
        self as t,
        physical::{Enzyme, FivePrime, ThreePrime},
    };
    t::PreparedStrand {
        id: role.into(),
        segments: vec![t::SourceInterval {
            source_role: role.into(),
            start: 0,
            length,
            reverse: false,
        }],
        five_prime: FivePrime::Phosphate,
        three_prime: ThreePrime::Phosphotyrosyl {
            enzyme: Enzyme::VacciniaTypeIBTyr274,
            activation_id: role.into(),
        },
    }
}
async fn import(client: &Client, name: &str, dna: &str) -> Value {
    let molecule = Molecule::dna(name, dna, Topology::Linear).unwrap();
    let reply = call(
        client,
        "import_document",
        json!({"text":collagene_core::formats::sequence::export_genbank(&molecule).unwrap()}),
    )
    .await;
    json!({"id":reply["documents"][0]["id"],"revision":reply["documents"][0]["revision"]})
}
#[tokio::test]
async fn actual_saved_template_inspection_attests_origin_and_preserves_independent_check_target() {
    use collagene_core::cloning::topo::{self as t, preparation as prep, run_preparation as saved};
    let (client, server) = setup().await;
    assert!(
        client
            .list_tools(Default::default())
            .await
            .unwrap()
            .tools
            .iter()
            .any(|tool| tool.name == "inspect_saved_topo")
    );
    let commit = saved();
    let run_selection = run_material::Selection {
        run_id: commit.receipt.run.run_id.clone(),
        step_index: 0,
        event: commit.receipt.construct.clone(),
    };
    let run_origin =
        collagene_core::material::capsule::capsule(&commit.workspace, &run_selection).unwrap();
    let source = &commit.workspace.revisions[&run_selection.event.revision];
    let origin = native::SourceOrigin::Saved(run_material::MaterialOrigin::Run(run_origin));
    let forward = Primer::new("New derived F", "CACCA", "").unwrap();
    let reverse = Primer::new("New derived R", "CGTCA", "").unwrap();
    let preview = native::pcr::preview_pcr(
        source,
        &origin,
        &forward,
        &reverse,
        collagene_core::chemistry::Strand::Top,
    )
    .unwrap()
    .remove(0);
    let derived = native::prepare_install(
        &commit.workspace,
        &native::Request {
            sources: vec![collagene_core::material::derivation::BoundSource {
                role: collagene_core::material::derivation::SourceRole::Template,
                event: run_selection.event.clone(),
                origin: origin,
            }],
            derivation: native::Derivation::ExactPcr {
                forward,
                reverse,
                selection: native::PcrSelection {
                    selected_index: 0,
                    expected_preview_revision: preview.molecule.revision(),
                    geometry: preview.geometry,
                },
                template_strand: collagene_core::chemistry::Strand::Top,
            },
            name: "Reusable target-free PCR for TOPO".into(),
            save_primers: true,
        },
    )
    .unwrap();
    let cases = [
        (
            commit.workspace,
            run_material::MaterialSelection::Run(run_selection),
        ),
        (
            derived.workspace,
            run_material::MaterialSelection::Derived(derived.receipt.product),
        ),
    ];
    for (frame, selection) in cases {
        let pin = selection.event().clone();
        let original_bytes = workspace::save_workspace(&frame).unwrap();
        let imported = call(
            &client,
            "import_workspace_archive",
            json!({"data_base64":STANDARD.encode(&original_bytes)}),
        )
        .await;
        let workspace =
            json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
        let vt = import(&client, "Declared vector top", "AAGGGGCATCCCTT").await;
        let vb = import(&client, "Declared vector bottom", "GGTGAAGGGATGCCCCTT").await;
        let template = json!({"id":pin.revision,"revision":pin.revision});
        let declaration = prep::PreparationRequest {
            mode: prep::PreparationMode::DirectionalCacc,
            source: prep::PreparationSource::Original {
                vector: prep::PreparedVectorDeclaration {
                    declaration_id: "Explicit vector geometry".into(),
                    assumption:
                        "Synthetic activation hypothesis, not an observed stock or kit claim".into(),
                    strands: vec![declared_strand("vt", 14), declared_strand("vb", 18)],
                    pairing: vec![t::physical::PairSpan {
                        strand_a: 0,
                        start_a: 0,
                        strand_b: 1,
                        start_b: 4,
                        length: 14,
                    }],
                },
                insert: prep::ExactPcrDeclaration {
                    material_id: "New PCR from saved template".into(),
                    template_role: "template".into(),
                    forward: Primer::new("F", "CACCA", "").unwrap(),
                    reverse: Primer::new("R", "CGTCA", "").unwrap(),
                    tail: None,
                },
            },
            engine_limits: Default::default(),
            projection_options: Default::default(),
        };
        let compiled = prep::compile(&declaration).unwrap();
        let mut args = json!({"inputs":[{"id":"vt","document":vt},{"id":"vb","document":vb},{"id":"template","document":template}],"template":{"role":"template","selection":selection},"origin_workspace":workspace,
        "task":{"Orientations":{"request":compiled.request,"vector":compiled.vector_strands,"insert":compiled.insert_strands,"directional":compiled.directional}}});
        let before = call(&client, "list_documents", json!({})).await["total"].clone();
        let schema = client
            .list_tools(Default::default())
            .await
            .unwrap()
            .tools
            .into_iter()
            .find(|tool| tool.name == "inspect_saved_topo")
            .unwrap();
        assert!(
            !serde_json::to_string(&schema.input_schema)
                .unwrap()
                .contains("record_bytes")
        );
        let reply = call(&client, "inspect_saved_topo", args.clone()).await;
        assert_eq!(reply["verified"], false);
        assert_eq!(reply["template"], args["template"]);
        let full = artifact(&client, &reply["artifact_id"]).await;
        assert_eq!(full["template"]["selection"], json!(selection));
        let inspected: saved::Inspection =
            serde_json::from_value(full["inspection"].clone()).unwrap();
        inspected
            .validate_binding(reply["context_revision"].as_str().unwrap())
            .unwrap();
        assert_eq!(
            reply["origin_findings_total"],
            json!(inspected.origin_findings_total)
        );
        assert_eq!(
            reply["origin_findings_truncated"],
            json!(inspected.origin_findings_truncated)
        );
        assert!(!inspected.origin_incomplete);
        assert_eq!(reply["origin_incomplete"], false);
        assert_eq!(
            reply["origin_findings"],
            serde_json::to_value(&inspected.origin_findings).unwrap()
        );
        let saved::Reply::Orientations(oriented) = inspected.reply else {
            panic!("Expected actual saved-template orientations");
        };
        assert_eq!(oriented.reference.candidates.len(), 2);
        assert!(!oriented.reference.biochemical_mixture_exhaustive);
        assert_eq!(
            call(&client, "list_documents", json!({})).await["total"],
            before
        );
        // A retained archive with the same input letters but no selected product/run
        // cannot attest this explicitly selected native event.
        let wrong = Workspace::from_documents(
            "Unrelated source-only archive",
            vec![frame.revisions[&pin.revision].clone()],
            0,
        )
        .unwrap();
        let wrong = call(
            &client,
            "import_workspace_archive",
            json!({"data_base64":STANDARD.encode(workspace::save_workspace(&wrong).unwrap())}),
        )
        .await;
        let mut bad = args.clone();
        bad["origin_workspace"] =
            json!({"id":wrong["workspace"]["id"],"revision":wrong["workspace"]["revision"]});
        reject(&client, bad).await;
        let closed = run_material::inspect_material(&frame, &pin, &Some(selection.clone()))
            .unwrap()
            .selected
            .unwrap();
        let mut bad = args.clone();
        bad["template"]["selection"] = serde_json::to_value(closed).unwrap();
        reject(&client, bad).await;
        let mut bad = args.clone();
        bad["inputs"][2]["document"]["revision"] = json!("0".repeat(64));
        reject(&client, bad).await;
        let mut bad = args.clone();
        bad["template"]["role"] = json!("vt");
        reject(&client, bad).await;
        let mut bad = args.clone();
        bad.as_object_mut().unwrap().remove("origin_workspace");
        reject(&client, bad).await;
        // The selected component is an actual declared graph component, never a
        // component chosen because its sequence fits this deliberately wrong target.
        let target = import(
            &client,
            "Independent deliberately different requirement",
            "TTTTCCCCAAAAGGGG",
        )
        .await;
        let batch = blake3::hash(
            &serde_json::to_vec(&(
                t::ENGINE_VERSION,
                t::physical::ENGINE,
                t::physical::PRIMARY_MODEL,
                t::physical::projection::ENGINE,
                &oriented.sources,
                &compiled.request,
            ))
            .unwrap(),
        )
        .to_hex()
        .to_string();
        args["task"] = json!({"Check":{"request":compiled.request,"selection":{"batch_revision":batch,"component":0,"reference_seed":{"strand":0,"index":0}},"target":target,"policy":t::AcceptancePolicy::default()}});
        let checked = call(&client, "inspect_saved_topo", args.clone()).await;
        let checked_full = artifact(&client, &checked["artifact_id"]).await;
        assert_eq!(checked_full["task"]["Check"]["target"], target);
        let saved::Reply::Checked(assessment) =
            serde_json::from_value::<saved::Inspection>(checked_full["inspection"].clone())
                .unwrap()
                .reply
        else {
            panic!("Expected independent target assessment");
        };
        assert_eq!(
            assessment.target_revision,
            target["revision"].as_str().unwrap()
        );
        assert!(!matches!(
            assessment.outcome,
            t::TargetOutcome::AcceptedUnderDeclaredGraph
        ));
        args["task"]["Check"]["target"]["revision"] = json!("0".repeat(64));
        reject(&client, args.clone()).await;
        args["task"]["Check"]["target"] = json!({"name":"Injected target","sequence":"TTTT"});
        reject(&client, args).await;
    }
    client.cancel().await.unwrap();
    server.await.unwrap();
}
