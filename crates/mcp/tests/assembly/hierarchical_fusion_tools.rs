//! Actual SDK path: exact workspace events, a native-selected path, no stock publication.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::{
    chemistry::{
        Strand,
        tracked_duplex::{CleavageBudget, TrackedDuplex},
    },
    cloning::{
        golden_gate::{self, GoldenGateOptions, hierarchical_fusion as native},
        ligation::profiles,
    },
    documents::{
        transfer::Candidate,
        workspace::{self, Workspace},
    },
    material::lineage::EventBinding,
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    sequence::analysis::{self, Primer},
};
use collagene_mcp::server::CollageneServer;
use collagene_model::{Molecule, Sequence, Topology};
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
type Client = RunningService<RoleClient, ()>;
async fn call(client: &Client, name: &str, args: Value) -> Value {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(result.is_error, Some(true), "{name}: {:?}", result.content);
    result.structured_content.unwrap()
}
async fn reject(client: &Client, name: &str, args: Value) {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(result.is_err() || result.unwrap().is_error == Some(true));
}
async fn full(client: &Client, artifact: &Value) -> Value {
    let mut start = 0;
    let mut text = String::new();
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":artifact,"start":start,"max_bytes":16384}),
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
    let document = &workspace.documents[index];
    EventBinding {
        document_id: document.id.clone(),
        event_id: document.head_event.clone().unwrap(),
        revision: document.head.clone(),
    }
}
fn fixture() -> (Workspace, DesignPlan) {
    let a = "AATGACCCGGTTACGATGACTTCA";
    let b = "GCTTACGAGATCCGTACAGTTCGAA";
    let originals = [
        Molecule::dna("a", a, Topology::Linear).unwrap(),
        Molecule::dna("b", b, Topology::Linear).unwrap(),
    ];
    let target = Molecule::dna(
        "independent A-B circle",
        &format!("{a}{b}"),
        Topology::Circular,
    )
    .unwrap();
    let mut plan = DesignPlan {
        name: "explicit A-B path".into(),
        standard: None,
        target_revision: target.revision(),
        inputs: originals
            .iter()
            .enumerate()
            .map(|(index, molecule)| PlanInput {
                id: ["a", "b"][index].into(),
                revision: molecule.revision(),
                molecule: molecule.clone(),
            })
            .collect(),
        steps: Vec::new(),
    };
    let mut models = Vec::new();
    let mut materials = Vec::new();
    for (index, (dna, outgoing)) in [(a, "GCTT"), (b, "AATG")].into_iter().enumerate() {
        let reverse = Sequence::dna(&dna[dna.len() - 8..])
            .unwrap()
            .reverse_complement()
            .unwrap();
        let overhang = Sequence::dna(outgoing)
            .unwrap()
            .reverse_complement()
            .unwrap();
        // Independent literal BsaI tail architecture: clamp ATGC, GGTCTC, spacer A.
        let forward = Primer::new("forward", &dna[..8], "ATGCGGTCTCA").unwrap();
        let reverse = Primer::new(
            "reverse",
            reverse.as_str(),
            &format!("ATGCGGTCTCA{}", overhang.as_str()),
        )
        .unwrap();
        let products =
            analysis::simulate_pcr_geometry(&originals[index], &forward, &reverse).unwrap();
        assert_eq!(products.len(), 1);
        let material = TrackedDuplex::exact_pcr(&products[0].product.sequence).unwrap();
        models.push(material.duplex.molecule("actual PCR").unwrap());
        materials.push(material);
        plan.steps.push(Operation::Pcr {
            binding: None,
            template: Source::Input(["a", "b"][index].into()),
            forward,
            reverse,
            template_strand: Strand::Top,
            parental_template_treatment: None,
        });
    }
    let options = GoldenGateOptions {
        max_fragments: 2,
        ..Default::default()
    };
    let discovered = golden_gate::simulate_tracked(
        &models,
        &materials,
        &options,
        None,
        &mut CleavageBudget::new(100_000_000).unwrap(),
    )
    .unwrap();
    let paths = discovered
        .report
        .candidates
        .iter()
        .enumerate()
        .filter(|(_, candidate)| {
            candidate.path.len() == 2
                && candidate.path.iter().enumerate().all(|(source, part)| {
                    let fragment = &discovered.report.fragments[part.fragment];
                    fragment.source_index == source && fragment.fragment_index == 1 && !part.reverse
                })
        })
        .collect::<Vec<_>>();
    assert_eq!(paths.len(), 1);
    let (index, path) = paths[0];
    plan.steps.push(Operation::SelectedGoldenGate {
        templates: vec![Source::Step(0), Source::Step(1)],
        options,
        candidate_index: index,
        directed_sequence_key: path.directed_sequence_key.clone(),
        physical_sequence_key: path.physical_sequence_key.clone(),
    });
    let mut documents = originals.to_vec();
    documents.push(target);
    let mut workspace = Workspace::from_documents("joint SDK", documents, 0).unwrap();
    workspace.candidates.push(Candidate::new(plan.clone()));
    (workspace, plan)
}
#[tokio::test]
async fn joint_placement_sdk_preserves_exact_events_and_materializes_only_candidate() {
    let (left, right) = tokio::io::duplex(65536);
    let server = tokio::spawn(async move {
        CollageneServer::default()
            .serve(left)
            .await
            .unwrap()
            .waiting()
            .await
            .unwrap();
    });
    let client = ().serve(right).await.unwrap();
    let (workspace, plan) = fixture();
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&workspace).unwrap())}),
    )
    .await;
    let documents = call(&client, "list_documents", json!({})).await;
    let reference = |revision: &str| {
        let row = documents["documents"]
            .as_array()
            .unwrap()
            .iter()
            .find(|row| row["revision"] == revision)
            .unwrap();
        json!({"id":row["id"],"revision":row["revision"]})
    };
    let proposed = call(&client, "propose_plan", json!({
        "name":plan.name,"standard":plan.standard,"steps":plan.steps,
        "inputs":plan.inputs.iter().map(|input| json!({"id":input.id,"document":reference(&input.revision)})).collect::<Vec<_>>(),
        "target":reference(&plan.target_revision),
    })).await;
    assert_eq!(proposed["plan_revision"], plan.revision());
    let profile = profiles::summaries()
        .unwrap()
        .into_iter()
        .find(|profile| profile.enzyme_formulation == "BsaI-HFv2")
        .unwrap();
    let source = json!({
        "workspace":{"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]},
        "plan_revision":plan.revision(),"target":event(&workspace,2),
        "inputs":[{"input_id":"a","event":event(&workspace,0)},{"input_id":"b","event":event(&workspace,1)}],
        "reactions":[{"assembly_step":2,"profile":profile.profile,"enzyme_formulation":profile.enzyme_formulation,"weight":{"numerator":1,"denominator":1},"windows":[],"constraints":{"reject_palindromes":false,"distinct_reverse_complements":false,"minimum_hamming":0}}],
        "mutable_preparations":[0,1],"limits":native::Limits::default(),
    });
    let inspected = call(
        &client,
        "inspect_hierarchical_fusion",
        json!({"source":source,"offset":0,"limit":1}),
    )
    .await;
    assert_eq!(inspected["candidate_count"], 1);
    assert_eq!(inspected["mutation"], "none");
    let report: native::Report =
        serde_json::from_value(full(&client, &inspected["artifact_id"]).await).unwrap();
    assert_eq!(report.request.inputs[0].event, event(&workspace, 0));
    assert_eq!(
        report.candidates[0].selection.placements[0].shifts,
        vec![0, 0]
    );
    assert_eq!(
        report.candidates[0].reactions[0].scope.selected_path.len(),
        2
    );
    let selection = inspected["candidates"][0]["selection"].clone();
    let materialized = call(
        &client,
        "materialize_hierarchical_fusion",
        json!({"source":source,"selection":selection}),
    )
    .await;
    assert_eq!(materialized["material_installed"], false);
    let result: native::Materialized =
        serde_json::from_value(full(&client, &materialized["artifact_id"]).await).unwrap();
    result
        .validate_selection_binding(materialized["selection_revision"].as_str().unwrap())
        .unwrap();
    let product = result.verification.final_product().unwrap();
    assert_eq!(
        product.sequence.as_str(),
        "AATGACCCGGTTACGATGACTTCAGCTTACGAGATCCGTACAGTTCGAA"
    );
    let mut wrong = source.clone();
    wrong["inputs"][0]["event"]["event_id"] = json!("0".repeat(64));
    reject(
        &client,
        "inspect_hierarchical_fusion",
        json!({"source":wrong,"offset":0,"limit":1}),
    )
    .await;
    let mut changed = selection.clone();
    changed["placements"][0]["shifts"][0] = json!(1);
    reject(
        &client,
        "materialize_hierarchical_fusion",
        json!({"source":source,"selection":changed}),
    )
    .await;
    client.cancel().await.unwrap();
    server.await.unwrap();
}
