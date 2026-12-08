//! Real SDK routing: no direct tool-method shortcuts or mock quality/verification verdicts.
use base64::{Engine, engine::general_purpose::STANDARD};
use collagene_core::documents::{
    history::transition::Transition, reference_edit::Operation as Edit,
};
use collagene_core::{
    documents::{
        transfer::Candidate,
        workspace::{self, RevisionEvent, Workspace, WorkspaceAttachment},
    },
    formats::oligos::{ColumnMapping, OligoImportOptions},
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    review::reads::trace_validation::TraceValidationOptions,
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
    let response = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await
        .unwrap();
    assert_ne!(
        response.is_error,
        Some(true),
        "{name}: {:?}",
        response.content
    );
    response.structured_content.unwrap()
}
async fn reject(client: &Client, name: &str, args: Value) {
    let result = client
        .call_tool(
            CallToolRequestParams::new(name.to_owned())
                .with_arguments(args.as_object().unwrap().clone()),
        )
        .await;
    assert!(
        result.is_err() || result.unwrap().is_error == Some(true),
        "accepted invalid {name}"
    );
}
async fn artifact(client: &Client, id: &Value) -> Vec<u8> {
    let mut offset = 0;
    let mut text = String::new();
    let mut encoding = String::new();
    loop {
        let chunk = call(
            client,
            "read_artifact",
            json!({"artifact_id":id,"start":offset,"max_bytes":16384}),
        )
        .await;
        encoding.clone_from(&chunk["encoding"].as_str().unwrap().to_string());
        text.push_str(chunk["text"].as_str().unwrap());
        let next = chunk["next_start"].as_u64().unwrap() as usize;
        if chunk["done"] == true {
            break;
        }
        assert!(next > offset);
        offset = next;
    }
    if encoding == "base64" {
        STANDARD.decode(text).unwrap()
    } else {
        text.into_bytes()
    }
}
async fn upload(client: &Client, bytes: &[u8]) -> Value {
    let begin = call(
        client,
        "begin_workspace_upload",
        json!({"expected_bytes":bytes.len(),"blake3":blake3::hash(bytes).to_hex().to_string()}),
    )
    .await;
    let id = &begin["upload_id"];
    for (i, chunk) in bytes.chunks(256 * 1024).enumerate() {
        let result = call(
            client,
            "append_workspace_upload",
            json!({"upload_id":id,"offset":i*256*1024,"data_base64":STANDARD.encode(chunk)}),
        )
        .await;
        assert_eq!(result["next_offset"], (i * 256 * 1024 + chunk.len()) as u64);
    }
    call(client, "finalize_workspace_upload", json!({"upload_id":id})).await
}
fn archive_fixture(documents: usize) -> Workspace {
    let mut all = (0..documents)
        .map(|i| Molecule::dna(format!("sequence {i}"), "CGATAC", Topology::Linear).unwrap())
        .collect::<Vec<_>>();
    all[0]
        .metadata
        .insert("opaque:source".into(), STANDARD.encode([0, 128, 255, 10]));
    let mut archive = Workspace::from_documents("History / candidates / evidence", all, 0).unwrap();
    let root = archive.documents[0].head.clone();
    let root_event = archive.documents[0].head_event.clone().unwrap();
    let changed = archive.revisions[&root].replace(2, 3, "C").unwrap();
    let changed_revision = changed.revision();
    archive.revisions.insert(changed_revision.clone(), changed);
    let event = RevisionEvent::new(
        "document-1",
        &changed_revision,
        vec![root_event.clone()],
        "Explicit base edit",
        Transition::ReferenceEdit {
            source: collagene_core::material::lineage::EventBinding {
                document_id: "document-1".into(),
                event_id: root_event.clone(),
                revision: root.clone(),
            },
            actions: vec![Edit::ReplaceSequence {
                start: 2,
                end: 3,
                replacement: "C".into(),
            }],
            supplemental_sources: vec![],
        },
    )
    .unwrap();
    archive.documents[0].head = changed_revision.clone();
    archive.documents[0].undo = vec![root.clone()];
    archive.documents[0].head_event = Some(event.id.clone());
    archive.documents[0].undo_events = vec![root_event];
    archive.history.push(event);
    let candidate = Candidate::new(DesignPlan {
        standard: None,
        name: "Unverified candidate, independently bound target".into(),
        target_revision: changed_revision,
        inputs: vec![PlanInput {
            id: "source".into(),
            revision: root.clone(),
            molecule: archive.revisions[&root].clone(),
        }],
        steps: vec![Operation::Overlap {
            fragments: vec![Source::Input("source".into())],
            overlaps: vec![],
            circular: false,
        }],
    });
    archive.active_candidate = Some(candidate.plan_revision.clone());
    archive.candidates.push(candidate);
    let attachment = WorkspaceAttachment {
        kind: "source-evidence".into(),
        name: "opaque.bin".into(),
        media_type: "application/octet-stream".into(),
        bytes: vec![0, 255, 128, 10, 1],
    };
    archive.attachments.insert(
        blake3::hash(&attachment.bytes).to_hex().to_string(),
        attachment,
    );
    archive.validate().unwrap();
    archive
}

#[tokio::test]
async fn native_workspace_preserves_1000_documents_exact_history_candidates_attachments_and_pagination()
 {
    let (client, server) = setup().await;
    let tools = client.list_all_tools().await.unwrap();
    for name in [
        "validate_reads",
        "import_fastq",
        "export_fastq",
        "import_oligos",
        "export_oligos",
        "import_workspace_archive",
        "export_workspace_archive",
        "begin_workspace_upload",
        "append_workspace_upload",
        "finalize_workspace_upload",
        "abort_workspace_upload",
        "list_workspaces",
    ] {
        let tool = tools.iter().find(|t| t.name == name).unwrap();
        assert_eq!(tool.input_schema["additionalProperties"], false, "{name}");
    }
    let original = archive_fixture(1000);
    let bytes = workspace::save_workspace(&original).unwrap();
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(&bytes)}),
    )
    .await;
    assert_eq!(imported["workspace"]["document_count"], 1000);
    assert_eq!(imported["workspace"]["candidates"][0]["verified"], false);
    let reference =
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]});
    let page = call(&client, "list_documents", json!({})).await;
    assert_eq!(page["documents"].as_array().unwrap().len(), 128);
    assert_eq!(page["total"], 1001);
    assert_eq!(page["next_start"], 128);
    let last = call(&client, "list_documents", json!({"start":896,"limit":128})).await;
    assert_eq!(last["documents"].as_array().unwrap().len(), 105);
    assert!(last["next_start"].is_null());
    reject(&client, "list_documents", json!({"limit":129})).await;
    let exported = call(&client, "export_workspace_archive", reference.clone()).await;
    let restored =
        workspace::load_workspace(&artifact(&client, &exported["artifact_id"]).await).unwrap();
    assert_eq!(
        serde_json::to_value(&restored).unwrap(),
        serde_json::to_value(&original).unwrap()
    );
    assert_eq!(exported["candidates_verified"], false);
    let duplicate = call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(&bytes)}),
    )
    .await;
    assert_eq!(duplicate["deduplicated"], true);
    assert_eq!(
        call(&client, "list_documents", json!({})).await["total"],
        1001
    );
    let mut stale = reference;
    stale["revision"] = json!("stale");
    reject(&client, "export_workspace_archive", stale).await;
    reject(
        &client,
        "verify_plan",
        json!({"plan_revision":original.candidates[0].plan_revision}),
    )
    .await;
    assert_eq!(
        call(&client, "list_workspaces", json!({})).await["workspaces"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    // Original planning snapshot import stays available alongside native archives.
    let plan = collagene_core::documents::transfer::PlanningWorkspace {
        target_revision: original.documents[0].head.clone(),
        documents: vec![original.revisions[&original.documents[0].head].clone()],
    };
    let old = collagene_core::documents::transfer::save_workspace(&plan).unwrap();
    assert_eq!(
        call(
            &client,
            "import_workspace",
            json!({"data_base64":STANDARD.encode(old)})
        )
        .await["target"]["revision"],
        plan.target_revision
    );
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn chunked_native_archive_larger_than_eight_mib_roundtrips_actual_binary_evidence() {
    let (client, server) = setup().await;
    let mut original = archive_fixture(1);
    // Deterministic xorshift data avoids a misleading tiny compressed test fixture.
    let mut state = 0x71a95a32u32;
    let mut data = Vec::with_capacity(9 * 1024 * 1024);
    for _ in 0..9 * 1024 * 1024 {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        data.push(state as u8);
    }
    let hash = blake3::hash(&data).to_hex().to_string();
    original.attachments.insert(
        hash.clone(),
        WorkspaceAttachment {
            kind: "source-evidence".into(),
            name: "large-original.bin".into(),
            media_type: "application/octet-stream".into(),
            bytes: data,
        },
    );
    let bytes = workspace::save_workspace(&original).unwrap();
    assert!(bytes.len() > 8 * 1024 * 1024);
    assert!(bytes.len() < 64 * 1024 * 1024);
    reject(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(&bytes)}),
    )
    .await;
    let imported = upload(&client, &bytes).await;
    let exported = call(
        &client,
        "export_workspace_archive",
        json!({"id":imported["workspace"]["id"],"revision":imported["workspace"]["revision"]}),
    )
    .await;
    // Read non-four-byte-aligned base64 offsets as well as ordinary pagination.
    let a = call(
        &client,
        "read_artifact",
        json!({"artifact_id":exported["artifact_id"],"start":1,"max_bytes":7}),
    )
    .await;
    let b = call(
        &client,
        "read_artifact",
        json!({"artifact_id":exported["artifact_id"],"start":0,"max_bytes":8}),
    )
    .await;
    assert_eq!(
        a["text"].as_str().unwrap(),
        &b["text"].as_str().unwrap()[1..8]
    );
    let restored =
        workspace::load_workspace(&artifact(&client, &exported["artifact_id"]).await).unwrap();
    assert_eq!(
        restored.attachments[&hash].bytes,
        original.attachments[&hash].bytes
    );
    assert_eq!(restored.history.len(), 2);
    assert_eq!(
        restored.candidates[0].plan_revision,
        original.candidates[0].plan_revision
    );
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn upload_offsets_hashes_atomicity_abort_and_shared_reservations_are_enforced() {
    let (client, server) = setup().await;
    reject(
        &client,
        "begin_workspace_upload",
        json!({"expected_bytes":64*1024*1024+1,"blake3":"0".repeat(64)}),
    )
    .await;
    reject(
        &client,
        "begin_workspace_upload",
        json!({"expected_bytes":1,"blake3":"A".repeat(64)}),
    )
    .await;
    let large = call(
        &client,
        "begin_workspace_upload",
        json!({"expected_bytes":64*1024*1024,"blake3":"0".repeat(64)}),
    )
    .await;
    reject(
        &client,
        "import_document",
        json!({"text":">no partial import\nACGT"}),
    )
    .await;
    assert_eq!(call(&client, "list_documents", json!({})).await["total"], 0);
    call(
        &client,
        "abort_workspace_upload",
        json!({"upload_id":large["upload_id"]}),
    )
    .await;
    let bytes = workspace::save_workspace(&archive_fixture(1)).unwrap();
    let begin = call(
        &client,
        "begin_workspace_upload",
        json!({"expected_bytes":bytes.len(),"blake3":blake3::hash(&bytes).to_hex().to_string()}),
    )
    .await;
    let id = &begin["upload_id"];
    reject(
        &client,
        "append_workspace_upload",
        json!({"upload_id":id,"offset":1,"data_base64":STANDARD.encode(&bytes[..3])}),
    )
    .await;
    reject(
        &client,
        "append_workspace_upload",
        json!({"upload_id":id,"offset":0,"data_base64":""}),
    )
    .await;
    reject(
        &client,
        "finalize_workspace_upload",
        json!({"upload_id":id}),
    )
    .await;
    call(
        &client,
        "append_workspace_upload",
        json!({"upload_id":id,"offset":0,"data_base64":STANDARD.encode(&bytes[..3])}),
    )
    .await;
    reject(
        &client,
        "append_workspace_upload",
        json!({"upload_id":id,"offset":0,"data_base64":STANDARD.encode(&bytes[..3])}),
    )
    .await;
    reject(
        &client,
        "append_workspace_upload",
        json!({"upload_id":id,"offset":3,"data_base64":STANDARD.encode(vec![0;256*1024+1])}),
    )
    .await;
    call(
        &client,
        "append_workspace_upload",
        json!({"upload_id":id,"offset":3,"data_base64":STANDARD.encode(&bytes[3..])}),
    )
    .await;
    call(
        &client,
        "finalize_workspace_upload",
        json!({"upload_id":id}),
    )
    .await;
    reject(&client, "abort_workspace_upload", json!({"upload_id":id})).await;
    let before = call(&client, "list_documents", json!({})).await["total"].clone();
    let wrong = call(
        &client,
        "begin_workspace_upload",
        json!({"expected_bytes":3,"blake3":"0".repeat(64)}),
    )
    .await;
    call(
        &client,
        "append_workspace_upload",
        json!({"upload_id":wrong["upload_id"],"offset":0,"data_base64":STANDARD.encode(b"bad")}),
    )
    .await;
    reject(
        &client,
        "finalize_workspace_upload",
        json!({"upload_id":wrong["upload_id"]}),
    )
    .await;
    let malformed = call(
        &client,
        "begin_workspace_upload",
        json!({"expected_bytes":3,"blake3":blake3::hash(b"bad").to_hex().to_string()}),
    )
    .await;
    call(&client,"append_workspace_upload",json!({"upload_id":malformed["upload_id"],"offset":0,"data_base64":STANDARD.encode(b"bad")})).await;
    reject(
        &client,
        "finalize_workspace_upload",
        json!({"upload_id":malformed["upload_id"]}),
    )
    .await;
    assert_eq!(
        call(&client, "list_documents", json!({})).await["total"],
        before
    );
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn explicit_fastq_quality_validation_and_oligo_collection_evidence_are_revision_bound() {
    let (client, server) = setup().await;
    reject(
        &client,
        "import_fastq",
        json!({"text":"@r\nCGATAC\n+\nIIIIII\n"}),
    )
    .await;
    let imported = call(
        &client,
        "import_fastq",
        json!({"text":"@r\nCGATAC\n+\nIIIIII\n","encoding":"Phred33"}),
    )
    .await;
    let read = json!({"id":imported["documents"][0]["id"],"revision":imported["documents"][0]["revision"]});
    let reference = call(
        &client,
        "import_document",
        json!({"text":">independent\nTTTCGATACGGG\n"}),
    )
    .await;
    let reference = json!({"id":reference["documents"][0]["id"],"revision":reference["documents"][0]["revision"]});
    let mut options = TraceValidationOptions::default();
    options.trim.min_retained_bases = 1;
    let validation = call(
        &client,
        "validate_reads",
        json!({"reference":reference,"reads":[read],"options":options}),
    )
    .await;
    assert_eq!(validation["status"], "Incomplete");
    assert_eq!(validation["eligible_coverage"], 6);
    assert_eq!(validation["consensus_preview"], "NNNCGATACNNN");
    assert_eq!(validation["reads"][0]["quality_source"], "FastqPhred33");
    let report: Value =
        serde_json::from_slice(&artifact(&client, &validation["artifact_id"]).await).unwrap();
    assert_eq!(
        report["validation"]["reference_revision"],
        reference["revision"]
    );
    assert!(report["validation"]["reads"][0]["columns"][0]["stored_sample_index"].is_null());
    let exported = call(
        &client,
        "export_fastq",
        json!({"document":read,"encoding":"Phred64"}),
    )
    .await;
    assert_eq!(
        artifact(&client, &exported["artifact_id"]).await,
        b"@r\nCGATAC\n+\nhhhhhh\n"
    );
    let mut stale = read.clone();
    stale["revision"] = json!("stale");
    reject(
        &client,
        "validate_reads",
        json!({"reference":reference,"reads":[stale],"options":options}),
    )
    .await;
    reject(
        &client,
        "export_fastq",
        json!({"document":stale,"encoding":"Phred33"}),
    )
    .await;
    let text = "Name,Sequence,Modification,Amount,Unit\r\nplain,CGATAC,,10,nmol\r\nblocked,/5Biosg/ACGT,biotin,2,uM\r\n";
    let mapping = OligoImportOptions {
        columns: ColumnMapping {
            modification: Some(2),
            amount: Some(3),
            unit: Some(4),
            ..Default::default()
        },
        ..Default::default()
    };
    let oligos = call(
        &client,
        "import_oligos",
        json!({"text":text,"options":mapping,"selection":[0]}),
    )
    .await;
    assert_eq!(oligos["row_count"], 2);
    assert_eq!(oligos["documents"].as_array().unwrap().len(), 1);
    assert_eq!(oligos["rows"][1]["primer_fields_available"], false);
    let n = call(&client, "list_documents", json!({})).await["total"].clone();
    reject(
        &client,
        "import_oligos",
        json!({"text":text,"options":mapping,"selection":[0,1]}),
    )
    .await;
    assert_eq!(call(&client, "list_documents", json!({})).await["total"], n);
    let exported=call(&client,"export_oligos",json!({"collection":oligos["collection"],"delimiter":"Tab","mode":"MachineData","selection":[0,1]})).await;
    assert_eq!(
        artifact(&client, &exported["original_artifact_id"]).await,
        text.as_bytes()
    );
    let table = String::from_utf8(artifact(&client, &exported["table_artifact_id"]).await).unwrap();
    assert!(table.contains("/5Biosg/ACGT"));
    let package: Value =
        serde_json::from_slice(&artifact(&client, &exported["collection_artifact_id"]).await)
            .unwrap();
    assert_eq!(package["selection"], json!([0, 1]));
    assert_eq!(package["saved_selections"][0]["source_rows"], json!([0]));
    assert_eq!(
        package["table"]["records"][1]["raw_ordered_sequence"],
        "/5Biosg/ACGT"
    );
    assert!(
        !serde_json::to_string(&report)
            .unwrap()
            .contains("ConsistentUnderRecordedThresholds")
    );
    let mut stale = oligos["collection"].clone();
    stale["revision"] = json!("stale");
    reject(
        &client,
        "export_oligos",
        json!({"collection":stale,"delimiter":"Comma","mode":"SpreadsheetSafe"}),
    )
    .await;
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn declared_standard_survives_session_workspace_and_candidate_with_fresh_advisory_evidence() {
    use collagene_core::{
        cloning::assembly::standards::{
            self,
            declaration::{
                Declaration, DeclaredItem, InputAnchor, PartAxis, PartInterval, ProfileRef,
                ReviewDeclaration, ViewDeclaration,
            },
        },
        verification::evidence::VerificationReport,
    };
    let (client, server) = setup().await;
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|profile| profile.profile_id == collagene_assembly_standards::profile::RFC1000_L0_ID)
        .unwrap();
    let source = Molecule::dna("declared source", "ACACAC", Topology::Linear).unwrap();
    let target = Molecule::dna("independent target", "ACACAC", Topology::Linear).unwrap();
    let declaration = Declaration {
        reviews: vec![ReviewDeclaration {
            id: "review-1".into(),
            profile: ProfileRef {
                profile_id: profile.profile_id,
                profile_identity: profile.profile_identity,
            },
            phase_id: "declared-parts".into(),
            views: vec![ViewDeclaration {
                id: "view-0".into(),
                role: collagene_core::cloning::assembly::standards::declaration::ViewRole::Part(
                    "promoter-part".into(),
                ),
                roots: vec![InputAnchor {
                    input_id: "source".into(),
                    source_revision: source.revision(),
                }],
                axis: PartAxis::OriginalReference,
                prepared_source: None,
            }],
            items: vec![DeclaredItem {
                id: "item-0".into(),
                view_id: "view-0".into(),
                slot: "promoter".into(),
                interval: PartInterval::Full,
                reverse: false,
                body_start: 0,
                body_end: 6,
            }],
            contexts: vec![],
            prior_bindings: vec![],
        }],
        limits: Default::default(),
    };
    let plan = DesignPlan {
        standard: Some(declaration.clone()),
        name: "Explicit format advisory".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "source".into(),
            revision: source.revision(),
            molecule: source.clone(),
        }],
        steps: vec![Operation::Overlap {
            fragments: vec![Source::Input("source".into())],
            overlaps: vec![],
            circular: false,
        }],
    };
    let mut archive =
        Workspace::from_documents("Declared candidate retention", vec![source, target], 1).unwrap();
    let candidate = Candidate::new(plan.clone());
    archive.active_candidate = Some(candidate.plan_revision.clone());
    archive.candidates.push(candidate);
    let imported = call(
        &client,
        "import_workspace_archive",
        json!({
            "data_base64": STANDARD.encode(workspace::save_workspace(&archive).unwrap())
        }),
    )
    .await;
    let exported = call(
        &client,
        "export_workspace_archive",
        json!({
            "id": imported["workspace"]["id"], "revision": imported["workspace"]["revision"]
        }),
    )
    .await;
    let restored =
        workspace::load_workspace(&artifact(&client, &exported["artifact_id"]).await).unwrap();
    assert_eq!(restored.candidates[0].plan.standard, plan.standard);
    assert_eq!(restored.candidates[0].plan_revision, plan.revision());
    let documents = call(&client, "list_documents", json!({})).await;
    let reference = |name: &str| {
        let document = documents["documents"]
            .as_array()
            .unwrap()
            .iter()
            .find(|document| document["name"] == name)
            .unwrap();
        json!({"id": document["id"], "revision": document["revision"]})
    };
    let proposal = json!({
        "name": plan.name, "target": reference("independent target"),
        "inputs": [{"id":"source", "document":reference("declared source")}],
        "steps": plan.steps, "standard": declaration,
    });
    let mut missing = proposal.clone();
    missing.as_object_mut().unwrap().remove("standard");
    reject(&client, "propose_plan", missing).await;
    let mut excessive = proposal.clone();
    excessive["standard"]["reviews"][0]["views"][0]["role"] = json!({"Part":"x".repeat(129)});
    reject(&client, "propose_plan", excessive).await;
    let proposed = call(&client, "propose_plan", proposal.clone()).await;
    assert_eq!(proposed["plan_revision"], plan.revision());
    let plan_ref = json!({"plan_revision":proposed["plan_revision"]});
    let verified = call(&client, "verify_plan", plan_ref.clone()).await;
    assert_eq!(
        verified["standard_review"]["reviews"][0]["assessment"]["state"],
        "assessed"
    );
    assert_eq!(
        verified["standard_review"]["reviews"][0]["assessment"]["outcome"],
        "Conforms"
    );
    assert_eq!(
        verified["standard_review"]["full_evidence_artifact"],
        verified["artifact_id"]
    );
    let full: VerificationReport =
        serde_json::from_slice(&artifact(&client, &verified["artifact_id"]).await).unwrap();
    full.validate_for_plan(&plan).unwrap();
    let review = full.standard_review.as_ref().unwrap();
    assert_eq!(
        verified["standard_review"]["review_revision"],
        review.review_revision
    );
    assert_eq!(
        verified["standard_review"]["reviews"][0]["charge"],
        serde_json::to_value(&review.reviews[0].charge).unwrap()
    );
    let candidate_artifact = call(&client, "export_candidate", plan_ref).await;
    let exported_candidate = collagene_core::documents::transfer::load_candidate(
        &artifact(&client, &candidate_artifact["artifact_id"]).await,
    )
    .unwrap();
    assert_eq!(exported_candidate.plan.standard, plan.standard);

    let mut ordinary = proposal.clone();
    ordinary["standard"] = Value::Null;
    let ordinary = call(&client, "propose_plan", ordinary).await;
    let baseline = call(
        &client,
        "verify_plan",
        json!({"plan_revision":ordinary["plan_revision"]}),
    )
    .await;
    assert!(baseline.get("standard_review").unwrap().is_null());
    assert_eq!(baseline["status"], verified["status"]);
    let mut unbound = proposal;
    unbound["standard"]["reviews"][0]["views"][0]["roots"][0]["source_revision"] =
        json!("0".repeat(64));
    let unbound = call(&client, "propose_plan", unbound).await;
    let unavailable = call(
        &client,
        "verify_plan",
        json!({"plan_revision":unbound["plan_revision"]}),
    )
    .await;
    assert_eq!(
        unavailable["standard_review"]["reviews"][0]["assessment"]["state"],
        "unavailable"
    );
    assert_eq!(unavailable["status"], baseline["status"]);
    client.cancel().await.unwrap();
    server.await.unwrap();
}

#[tokio::test]
async fn actual_prepared_pcr_standard_axes_survive_sdk_verification_without_changing_product_or_status()
 {
    use collagene_core::{
        chemistry::Strand,
        cloning::assembly::standards::{
            self,
            declaration::{
                CoordinateBinding, Declaration, DeclaredItem, DeclaredReviewState, InputAnchor,
                PartAxis, PartInterval, ProfileRef, ReviewDeclaration, ViewDeclaration,
            },
        },
        sequence::analysis::Primer,
        verification::evidence::VerificationReport,
    };
    const PREFIX: &str = "GAATTCGCGGCCGCTTCTAGAG";
    const BODY: &str = "AGTCGCAT";
    const SUFFIX: &str = "TACTAGTAGCGGCCGCTGCAG";
    let (client, server) = setup().await;
    let source = Molecule::dna(
        "Actual independent prepared SDK source",
        BODY,
        Topology::Linear,
    )
    .unwrap();
    let target = Molecule::dna(
        "Actual independent prepared SDK target",
        &format!("{PREFIX}{BODY}{SUFFIX}"),
        Topology::Linear,
    )
    .unwrap();
    let frame = Workspace::from_documents(
        "Actual prepared SDK inputs",
        vec![source.clone(), target.clone()],
        1,
    )
    .unwrap();
    call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&frame).unwrap())}),
    )
    .await;
    let documents = call(&client, "list_documents", json!({})).await;
    let reference = |name: &str| {
        let document = documents["documents"]
            .as_array()
            .unwrap()
            .iter()
            .find(|document| document["name"] == name)
            .unwrap();
        json!({"id":document["id"],"revision":document["revision"]})
    };
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|profile| profile.profile_id == collagene_assembly_standards::profile::RFC10_ID)
        .unwrap();
    let declaration = Declaration {
        reviews: vec![ReviewDeclaration {
            id: "review-1".into(),
            profile: ProfileRef {
                profile_id: profile.profile_id,
                profile_identity: profile.profile_identity,
            },
            phase_id: "declared-parts".into(),
            views: vec![ViewDeclaration {
                id: "view-0".into(),
                role: collagene_core::cloning::assembly::standards::declaration::ViewRole::Part(
                    "actual-PCR-prepared-format".into(),
                ),
                roots: vec![InputAnchor {
                    input_id: "body".into(),
                    source_revision: source.revision(),
                }],
                axis: PartAxis::PreparedTop,
                prepared_source: Some(Source::Step(0)),
            }],
            items: vec![DeclaredItem {
                id: "item-0".into(),
                view_id: "view-0".into(),
                slot: "noncoding".into(),
                interval: PartInterval::Full,
                reverse: false,
                body_start: PREFIX.len(),
                body_end: PREFIX.len() + BODY.len(),
            }],
            contexts: vec![],
            prior_bindings: vec![],
        }],
        limits: Default::default(),
    };
    let reverse_tail = collagene_model::Sequence::dna(SUFFIX)
        .unwrap()
        .reverse_complement()
        .unwrap();
    let steps = vec![Operation::Pcr {
        binding: None,
        template: Source::Input("body".into()),
        forward: Primer::new("Forward", "AGTC", PREFIX).unwrap(),
        reverse: Primer::new("Reverse", "ATGC", reverse_tail.as_str()).unwrap(),
        template_strand: Strand::Top,

        parental_template_treatment: None,
    }];
    let mut proposal = json!({"name":"Actual prepared SDK advice","target":reference(&target.name),"inputs":[{"id":"body","document":reference(&source.name)}],"steps":steps,"standard":null});
    let ordinary = call(&client, "propose_plan", proposal.clone()).await;
    let baseline = call(
        &client,
        "verify_plan",
        json!({"plan_revision":ordinary["plan_revision"]}),
    )
    .await;
    let baseline: VerificationReport =
        serde_json::from_slice(&artifact(&client, &baseline["artifact_id"]).await).unwrap();
    proposal["standard"] = serde_json::to_value(&declaration).unwrap();
    let prepared = call(&client, "propose_plan", proposal.clone()).await;
    let verified = call(
        &client,
        "verify_plan",
        json!({"plan_revision":prepared["plan_revision"]}),
    )
    .await;
    let full: VerificationReport =
        serde_json::from_slice(&artifact(&client, &verified["artifact_id"]).await).unwrap();
    assert_eq!(full.status, baseline.status);
    assert_eq!(
        full.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
    let review = full.standard_review.as_ref().unwrap();
    let DeclaredReviewState::Assessed(report) = &review.reviews[0].state else {
        panic!("actual prepared view unavailable")
    };
    assert_eq!(review.profiles.len(), 1);
    assert_eq!(
        review.profile_for(report).unwrap().profile_id,
        report.assessment.profile_id
    );
    assert_eq!(
        report.assessment.outcome,
        collagene_assembly_standards::assessment::Outcome::Conforms
    );
    let CoordinateBinding::PreparedStrand {
        strand,
        source_length,
        product_revision,
        ..
    } = &review.reviews[0].coordinates[0]
    else {
        panic!("missing actual prepared axis")
    };
    assert_eq!(*strand, Strand::Top);
    assert_eq!(*source_length, target.sequence.len());
    assert_eq!(product_revision, &full.product(0).unwrap().revision());
    let mut bottom = declaration;
    bottom.reviews[0].views[0].axis = PartAxis::PreparedBottom;
    bottom.reviews[0].items[0].reverse = true;
    proposal["standard"] = serde_json::to_value(&bottom).unwrap();
    let bottom = call(&client, "propose_plan", proposal).await;
    let bottom = call(
        &client,
        "verify_plan",
        json!({"plan_revision":bottom["plan_revision"]}),
    )
    .await;
    let bottom: VerificationReport =
        serde_json::from_slice(&artifact(&client, &bottom["artifact_id"]).await).unwrap();
    assert_eq!(bottom.status, baseline.status);
    let review = bottom.standard_review.as_ref().unwrap();
    assert!(matches!(
        &review.reviews[0].coordinates[0],
        CoordinateBinding::PreparedStrand {
            strand: Strand::Bottom,
            ..
        }
    ));
    let DeclaredReviewState::Assessed(report) = &review.reviews[0].state else {
        panic!("actual stored Bottom view unavailable")
    };
    assert_eq!(review.profiles.len(), 1);
    assert_eq!(
        review.profile_for(report).unwrap().profile_id,
        report.assessment.profile_id
    );
    assert_eq!(
        report.assessment.outcome,
        collagene_assembly_standards::assessment::Outcome::Conforms
    );
    assert_eq!(
        bottom.product(0).unwrap().sequence,
        baseline.product(0).unwrap().sequence
    );
    assert_eq!(call(&client, "list_documents", json!({})).await, documents);
    drop(client);
    server.abort();
}

#[tokio::test]
async fn phytobrick_advice_uses_actual_native_pcr_axes_through_generic_sdk_workflow() {
    use collagene_assembly_standards::{assessment::Outcome, profile::PHYTOBRICK_2015_ID};
    use collagene_core::{
        chemistry::Strand,
        cloning::assembly::standards::{self, declaration::*},
        sequence::analysis::Primer,
        verification::evidence::VerificationReport,
    };
    let (client, server) = setup().await;
    let source =
        Molecule::dna("PhytoBrick SDK inherited calls", "GCTAC", Topology::Linear).unwrap();
    let target = Molecule::dna(
        "PhytoBrick SDK independent target",
        "ACGCTAC",
        Topology::Linear,
    )
    .unwrap();
    let frame = Workspace::from_documents(
        "Independent PhytoBrick SDK events",
        vec![source.clone(), target.clone()],
        1,
    )
    .unwrap();
    call(
        &client,
        "import_workspace_archive",
        json!({"data_base64":STANDARD.encode(workspace::save_workspace(&frame).unwrap())}),
    )
    .await;
    let documents = call(&client, "list_documents", json!({})).await;
    let reference = |name: &str| {
        let d = documents["documents"]
            .as_array()
            .unwrap()
            .iter()
            .find(|d| d["name"] == name)
            .unwrap();
        json!({"id":d["id"],"revision":d["revision"]})
    };
    let steps = vec![Operation::Pcr {
        binding: None,
        template: Source::Input("body".into()),
        forward: Primer::new("Actual AC addition", "GCT", "AC").unwrap(),
        reverse: Primer::new("Reverse binding", "GT", "").unwrap(),
        template_strand: Strand::Top,

        parental_template_treatment: None,
    }];
    let mut proposal = json!({"name":"PhytoBrick SDK actual prepared body","target":reference(&target.name),"inputs":[{"id":"body","document":reference(&source.name)}],"steps":steps,"standard":null});
    let ordinary = call(&client, "propose_plan", proposal.clone()).await;
    let baseline = call(
        &client,
        "verify_plan",
        json!({"plan_revision":ordinary["plan_revision"]}),
    )
    .await;
    let baseline: VerificationReport =
        serde_json::from_slice(&artifact(&client, &baseline["artifact_id"]).await).unwrap();
    assert_eq!(baseline.product(0).unwrap().sequence.as_str(), "ACGCTAC");
    let profile = standards::catalogue()
        .unwrap()
        .into_iter()
        .find(|p| p.profile_id == PHYTOBRICK_2015_ID)
        .unwrap();
    let mut declaration = Declaration {
        reviews: vec![ReviewDeclaration {
            id: "review-1".into(),
            profile: ProfileRef {
                profile_id: profile.profile_id,
                profile_identity: profile.profile_identity,
            },
            phase_id: "declared-parts".into(),
            views: vec![ViewDeclaration {
                id: "view-0".into(),
                role: collagene_core::cloning::assembly::standards::declaration::ViewRole::Part(
                    "actual prepared syntax body".into(),
                ),
                roots: vec![InputAnchor {
                    input_id: "body".into(),
                    source_revision: source.revision(),
                }],
                axis: PartAxis::PreparedTop,
                prepared_source: Some(Source::Step(0)),
            }],
            items: vec![DeclaredItem {
                id: "item-0".into(),
                view_id: "view-0".into(),
                slot: "span-ggag-cgct".into(),
                interval: PartInterval::Full,
                reverse: false,
                body_start: 0,
                body_end: 7,
            }],
            contexts: vec![],
            prior_bindings: vec![],
        }],
        limits: Default::default(),
    };
    for (axis, reverse, strand) in [
        (PartAxis::PreparedTop, false, Strand::Top),
        (PartAxis::PreparedBottom, true, Strand::Bottom),
    ] {
        declaration.reviews[0].views[0].axis = axis;
        declaration.reviews[0].items[0].reverse = reverse;
        proposal["standard"] = serde_json::to_value(&declaration).unwrap();
        let plan = call(&client, "propose_plan", proposal.clone()).await;
        let response = call(
            &client,
            "verify_plan",
            json!({"plan_revision":plan["plan_revision"]}),
        )
        .await;
        let full: VerificationReport =
            serde_json::from_slice(&artifact(&client, &response["artifact_id"]).await).unwrap();
        assert_eq!(full.status, baseline.status);
        assert_eq!(full.findings, baseline.findings);
        assert_eq!(
            full.product(0).unwrap().sequence,
            baseline.product(0).unwrap().sequence
        );
        let review = full.standard_review.as_ref().unwrap();
        let DeclaredReviewState::Assessed(report) = &review.reviews[0].state else {
            panic!("actual native axis unavailable")
        };
        assert_eq!(review.profiles.len(), 1);
        assert_eq!(
            review.profile_for(report).unwrap().profile_id,
            PHYTOBRICK_2015_ID
        );
        assert_eq!(report.assessment.profile_id, PHYTOBRICK_2015_ID);
        assert_eq!(report.assessment.outcome, Outcome::Conforms);
        assert!(report.assessment.complete);
        assert!(
            matches!(&review.reviews[0].coordinates[0], CoordinateBinding::PreparedStrand {strand:s,source_length:7,..} if *s == strand)
        );
        assert_eq!(
            review.map_interval(0, 0, 0, 7).unwrap(),
            vec![MappedInterval {
                review_index: 0,
                item_index: Some(0),
                view_id: "view-0".into(),
                axis,
                start: 0,
                end: 7,
                reverse
            }]
        );
    }
    // Structurally valid but stale advice is retained as unavailable, never a
    // chemistry failure or a silently repinned declaration.
    for field in ["source", "profile"] {
        let mut stale = proposal.clone();
        if field == "source" {
            stale["standard"]["reviews"][0]["views"][0]["roots"][0]["source_revision"] =
                json!("0".repeat(64));
        } else {
            stale["standard"]["reviews"][0]["profile"]["profile_identity"] = json!("0".repeat(64));
        }
        let stored = call(&client, "propose_plan", stale).await;
        let response = call(
            &client,
            "verify_plan",
            json!({"plan_revision":stored["plan_revision"]}),
        )
        .await;
        let full: VerificationReport =
            serde_json::from_slice(&artifact(&client, &response["artifact_id"]).await).unwrap();
        assert!(matches!(
            &full.standard_review.as_ref().unwrap().reviews[0].state,
            DeclaredReviewState::Unavailable { .. }
        ));
        assert_eq!(full.status, baseline.status);
        assert_eq!(
            full.product(0).unwrap().sequence,
            baseline.product(0).unwrap().sequence
        );
    }
    assert_eq!(call(&client, "list_documents", json!({})).await, documents);
    drop(client);
    server.abort();
}
