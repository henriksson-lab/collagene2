use super::*;

async fn session(molecule: &Molecule, sources: &[Source]) -> Session {
    let admission = std::sync::Arc::new(tokio::sync::Semaphore::new(1))
        .acquire_owned()
        .await
        .unwrap();
    Session::open(molecule, sources, admission).await.unwrap()
}

#[tokio::test]
async fn source_aliases_bind_only_explicit_immutable_snapshots() {
    let current =
        Molecule::dna("current", "ATGGCTTAA", collagene_model::Topology::Circular).unwrap();
    let donor = Source {
        alias: "donor".into(),
        molecule: Molecule::dna("donor", "CCGGAATTCC", collagene_model::Topology::Linear).unwrap(),
    };
    let session = session(&current, &[donor]).await;
    assert_eq!(session.sources.len(), 2);
    let default = session
        .execute("read_sequence_region", json!({"start":0,"end":3}))
        .await
        .unwrap();
    assert_eq!(default["sequence"], "ATG");
    let selected = session
        .execute(
            "read_sequence_region",
            json!({"source":"donor","start":0,"end":3}),
        )
        .await
        .unwrap();
    assert_eq!(selected["sequence"], "CCG");
    assert_eq!(selected["document"], session.sources["donor"]);
    assert_ne!(selected["document"], session.document);
    let digest = session
        .execute(
            "inspect_restriction",
            json!({"source":"donor","enzymes":["EcoRI"]}),
        )
        .await
        .unwrap();
    assert_eq!(
        digest["presentation"]["bound_document"],
        session.sources["donor"]
    );
    assert_eq!(digest["site_count"], 1);
    for arguments in [
        json!({"source":"absent","start":0,"end":3}),
        json!({"source":null,"start":0,"end":3}),
        json!({"source":"donor","document":session.document,"start":0,"end":3}),
    ] {
        assert!(
            session
                .execute("read_sequence_region", arguments)
                .await
                .is_err()
        );
    }
    assert!(
        session
            .execute(
                "lookup_enzyme_catalog",
                json!({"query":"EcoRI","source":"donor"})
            )
            .await
            .is_err()
    );
}

#[tokio::test]
async fn native_construct_tool_retains_independent_target_and_canonical_workflow() {
    let mut state = 731u64;
    let sequence = (0..180)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize] as char
        })
        .collect::<String>();
    let molecule =
        Molecule::dna("template", &sequence, collagene_model::Topology::Circular).unwrap();
    let session = session(&molecule, &[]).await;
    let card = session.execute("plan_construct", json!({"name":"deletion","product":{"kind":"edit","backbone":"current","region":{"kind":"range","start":40,"end":60},"insert":[]}})).await.unwrap();
    assert!(cards::within_budget(&card));
    assert_eq!(card["target"]["length"], 160);
    assert_eq!(card["target"]["topology"], "Circular");
    assert_eq!(card["method"], "inverse_pcr");
    assert_eq!(card["used_sources"][0]["id"], "current");
    assert_eq!(card["used_sources"][0]["revision"], molecule.revision());
    assert!(card["assessment"]["status"].is_string());
    assert!(card["step_count"].as_u64().unwrap() > 0);
    assert!(card.get("artifact_id").is_none());
    assert!(card["presentation"]["full_evidence_artifact_id"].is_null());
    assert_eq!(card["workflow_attached"], true);
    let proposal = session
        .take_proposal()
        .expect("native workflow delivered separately");
    let workflow =
        collagene_core::planning::workflow::Workflow::decode(&proposal.workflow).unwrap();
    assert_eq!(proposal.name, workflow.name);
    let expected = format!("{}{}", &sequence[..40], &sequence[60..]);
    let target = workflow.target().unwrap();
    let actual = target.sequence.as_str();
    assert_eq!(actual.len(), expected.len());
    assert!(expected.repeat(2).contains(actual));
    assert!(session.take_proposal().is_none());
    assert!(session.execute("plan_construct", json!({"name":"bad","inputs":[],"product":{"kind":"edit","backbone":"current","region":{"kind":"range","start":40,"end":60},"insert":[]}})).await.is_err());
}

#[tokio::test]
async fn scientific_session_accepts_original_source_bindings_without_raw_project_assets() {
    let mut molecule = Molecule::dna(
        "Imported source",
        "ATGGCTTAA",
        collagene_model::Topology::Circular,
    )
    .unwrap();
    let original = &mut molecule.metadata;
    original.insert("source:original:format".into(), "collagene-xml".into());
    original.insert("source:original:blake3".into(), "a".repeat(64));
    original.insert("source:original:record_index".into(), "0".into());
    assert!(collagene_core::protocol::save_document(&molecule).is_err());
    let session = session(&molecule, &[]).await;
    let read = session
        .execute("read_sequence_region", json!({"start":0,"end":9}))
        .await
        .unwrap();
    assert_eq!(read["sequence"], "ATGGCTTAA");
    assert_eq!(read["document"], session.document);
}
