//! Actual in-process SDK requests and independent literal reference-energy facts.
use collagene_core::cloning::pcr::primers::thermodynamics::structure as native;
use collagene_mcp::server::CollageneServer;
use collagene_model::Sequence;
use rmcp::{ServiceExt, model::CallToolRequestParams};
use serde_json::{Value, json};

fn strand(id: &str, dna: &str, tail: usize) -> native::Strand {
    native::Strand {
        id: id.into(),
        ordered: Sequence::dna(dna).unwrap(),
        declared_tail_length: tail,
    }
}
fn request(strands: Vec<native::Strand>, mode: native::Mode) -> native::Request {
    native::Request {
        profile: native::Profile::PrimaryDnaUnbranched37V1,
        conditions: native::Conditions::reference(),
        strands,
        mode,
        options: native::Options {
            max_retained_structures: 100,
            ..Default::default()
        },
        limits: native::Limits::default(),
    }
}
fn dimer(a: &str, b: &str, ta: usize, tb: usize) -> native::Request {
    request(
        vec![strand(a, "GC", ta), strand(b, "GC", tb)],
        native::Mode::Dimer {
            ends: native::EndConstraint::BothThreePrime,
        },
    )
}

#[tokio::test]
async fn reference_structure_sdk_preserves_primary_energy_species_and_shared_limits() {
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
        ($name:expr, $args:expr) => {{
            let args: Value = $args;
            let response = client
                .call_tool(
                    CallToolRequestParams::new($name)
                        .with_arguments(args.as_object().unwrap().clone()),
                )
                .await
                .unwrap();
            assert_ne!(response.is_error, Some(true), "{:?}", response.content);
            response.structured_content.unwrap()
        }};
    }
    macro_rules! reject {
        ($args:expr) => {{
            let args: Value = $args;
            let response = client
                .call_tool(
                    CallToolRequestParams::new("analyze_oligo_structures")
                        .with_arguments(args.as_object().unwrap().clone()),
                )
                .await;
            assert!(response.is_err() || response.unwrap().is_error == Some(true));
        }};
    }
    macro_rules! artifact {
        ($summary:expr, $request:expr) => {{
            let mut text = String::new();
            let mut start = 0u64;
            loop {
                let page = call!(
                    "read_artifact",
                    json!({"artifact_id":$summary["artifact_id"],"start":start,"max_bytes":16384})
                );
                let chunk = page["text"].as_str().unwrap();
                assert!(chunk.len() <= 16384);
                text.push_str(chunk);
                if page["done"] == true {
                    break;
                }
                let next = page["next_start"].as_u64().unwrap();
                assert!(next > start);
                start = next;
            }
            let report: native::BatchReport = serde_json::from_str(&text).unwrap();
            report.validate_request($request).unwrap();
            report
        }};
    }
    let documents_before = call!("list_documents", json!({}));
    let mut unknown = request(
        vec![
            strand("G-occurrence", "G", 0),
            strand("T-occurrence", "T", 0),
        ],
        native::Mode::Dimer {
            ends: native::EndConstraint::BothThreePrime,
        },
    );
    unknown.options.max_loop_unpaired = 3;
    let batch = native::BatchRequest {
        requests: vec![
            request(
                vec![strand("hairpin-with-declared-tail", "CGCGAAAAGCG", 3)],
                native::Mode::Hairpin { three_prime: true },
            ),
            dimer("first-role", "second-role", 0, 1),
            dimer("different-name-a", "different-name-b", 1, 0),
            unknown,
        ],
    };
    let summary = call!("analyze_oligo_structures", json!({"request":batch}));
    assert_eq!(summary["material_authority"], "none");
    assert_eq!(summary["interaction_count"], 4);
    let report = artifact!(summary, &batch);
    let hairpin = report.rows[0].report.as_ref().unwrap();
    let literal = vec![
        native::Pair { a: 0, b: 10 },
        native::Pair { a: 1, b: 9 },
        native::Pair { a: 2, b: 8 },
    ];
    let state = hairpin
        .retained
        .iter()
        .find(|state| {
            state.structure.pairs == literal
                && state.structure.outer_end == native::EndState::Bare
                && state.structure.inner_end == native::EndState::Bare
        })
        .expect("actual primary hairpin trace retained by the native search");
    // Literal primary scalar sum, independently specified from the source facts:
    // CG stack −2.17; GC stack −2.24; five-base hairpin +3.30;
    // CG/GA closing terminal mismatch −1.23 kcal/mol.
    assert_eq!(state.energy_microkcal_per_mol, Some(-2_340_000));
    assert_eq!(
        state
            .terms
            .iter()
            .map(|term| term.microkcal_per_mol)
            .collect::<Vec<_>>(),
        [-2_170_000, -2_240_000, 3_300_000, -1_230_000]
    );
    assert!(state.objective_satisfied);
    assert!(hairpin.request.strands[0].in_declared_tail(2).unwrap());
    assert!(!hairpin.request.strands[0].in_declared_tail(8).unwrap());

    for index in [1, 2] {
        let dimer = report.rows[index].report.as_ref().unwrap();
        assert!(dimer.request.same_species());
        // GC/CG −2.24 + association1.96 + actual twofold symmetry0.43.
        assert_eq!(dimer.best_evaluated_energy_microkcal_per_mol, Some(150_000));
        assert_eq!(
            dimer.retained[0].structure.pairs,
            [native::Pair { a: 0, b: 1 }, native::Pair { a: 1, b: 0 },]
        );
        assert_eq!(dimer.counts.evaluated_known, 1);
    }
    assert_ne!(
        batch.requests[1].revision().unwrap(),
        batch.requests[2].revision().unwrap()
    );
    let unknown = report.rows[3].report.as_ref().unwrap();
    assert!(unknown.best_evaluated_energy_microkcal_per_mol.is_none());
    assert!(!unknown.parameter_coverage_complete);
    assert!(unknown.counts.pruned_unknown_prefixes > 0);
    assert!(!unknown.missing_examples.is_empty());

    let mut limited = native::BatchRequest {
        requests: vec![dimer("a", "b", 0, 1); 3],
    };
    for row in &mut limited.requests {
        row.limits.max_evaluations = 1;
    }
    let summary = call!("analyze_oligo_structures", json!({"request":limited}));
    let report = artifact!(summary, &limited);
    assert_eq!(report.usage_after.evaluations, 1);
    assert_eq!(report.rows[0].state, native::RowState::Evaluated);
    assert_eq!(report.rows[1].state, native::RowState::NotEvaluatedLimit);
    assert_eq!(report.rows[2].state, native::RowState::NotEvaluatedLimit);
    assert!(!report.search_complete);
    for row in &mut limited.requests {
        row.limits.max_evaluations = 50_000;
        row.limits.max_work = 3;
    }
    let summary = call!("analyze_oligo_structures", json!({"request":limited}));
    let report = artifact!(summary, &limited);
    assert!(report.usage_after.work_charge <= 3);
    assert!(!report.search_complete);
    assert!(
        report
            .rows
            .iter()
            .all(|row| row.report.as_ref().is_none_or(|r| !r.search_complete))
    );
    assert_eq!(report.rows[2].state, native::RowState::NotEvaluatedLimit);

    let mut wrong = batch.clone();
    wrong.requests[0].conditions.temperature_milli_c = 60000;
    reject!(json!({"request":wrong}));
    let mut wrong = batch.clone();
    wrong.requests[0].conditions.sodium_micromolar = 50_000;
    reject!(json!({"request":wrong}));
    for old_mode in ["Homodimer", "Heterodimer"] {
        let mut wrong = serde_json::to_value(&batch).unwrap();
        wrong["requests"][1]["mode"] = json!({(old_mode):{"ends":"BothThreePrime"}});
        reject!(json!({"request":wrong}));
    }
    let documents_after = call!("list_documents", json!({}));
    assert_eq!(documents_after["documents"], documents_before["documents"]);
    assert!(documents_after["documents"].as_array().unwrap().is_empty());
    client.cancel().await.unwrap();
    server.await.unwrap();
}
