//! Literal physical structure evidence through both real binary dispatch paths.
use collagene_core::{
    cloning::pcr::primers::thermodynamics::structure as energy,
    protocol::{
        execution,
        request::Request,
        response::Response,
        schema::{AnalysisJob, AnalysisResult, WORKER_SCHEMA_VERSION},
        session::AnalysisSession,
    },
};
use collagene_model::Sequence;

#[test]
fn structure_batch_keeps_primary_energy_source_coordinates_and_one_budget_across_dispatch() {
    let request = energy::BatchRequest {
        requests: [false, true]
            .into_iter()
            .map(|three_prime| energy::Request {
                profile: energy::Profile::PrimaryDnaUnbranched37V1,
                conditions: energy::Conditions::reference(),
                strands: vec![energy::Strand {
                    id: "ordered-primer".into(),
                    ordered: Sequence::dna("CGCGAAAAGCG").unwrap(),
                    declared_tail_length: 1,
                }],
                mode: energy::Mode::Hairpin { three_prime },
                options: energy::Options::default(),
                limits: energy::Limits::default(),
            })
            .collect(),
    };
    let context = request.revision().unwrap();
    let wire = Request {
        id: 81,
        revision: context.clone(),
        job: AnalysisJob::AnalyzeOligoStructures {
            request: request.clone(),
        },
    }
    .encode()
    .unwrap();
    let mut session = AnalysisSession::default();
    for bytes in [
        execution::process_request(&wire).unwrap(),
        session.process_request(&wire).unwrap(),
    ] {
        let response = Response::decode(&bytes).unwrap();
        assert_eq!(response.id, 81);
        assert_eq!(response.revision, context);
        let AnalysisResult::OligoStructureAnalysis(report) = response.result else {
            panic!("wrong worker result");
        };
        report.validate_request(&request).unwrap();
        assert_eq!(report.rows.len(), 2);
        let first = report.rows[0].report.as_ref().unwrap();
        let second = report.rows[1].report.as_ref().unwrap();
        assert!(first.usage_after.work_charge > first.usage_before.work_charge);
        assert!(second.usage_before.work_charge >= first.usage_after.work_charge);
        let literal = first
            .retained
            .iter()
            .find(|result| {
                result.structure.pairs
                    == [
                        energy::Pair { a: 0, b: 10 },
                        energy::Pair { a: 1, b: 9 },
                        energy::Pair { a: 2, b: 8 },
                    ]
            })
            .expect("literal known stem was not retained");
        // Independent primary arithmetic: -2.17 -2.24 +3.3 -1.23.
        assert_eq!(literal.energy_microkcal_per_mol, Some(-2_340_000));
        assert!(literal.objective_satisfied);
        assert_eq!(first.request.strands[0].declared_tail_length, 1);
        assert_eq!(first.request.strands[0].ordered.as_str(), "CGCGAAAAGCG");
        let mut altered = report.clone();
        altered.rows[0].report.as_mut().unwrap().retained[0].terms[0].microkcal_per_mol += 1;
        assert!(
            Response {
                id: 81,
                revision: context.clone(),
                result: AnalysisResult::OligoStructureAnalysis(altered),
            }
            .encode()
            .is_err()
        );
    }
    let mut previous = wire.clone();
    previous[4..6].copy_from_slice(&(WORKER_SCHEMA_VERSION - 1).to_le_bytes());
    assert!(execution::process_request(&previous).is_err());
    let wrong_context = Request {
        id: 81,
        revision: "0".repeat(64),
        job: AnalysisJob::AnalyzeOligoStructures { request },
    };
    assert!(
        wrong_context
            .encode()
            .and_then(|bytes| collagene_core::protocol::execution::process_request(&bytes))
            .is_err()
    );
}
