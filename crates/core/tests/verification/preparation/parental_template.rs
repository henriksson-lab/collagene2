use collagene_core::{
    chemistry::{
        Strand,
        methylation::{MethylationState, Outcome},
        tracked_duplex::GenerationAssumptions,
    },
    cloning::{
        pcr::template_carryover::{ReviewState, Treatment},
        restriction::catalog::ProfileRef,
    },
    documents::transfer::{self, Candidate},
    planning::plan::{DesignPlan, Operation, PlanInput, Source},
    protocol::{
        self,
        request::Request,
        schema::{AnalysisJob, AnalysisResult},
    },
    sequence::analysis::Primer,
    verification::{self, evidence::Status},
};
use collagene_model::{Molecule, Topology};

fn fixture(body: &str) -> (DesignPlan, Molecule) {
    let dna = format!("AGTCCGAT{body}GCTACGTAGGACTTCAGACCTGTA");
    let source = Molecule::dna("literal original parent", &dna, Topology::Linear).unwrap();
    let target = Molecule::dna(
        "independently declared amplicon",
        &format!("GG{dna}CC"),
        Topology::Linear,
    )
    .unwrap();
    let plan = DesignPlan {
        standard: None,
        name: "Parent and newly synthesized product stay distinct".into(),
        target_revision: target.revision(),
        inputs: vec![PlanInput {
            id: "parent".into(),
            revision: source.revision(),
            molecule: source,
        }],
        steps: vec![
            Operation::DeclareSourceModifications {
                template: Source::Input("parent".into()),
                assumptions: GenerationAssumptions {
                    host: None,
                    dam: MethylationState::FullyModified,
                    dcm: MethylationState::Unmodified,
                    cpg: MethylationState::Unmodified,
                },
            },
            Operation::Pcr {
                binding: None,
                template: Source::Step(0),
                forward: Primer::new("forward", "AGTCCGAT", "GG").unwrap(),
                reverse: Primer::new("reverse", "TACAGGTC", "GG").unwrap(),
                template_strand: Strand::Top,
                parental_template_treatment: Some(Treatment {
                    profile: ProfileRef::dpni_current().unwrap(),
                    conditions: None,
                }),
            },
        ],
    };
    (plan, target)
}

#[test]
fn native_parent_product_binding_survives_current_candidate_worker_and_protocols() {
    let (plan, target) = fixture("C");
    let expected = "GGAGTCCGATCGCTACGTAGGACTTCAGACCTGTACC";
    assert_eq!(target.sequence.as_str(), expected);
    let restored =
        transfer::load_candidate(&transfer::save_candidate(&Candidate::new(plan.clone())).unwrap())
            .unwrap();
    let request = Request {
        id: 991,
        revision: target.revision(),
        job: AnalysisJob::Verify {
            plan: restored.plan,
            target: target.clone(),
        },
    };
    let bytes = protocol::execution::process_request(&Request::encode(&request).unwrap()).unwrap();
    let AnalysisResult::Verification(report) =
        protocol::response::Response::decode(&bytes).unwrap().result
    else {
        panic!("native verification result")
    };
    assert_eq!(report.status, Status::ConsistentUnderAssumptions);
    assert_eq!(report.final_product().unwrap().sequence.as_str(), expected);
    report.validate_for_plan(&plan).unwrap();
    let review = report
        .step_reports
        .iter()
        .find_map(|entry| entry.parental_template_review())
        .unwrap();
    assert_eq!(review.binding.parent, Source::Step(0));
    assert_eq!(review.binding.pcr_step, 1);
    let ReviewState::Assessed {
        parent, product, ..
    } = &review.state
    else {
        panic!("actual states assessed")
    };
    assert_eq!(parent.sites.len(), 1);
    assert_eq!(parent.sites[0].recognition_start, 5);
    assert_eq!(
        parent.sites[0].cuts[0]
            .bounded
            .map(|cut| cut.require_pair().unwrap().top as usize),
        Some(7)
    );
    assert_eq!(parent.sites[0].outcome, Outcome::PermittedUnderProfile);
    assert_eq!(product.sites[0].recognition_start, 7);
    assert_eq!(product.sites[0].outcome, Outcome::Blocked);
    let mut altered = report.clone();
    let collagene_core::verification::evidence::StepEvidence::ParentalTemplate(review) =
        &mut altered.step_reports[0].evidence
    else {
        panic!()
    };
    review.binding.parent = Source::Input("parent".into());
    assert!(altered.validate_for_plan(&plan).is_err());
    let mut altered = report;
    altered.step_reports.clear();
    assert!(altered.validate_for_plan(&plan).is_err());
    let html = verification::output::export_protocol_html(&plan, &target);
    assert!(
        html.contains("Parental-template treatment")
            && html.contains("Template removal: not assessed")
            && html.contains("PCR product: 0 of")
    );
    let pdf = collagene_core::output::pdf::export_protocol_pdf(&plan, &target).unwrap();
    assert!(pdf.bytes.starts_with(b"%PDF"));
}

#[test]
fn capped_parental_advice_preserves_the_reconstructed_product_and_molecular_status() {
    let (plan, target) = fixture(&"CGATC".repeat(150));
    let report = verification::engine::verify(&plan, &target);
    assert_eq!(report.status, Status::ConsistentUnderAssumptions);
    assert_eq!(report.final_product().unwrap().sequence, target.sequence);
    report.validate_for_plan(&plan).unwrap();
    let review = report
        .step_reports
        .iter()
        .find_map(|entry| entry.parental_template_review())
        .unwrap();
    let ReviewState::Assessed { parent, .. } = &review.state else {
        panic!("bounded eligibility evidence")
    };
    assert!(!parent.complete);
    assert!(!parent.products_determined);
    assert!(!parent.limits.is_empty());
}

#[test]
fn missing_private_parent_stays_unavailable_and_oversized_advice_is_refused_before_reconstruction()
{
    let (mut plan, target) = fixture("C");
    plan.steps.remove(0);
    let Operation::Pcr { template, .. } = &mut plan.steps[0] else {
        panic!()
    };
    *template = Source::Input("parent".into());
    let report = verification::engine::verify(&plan, &target);
    assert_eq!(report.status, Status::ConsistentUnderAssumptions);
    let review = report.step_reports[0].parental_template_review().unwrap();
    assert!(matches!(review.state, ReviewState::Unavailable { .. }));
    report.validate_for_plan(&plan).unwrap();
    plan.steps = vec![plan.steps[0].clone(); 33];
    let refused = verification::engine::verify(&plan, &target);
    assert_eq!(refused.status, Status::Invalid);
    assert!(refused.steps.is_empty());
}
