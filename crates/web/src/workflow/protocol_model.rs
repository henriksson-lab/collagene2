//! Captured display/export inputs; protocol instructions remain native-owned.
use collagene_core::{
    planning::workflow::{Assessment, Workflow},
    protocol::schema::AnalysisJob,
};
use collagene_model::Molecule;

#[derive(Clone)]
pub(super) struct ProtocolSource {
    pub fingerprint: String,
    pub workflow: Workflow,
    pub target: Molecule,
}
impl ProtocolSource {
    pub fn is_ready(workflow: &Workflow, assessment: Option<&Assessment>) -> bool {
        let Some(assessment) = assessment else {
            return false;
        };
        let supported_status = if workflow.builder_enabled() {
            matches!(
                assessment.label.as_str(),
                "Matches builder" | "Sequence matches"
            )
        } else {
            assessment.label == "Product calculated"
        };
        !workflow.plan.steps.is_empty()
            && (!workflow.builder_enabled()
                || workflow
                    .builder
                    .as_ref()
                    .is_some_and(|builder| builder.method.is_some()))
            && supported_status
            && assessment.product.is_some()
            && assessment.protocol_target.is_some()
    }
    pub fn capture(workflow: &Workflow, assessment: Option<&Assessment>) -> Result<Self, String> {
        workflow.validate_structure()?;
        if !Self::is_ready(workflow, assessment) {
            return Err("Complete the workflow to view its protocol.".into());
        }
        let assessment = assessment.ok_or("Check the workflow first.")?;
        let target = assessment
            .protocol_target
            .as_ref()
            .ok_or("Complete the workflow to view its protocol.")?
            .clone();
        target.validate().map_err(|error| error.to_string())?;

        Ok(Self {
            fingerprint: workflow.fingerprint()?,
            workflow: workflow.clone(),
            target,
        })
    }
    pub fn html_job(&self) -> AnalysisJob {
        AnalysisJob::ExportWorkflowProtocol {
            workflow: self.workflow.clone(),
            format: collagene_core::output::workflow_protocol::Format::Html,
        }
    }
    pub fn pdf_job(&self) -> AnalysisJob {
        AnalysisJob::ExportWorkflowProtocol {
            workflow: self.workflow.clone(),
            format: collagene_core::output::workflow_protocol::Format::Pdf,
        }
    }
    pub fn matches(&self, workflow: &Workflow) -> bool {
        workflow.fingerprint().ok().as_ref() == Some(&self.fingerprint)
    }
}

/// Restrict the iframe before the native document's style, SVG or other content
/// is parsed. The iframe also has an empty sandbox and no referrer permission.
pub(super) fn sandbox_document(html: String) -> Result<String, String> {
    const CHARSET: &str = "<meta charset=\"utf-8\">";
    const POLICY: &str = "<meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; script-src 'none'; style-src 'unsafe-inline'; img-src data:; base-uri 'none'; form-action 'none'\">";
    let position = html
        .find(CHARSET)
        .map(|index| index + CHARSET.len())
        .ok_or("Invalid protocol preview document.")?;
    let mut document = String::with_capacity(html.len() + POLICY.len());
    document.push_str(&html[..position]);
    document.push_str(POLICY);
    document.push_str(&html[position..]);
    Ok(document)
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::{
        chemistry::Strand,
        planning::plan::{Operation, Source},
        sequence::analysis::Primer,
    };
    use collagene_model::Topology;

    fn fixture() -> (Workflow, Assessment) {
        let source = Molecule::dna("Source", &"ACGT".repeat(30), Topology::Linear).unwrap();
        let mut workflow = Workflow::new("Manual workflow".into());
        workflow.builder = None;
        workflow
            .capture(&source, "document".into(), "event".into(), None, false)
            .unwrap();
        workflow.plan.steps.push(Operation::Pcr {
            template: Source::Input(workflow.components[0].id.clone()),
            forward: Primer::new("Forward", "ACGTACGTACGTACGTACGT", "GGCC").unwrap(),
            reverse: Primer::new("Reverse", "ACGTACGTACGTACGTACGT", "").unwrap(),
            template_strand: Strand::Top,
            parental_template_treatment: None,
        });
        let target = Molecule::dna("Native product", "GGCCACGT", Topology::Linear).unwrap();
        let assessment = Assessment {
            label: "Product calculated".into(),
            detail: String::new(),
            product: Some(target.clone()),
            protocol_target: Some(target),
        };
        (workflow, assessment)
    }
    #[test]
    fn workflow_protocol_uses_native_target_and_invalidates_after_edit() {
        let (mut workflow, assessment) = fixture();
        let source = ProtocolSource::capture(&workflow, Some(&assessment)).unwrap();
        assert_eq!(source.target.sequence.as_str(), "GGCCACGT");
        assert_eq!(
            source.workflow.fingerprint().unwrap(),
            workflow.fingerprint().unwrap()
        );
        assert!(matches!(
            source.html_job(),
            AnalysisJob::ExportWorkflowProtocol {
                format: collagene_core::output::workflow_protocol::Format::Html,
                ..
            }
        ));
        assert!(source.matches(&workflow));
        if let Operation::Pcr { forward, .. } = &mut workflow.plan.steps[0] {
            forward.tail = "TTAA".into();
        }
        assert!(!source.matches(&workflow));
    }
    #[test]
    fn workflow_protocol_rejects_unchecked_and_partial_products() {
        let (mut workflow, mut assessment) = fixture();
        assert!(ProtocolSource::capture(&workflow, None).is_err());
        assessment.label = "Cannot yet check".into();
        assert!(ProtocolSource::capture(&workflow, Some(&assessment)).is_err());
        assessment.label = "Product calculated".into();
        assessment.protocol_target = None;
        assert!(ProtocolSource::capture(&workflow, Some(&assessment)).is_err());
        assessment.protocol_target = assessment.product.clone();
        workflow.plan.steps.clear();
        assert!(ProtocolSource::capture(&workflow, Some(&assessment)).is_err());
    }
    #[test]
    fn protocol_accepts_an_explicit_rescue_path_but_not_a_builder_mismatch() {
        use collagene_core::{
            cloning::overlap::profiles::OverlapMethod,
            planning::workflow::{Builder, BuilderMethod, Placement},
        };
        let (mut workflow, mut assessment) = fixture();
        workflow.builder = Some(Builder {
            enabled: true,
            method: Some(BuilderMethod::Overlap(
                collagene_core::planning::workflow::overlap::Settings::new(
                    OverlapMethod::InFusion,
                    20,
                ),
            )),
            arrangement: vec![Placement::Component {
                component: workflow.components[0].id.clone(),
                reverse: false,
            }],
            circular: false,
        });
        assessment.label = "Sequence matches".into();
        assert!(ProtocolSource::is_ready(&workflow, Some(&assessment)));
        assert!(ProtocolSource::capture(&workflow, Some(&assessment)).is_ok());
        assessment.label = "Does not match builder".into();
        assert!(!ProtocolSource::is_ready(&workflow, Some(&assessment)));
        assert!(ProtocolSource::capture(&workflow, Some(&assessment)).is_err());
    }
    #[test]
    fn protocol_preview_policy_precedes_document_content() {
        let document = sandbox_document(
            "<!doctype html><html><meta charset=\"utf-8\"><style>body{color:black}</style><img src=\"https://elsewhere.example/x\"></html>".into(),
        ).unwrap();
        assert!(
            document.find("Content-Security-Policy").unwrap() < document.find("<style>").unwrap()
        );
        assert!(document.contains("script-src 'none'"));
        assert!(document.contains("default-src 'none'"));
        assert!(sandbox_document("<html>Missing native document header</html>".into()).is_err());
    }
}
