//! Presentation of the next actionable workflow setting; no scientific verdicts.
use collagene_core::planning::workflow::{Assessment, BuilderMethod, Placement, Workflow};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Destination {
    Components,
    Method,
    Result,
}
impl Destination {
    pub fn section(self) -> &'static str {
        match self {
            Self::Components => "components",
            Self::Method => "method",
            Self::Result => "result",
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Readiness {
    pub message: String,
    pub action: &'static str,
    pub destination: Destination,
    pub ready: bool,
    pub unresolved: bool,
}
impl Readiness {
    fn blocked(message: impl Into<String>, action: &'static str, destination: Destination) -> Self {
        Self {
            message: message.into(),
            action,
            destination,
            ready: false,
            unresolved: false,
        }
    }
    pub fn current(
        workflow: &Workflow,
        running: bool,
        error: &str,
        assessment: Option<&Assessment>,
    ) -> Self {
        use Destination::*;
        if workflow.plan.inputs.is_empty() {
            return Self::blocked("Add components to this workflow.", "Components", Components);
        }
        if let Some(builder) = workflow.builder.as_ref().filter(|builder| builder.enabled) {
            if !builder
                .arrangement
                .iter()
                .any(|entry| matches!(entry, Placement::Component { .. }))
            {
                return Self::blocked(
                    "Add components to the construct.",
                    "Arrange components",
                    Components,
                );
            }
            let Some(method) = &builder.method else {
                return Self::blocked("Choose a method.", "Choose method", Method);
            };
            if let Some(preparations) = method.preparations() {
                if let Some(entry)=preparations.iter().find(|entry|matches!(&entry.preparation,collagene_core::planning::workflow::preparation::Preparation::Digest {enzymes,..} if enzymes.is_empty())) {
                    let label=workflow.component(&entry.component).map(|component|component.label.as_str()).unwrap_or("component");
                    return Self::blocked(format!("Choose cuts for {label}."),"Choose cuts",Components);
                }
            }
            match method {
                BuilderMethod::Annealing(settings)
                    if settings.top.is_empty() || settings.bottom.is_empty() =>
                {
                    return Self::blocked(
                        "Choose the top and bottom oligos.",
                        "Choose oligos",
                        Method,
                    );
                }
                BuilderMethod::Annealing(settings) if settings.candidate_index.is_none() => {
                    return Self::blocked("Choose an oligo pairing.", "Choose pairing", Method);
                }
                BuilderMethod::Recombination(settings)
                    if settings.sources.iter().any(String::is_empty) =>
                {
                    return Self::blocked(
                        "Choose both recombination sources.",
                        "Choose sources",
                        Method,
                    );
                }
                BuilderMethod::Recombination(settings)
                    if settings.candidate_id.is_none() || settings.component_id.is_none() =>
                {
                    return Self::blocked(
                        "Choose a recombination product.",
                        "Choose product",
                        Method,
                    );
                }
                BuilderMethod::Topo(settings) if settings.preparation.is_none() => {
                    return Self::blocked(
                        "Set the TOPO vector preparation and insert primers.",
                        "TOPO preparation",
                        Method,
                    );
                }
                BuilderMethod::Topo(settings)
                    if settings.orientation.is_none()
                        || settings.component.is_none()
                        || settings.seed.is_none() =>
                {
                    return Self::blocked(
                        "Choose a TOPO product path.",
                        "Choose TOPO product",
                        Method,
                    );
                }
                _ => (),
            }
        } else if workflow.plan.steps.is_empty() {
            return Self::blocked("Add an experimental stage.", "Add stage", Method);
        }
        if running {
            return Self::blocked("Updating design…", "Assembly settings", Method);
        }
        if !error.is_empty() {
            return Self::blocked(clean_message(workflow, error), "Review settings", Method);
        }
        if let Some(assessment) = assessment {
            let ready = if workflow.builder_enabled() {
                matches!(
                    assessment.label.as_str(),
                    "Matches builder" | "Sequence matches"
                )
            } else {
                assessment.label == "Product calculated"
            };
            if ready && assessment.product.is_some() && assessment.protocol_target.is_some() {
                let unresolved = assessment.label == "Sequence matches";
                return Self {
                    message: if unresolved {
                        "Sequence matches; some checks remain unresolved."
                    } else {
                        "Ready to create product."
                    }
                    .into(),
                    action: "Result",
                    destination: Result,
                    ready: true,
                    unresolved,
                };
            }
            let detail = assessment.detail.trim();
            if !detail.is_empty()
                && !detail.contains("One or more steps could not be reconstructed")
            {
                return Self::blocked(clean_message(workflow, detail), "Review settings", Method);
            }
        }
        if assessment.is_none() {
            return Self::blocked("Updating design…", "Design", Result);
        }
        Self::blocked(
            "Review fragment preparation and junctions.",
            "Review assembly",
            Method,
        )
    }
}
fn clean_message(workflow: &Workflow, message: &str) -> String {
    let mut message = message.lines().next().unwrap_or_default().trim().to_owned();
    let mut components = workflow.components.iter().collect::<Vec<_>>();
    components.sort_by_key(|component| std::cmp::Reverse(component.id.len()));
    for component in components {
        message = message.replace(&component.id, &component.label);
    }
    if message.is_empty()
        || message.contains("{\"")
        || message.contains("event-")
        || message.contains("plan_revision")
    {
        return "Review fragment preparation and junctions.".into();
    }
    message.chars().take(240).collect()
}
#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::planning::workflow::overlap;
    use collagene_model::{Molecule, Topology};
    #[test]
    fn missing_components_and_method_point_to_their_settings() {
        let mut workflow = Workflow::new("Plasmid".into());
        assert_eq!(
            Readiness::current(&workflow, false, "", None).destination,
            Destination::Components
        );
        let molecule = Molecule::dna(
            "Insert",
            "ACGTACGTACGTACGTACGTACGTACGTACGT",
            Topology::Linear,
        )
        .unwrap();
        workflow
            .capture(&molecule, "source".into(), "original".into(), None, false)
            .unwrap();
        workflow.place_component("component-1").unwrap();
        let readiness = Readiness::current(&workflow, false, "", None);
        assert_eq!(readiness.destination, Destination::Method);
        assert_eq!(readiness.action, "Choose method");
    }
    #[test]
    fn unresolved_digest_blocks_a_previously_calculated_product() {
        let molecule = Molecule::dna("Insert", &"ACGT".repeat(20), Topology::Linear).unwrap();
        let mut workflow = Workflow::new("Product".into());
        workflow
            .capture(&molecule, "source".into(), "original".into(), None, false)
            .unwrap();
        workflow.place_component("component-1").unwrap();
        workflow.builder.as_mut().unwrap().method =
            Some(BuilderMethod::RestrictionLigation(Default::default()));
        workflow.ensure_preparations();
        let previous = Assessment {
            label: "Matches builder".into(),
            detail: String::new(),
            product: Some(molecule.clone()),
            protocol_target: Some(molecule),
        };
        let readiness = Readiness::current(&workflow, false, "", Some(&previous));
        assert!(!readiness.ready);
        assert_eq!(readiness.destination, Destination::Components);
        assert_eq!(
            readiness.message,
            format!("Choose cuts for {}.", workflow.components[0].label)
        );
    }

    #[test]
    fn an_edited_design_waits_for_automatic_calculation() {
        let molecule = Molecule::dna("Insert", &"ACGT".repeat(20), Topology::Linear).unwrap();
        let mut workflow = Workflow::new("Product".into());
        workflow
            .capture(&molecule, "source".into(), "original".into(), None, false)
            .unwrap();
        workflow.place_component("component-1").unwrap();
        workflow.builder.as_mut().unwrap().method =
            Some(BuilderMethod::Overlap(overlap::Settings::new(
                collagene_core::cloning::overlap::profiles::OverlapMethod::Gibson,
                20,
            )));
        let pending = Readiness::current(&workflow, false, "", None);
        assert!(!pending.ready);
        assert_eq!(pending.message, "Updating design…");
        let failed = Readiness::current(&workflow, false, "Insert lacks an overlap.", None);
        assert!(!failed.ready);
        assert_eq!(failed.message, "Insert lacks an overlap.");
    }

    #[test]
    fn product_preview_and_supported_native_status_are_both_required() {
        let mut workflow = Workflow::new("Plasmid".into());
        let molecule = Molecule::dna(
            "Insert",
            "ACGTACGTACGTACGTACGTACGTACGTACGT",
            Topology::Linear,
        )
        .unwrap();
        workflow
            .capture(&molecule, "source".into(), "original".into(), None, false)
            .unwrap();
        workflow.place_component("component-1").unwrap();
        workflow.builder.as_mut().unwrap().method =
            Some(BuilderMethod::Overlap(overlap::Settings::new(
                collagene_core::cloning::overlap::profiles::OverlapMethod::HiFi,
                20,
            )));
        let mut assessment = Assessment {
            label: "Matches builder".into(),
            detail: String::new(),
            product: Some(molecule.clone()),
            protocol_target: Some(molecule),
        };
        assert!(Readiness::current(&workflow, false, "", Some(&assessment)).ready);
        assessment.product = None;
        assert!(!Readiness::current(&workflow, false, "", Some(&assessment)).ready);
    }
}
