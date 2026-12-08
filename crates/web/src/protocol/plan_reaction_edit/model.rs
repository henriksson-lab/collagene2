use collagene_core::{
    cloning::golden_gate::{GoldenGateEnzyme, GoldenGateOptions, plan_reaction},
    planning::plan::{DesignPlan, Operation, Source},
};
#[derive(Clone, PartialEq, Eq)]
pub(super) struct Form {
    pub enzyme: String,
    pub circular: bool,
    pub both_orientations: bool,
    pub minimum: String,
    pub maximum: String,
    pub products: String,
    pub states: String,
}
impl Form {
    pub fn capture(options: &GoldenGateOptions) -> Self {
        Self {
            enzyme: match options.enzyme {
                GoldenGateEnzyme::BsaI => "BsaI",
                GoldenGateEnzyme::BsmBI => "BsmBI",
                GoldenGateEnzyme::BbsI => "BbsI",
                GoldenGateEnzyme::SapI => "SapI",
            }
            .into(),
            circular: options.circular,
            both_orientations: options.both_orientations,
            minimum: options.min_fragments.to_string(),
            maximum: options.max_fragments.to_string(),
            products: options.max_products.to_string(),
            states: options.max_states.to_string(),
        }
    }
    pub fn options(&self) -> Result<GoldenGateOptions, String> {
        fn number(raw: &str, label: &str) -> Result<usize, String> {
            if raw.is_empty() || raw.len() > 20 || !raw.bytes().all(|byte| byte.is_ascii_digit()) {
                return Err(format!("Enter an explicit whole number for {label}"));
            }
            raw.parse()
                .map_err(|_| format!("{label} exceeds the supported range"))
        }
        let options = GoldenGateOptions {
            enzyme: match self.enzyme.as_str() {
                "BsaI" => GoldenGateEnzyme::BsaI,
                "BsmBI" => GoldenGateEnzyme::BsmBI,
                "BbsI" => GoldenGateEnzyme::BbsI,
                "SapI" => GoldenGateEnzyme::SapI,
                _ => return Err("Choose a supported Type IIS enzyme".into()),
            },
            circular: self.circular,
            both_orientations: self.both_orientations,
            min_fragments: number(&self.minimum, "minimum fragment count")?,
            max_fragments: number(&self.maximum, "maximum fragment count")?,
            max_products: number(&self.products, "retained product limit")?,
            max_states: number(&self.states, "search limit")?,
        };
        options.validate().map_err(|error| error.to_string())?;
        Ok(options)
    }
    /// An unfinished probe is never an implicit candidate-zero selection.
    pub fn proposal(
        &self,
        parent: DesignPlan,
        index: usize,
        insert: bool,
        templates: Vec<Source>,
    ) -> Result<(String, plan_reaction::Request), String> {
        if templates.is_empty() || templates.len() > 32 {
            return Err("Choose 1–32 source substrates".into());
        }
        let options = self.options()?;
        let operation = Operation::GoldenGate {
            templates,
            candidate_index: options.max_products,
            options,
        };
        let before = parent.revision();
        let plan = if insert {
            parent.inserted(index, operation)
        } else {
            parent.replaced(index, operation)
        }
        .map_err(|error| error.to_string())?;
        Ok((
            before,
            plan_reaction::Request {
                plan,
                step_index: index,
            },
        ))
    }
}
pub(super) fn source_label(source: &Source) -> String {
    match source {
        Source::Input(id) => format!("Input {id}"),
        Source::Step(index) => format!("Step {} product", index + 1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::{
        chemistry::Strand, planning::plan::PlanInput, sequence::analysis::Primer,
    };
    use collagene_model::{Molecule, Topology};
    #[test]
    fn live_step_proposal_keeps_native_dependencies_and_requires_explicit_selection() {
        let stock = Molecule::dna(
            "Original source",
            "AGTCCGATGCTACGTAGGACTTCA",
            Topology::Linear,
        )
        .unwrap();
        let target =
            Molecule::dna("Independent final reference", "ACTG", Topology::Circular).unwrap();
        let parent = DesignPlan {
            name: "Live assembly stages".into(),
            target_revision: target.revision(),
            standard: None,
            inputs: vec![PlanInput {
                id: "stock".into(),
                revision: stock.revision(),
                molecule: stock,
            }],
            steps: vec![Operation::Pcr {
                binding: None,
                template: Source::Input("stock".into()),
                forward: Primer::new("F", "AGTCCGAT", "").unwrap(),
                reverse: Primer::new("R", "TGAAGTCC", "").unwrap(),
                template_strand: Strand::Top,
                parental_template_treatment: None,
            }],
        };
        let before = parent.revision();
        let form = Form::capture(&GoldenGateOptions::default());
        let (captured, request) = form
            .proposal(parent.clone(), 1, true, vec![Source::Step(0)])
            .unwrap();
        assert_eq!(captured, before);
        assert_eq!(
            request.plan.inputs.len(),
            1,
            "No synthetic intermediate PlanInput"
        );
        assert_eq!(request.plan.target_revision, target.revision());
        assert!(
            matches!(&request.plan.steps[1],Operation::GoldenGate{templates,candidate_index,options}
            if templates==&[Source::Step(0)]&&*candidate_index==options.max_products)
        );
        assert!(
            form.proposal(parent.clone(), 1, true, vec![Source::Step(1)])
                .is_err()
        );
        let mut invalid = form;
        invalid.maximum = "33".into();
        assert!(
            invalid
                .proposal(parent.clone(), 1, true, vec![Source::Step(0)])
                .is_err()
        );
        assert_eq!(
            parent.revision(),
            before,
            "Failed edits leave the parent unchanged"
        );
    }
}
