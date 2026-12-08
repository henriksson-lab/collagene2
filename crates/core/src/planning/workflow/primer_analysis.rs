//! Explicit primer pairs analyzed against one current input or reconstructed step.
//! Reference binding and Tm never establish physical material or PCR success.
use super::{Workflow, preparation::OrderedPrimer};
use crate::{
    cloning::pcr::primers::{self, BindingOptions, ComplementarityReport, ThermoConditions},
    planning::plan::{PcrBinding, Source},
    protocol::schema::PrimerEvidence,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub workflow: Workflow,
    pub source: Source,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub binding: Option<PcrBinding>,
    pub forward: OrderedPrimer,
    pub reverse: OrderedPrimer,
    pub conditions: ThermoConditions,
    pub binding_options: BindingOptions,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub request_fingerprint: String,
    pub source_revision: String,
    pub conditions: ThermoConditions,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PrimerEvidence, 2>")]
    pub primers: Vec<PrimerEvidence>,
    pub heterodimer: ComplementarityReport,
}
impl Report {
    pub fn annealing_key(&self) -> Option<String> {
        let [a, b] = self.primers.as_slice() else {
            return None;
        };
        super::lab_settings::LabSettings::annealing_key(
            &self.source_revision,
            &format!("{}:{}", a.analysis.ordered_sequence, a.analysis.annealing),
            &format!("{}:{}", b.analysis.ordered_sequence, b.analysis.annealing),
            &self.conditions,
        )
        .ok()
    }
    pub fn annealing_temperature(
        &self,
        settings: &super::lab_settings::LabSettings,
    ) -> Option<super::lab_settings::AnnealingTemperature> {
        let [a, b] = self.primers.as_slice() else {
            return None;
        };
        settings.pcr_temperature(
            &self.annealing_key()?,
            [
                (
                    a.analysis.tm.as_ref().map(|tm| tm.tm_c),
                    a.analysis.annealing.len(),
                ),
                (
                    b.analysis.tm.as_ref().map(|tm| tm.tm_c),
                    b.analysis.annealing.len(),
                ),
            ],
        )
    }
}
#[derive(Serialize)]
struct Analysis<'a> {
    workflow: &'a Workflow,
    source: &'a Source,
    binding: &'a Option<PcrBinding>,
    forward: &'a OrderedPrimer,
    reverse: &'a OrderedPrimer,
    conditions: &'a ThermoConditions,
    binding_options: &'a BindingOptions,
}
const MAX_ANALYSIS_JSON_BYTES: usize = 16 << 20;
/// The exact non-workflow JSON fields, borrowed from the current request.
#[derive(Serialize)]
struct Arguments<'a> {
    source: &'a Source,
    binding: &'a Option<PcrBinding>,
    forward: &'a OrderedPrimer,
    reverse: &'a OrderedPrimer,
    conditions: &'a ThermoConditions,
    binding_options: &'a BindingOptions,
}
impl Request {
    fn analysis(&self) -> Analysis<'_> {
        Analysis {
            workflow: &self.workflow,
            source: &self.source,
            binding: &self.binding,
            forward: &self.forward,
            reverse: &self.reverse,
            conditions: &self.conditions,
            binding_options: &self.binding_options,
        }
    }
    pub fn revision(&self) -> Result<String, String> {
        self.analysis().revision()
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn execute(&self) -> Result<Report, String> {
        let frame = Frame::new(&self.workflow)?;
        let admitted = frame.admit(self.analysis())?;
        let end = match self.source {
            Source::Input(_) => 0,
            Source::Step(index) => index + 1,
        };
        let prefix = super::native_sources::PrefixReplay::new(&self.workflow, end)?;
        admitted.analyze(prefix.reference(&self.source)?)
    }
}
/// One immutable, admitted workflow for native primer analyses in a request or
/// protocol render. It is not serialized and cannot be restored by a report.
pub(crate) struct Frame<'a> {
    workflow: &'a Workflow,
    fingerprint: String,
    workflow_json_bytes: usize,
}
#[cfg(test)]
thread_local! { static WORKFLOW_ADMISSIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) }; }
#[cfg(test)]
pub(crate) fn take_workflow_admissions() -> usize {
    WORKFLOW_ADMISSIONS.with(|count| count.replace(0))
}
impl<'a> Frame<'a> {
    pub(crate) fn new(workflow: &'a Workflow) -> Result<Self, String> {
        #[cfg(test)]
        WORKFLOW_ADMISSIONS.with(|count| count.set(count.get() + 1));
        let fingerprint = workflow.fingerprint()?;
        let workflow_json_bytes =
            crate::encoding::bounded_json::size(workflow, MAX_ANALYSIS_JSON_BYTES)
                .map_err(|error| error.to_string())?;
        Ok(Self {
            workflow,
            fingerprint,
            workflow_json_bytes,
        })
    }
    pub(crate) fn workflow(&self) -> &'a Workflow {
        self.workflow
    }
    fn admit<'b>(&self, analysis: Analysis<'b>) -> Result<AdmittedAnalysis<'b>, String> {
        if !std::ptr::eq(self.workflow, analysis.workflow) {
            return Err("Primer analysis belongs to another workflow frame.".into());
        }
        analysis.validate_arguments()?;
        let arguments = analysis.arguments();
        let argument_bytes =
            crate::encoding::bounded_json::size(&arguments, MAX_ANALYSIS_JSON_BYTES)
                .map_err(|error| error.to_string())?;
        // Arguments already owns the outer braces; inserting the workflow
        // field adds only its quoted name, colon and separating comma.
        self.workflow_json_bytes
            .checked_add(argument_bytes)
            .and_then(|bytes| bytes.checked_add(b"\"workflow\":,".len()))
            .filter(|bytes| *bytes <= MAX_ANALYSIS_JSON_BYTES)
            .ok_or("Primer analysis exceeds its 16 MiB request limit.")?;
        let fingerprint = crate::encoding::bounded_json::hash(&(
            "workflow-primer-analysis-3",
            &self.fingerprint,
            analysis.source,
            analysis.binding,
            analysis.forward,
            analysis.reverse,
            analysis.conditions,
            analysis.binding_options,
        ))
        .map_err(|error| error.to_string())?;
        Ok(AdmittedAnalysis {
            analysis,
            fingerprint,
        })
    }
    /// Borrow the exact template produced by the enclosing fresh evaluation.
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) fn analyze_template(
        &self,
        source: &Source,
        binding: &Option<PcrBinding>,
        forward: &OrderedPrimer,
        reverse: &OrderedPrimer,
        template: &collagene_model::Molecule,
        binding_options: &BindingOptions,
    ) -> Result<Report, String> {
        self.admit(Analysis {
            workflow: self.workflow,
            source,
            binding,
            forward,
            reverse,
            conditions: &self.workflow.lab_settings.primer_conditions,
            binding_options,
        })?
        .analyze(template)
    }
}
struct AdmittedAnalysis<'a> {
    analysis: Analysis<'a>,
    fingerprint: String,
}
impl Analysis<'_> {
    fn arguments(&self) -> Arguments<'_> {
        Arguments {
            source: self.source,
            binding: self.binding,
            forward: self.forward,
            reverse: self.reverse,
            conditions: self.conditions,
            binding_options: self.binding_options,
        }
    }
    pub fn revision(&self) -> Result<String, String> {
        Ok(Frame::new(self.workflow)?
            .admit(Analysis {
                workflow: self.workflow,
                source: self.source,
                binding: self.binding,
                forward: self.forward,
                reverse: self.reverse,
                conditions: self.conditions,
                binding_options: self.binding_options,
            })?
            .fingerprint)
    }
    fn validate_arguments(&self) -> Result<(), String> {
        self.conditions.validate().map_err(|e| e.to_string())?;
        for primer in [&self.forward, &self.reverse] {
            primer.validate()?;
        }
        match self.source {
            Source::Input(id)
                if self
                    .workflow
                    .plan
                    .inputs
                    .iter()
                    .any(|input| &input.id == id) =>
            {
                ()
            }
            Source::Step(index) if *index < self.workflow.plan.steps.len() => (),
            _ => return Err("Choose an existing workflow input or producer step.".into()),
        }
        let options = &self.binding_options;
        if options.max_hits == 0
            || options.max_hits > 10_000
            || options.max_work == 0
            || options.max_work > 200_000_000
            || options.max_mismatches > primers::MAX_OLIGO
            || options.min_three_prime_exact > primers::MAX_OLIGO
            || [&self.forward, &self.reverse].iter().any(|primer| {
                primer.sequence.len() >= 8
                    && (options.max_mismatches > primer.sequence.len()
                        || options.min_three_prime_exact > primer.sequence.len())
            })
        {
            return Err("Invalid primer binding limits.".into());
        }
        if let Some(binding) = self.binding {
            self.workflow.validate_pcr_binding(self.source, binding)?;
            if self.binding_options.max_mismatches != 0 {
                return Err("An exact component binding cannot declare mismatch alignment.".into());
            }
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn bound_primers(
        &self,
        template: &collagene_model::Molecule,
    ) -> Result<[(crate::sequence::analysis::Primer, bool); 2], String> {
        if let Some(binding) = self.binding {
            binding
                .validate_source(template)
                .map_err(|error| error.to_string())?;
            if let Some(component) = &binding.component {
                let expected = self
                    .workflow
                    .plan
                    .inputs
                    .iter()
                    .find(|input| &input.id == component)
                    .ok_or("PCR component template is unavailable.")?;
                // Assert this explicit occurrence's coordinate frame, without
                // identifying physical material by DNA equality. Native source
                // declarations may legitimately change names/chemistry metadata.
                if expected.molecule.sequence != template.sequence
                    || expected.molecule.topology != template.topology
                {
                    return Err(
                        "PCR component coordinates refer to another template sequence.".into(),
                    );
                }
            }
            Ok([
                (self.forward.bind_at(template, binding.start, false)?, false),
                (self.reverse.bind_at(template, binding.end, true)?, false),
            ])
        } else {
            Ok([
                self.forward.bind(template, false, &self.binding_options)?,
                self.reverse.bind(template, true, &self.binding_options)?,
            ])
        }
    }
}
impl AdmittedAnalysis<'_> {
    #[cfg(not(target_arch = "wasm32"))]
    fn analyze(&self, template: &collagene_model::Molecule) -> Result<Report, String> {
        let request_fingerprint = self.fingerprint.clone();
        let args = &self.analysis;
        let inferred = args.bound_primers(template)?;
        let mut evidence = Vec::with_capacity(2);
        for (primer, mismatched) in &inferred {
            let mut analysis = primers::analyze_primer(primer, args.conditions)
                .map_err(|error| error.to_string())?;
            if *mismatched {
                analysis.tm = None;
                analysis.tm_unavailable =
                    Some("The template alignment contains mismatches or ambiguous pairing.".into());
            }
            evidence.push(PrimerEvidence {
                analysis,
                bindings: primers::find_binding_sites(template, primer, args.binding_options)
                    .map_err(|error| error.to_string())?,
            });
        }
        let report = Report {
            request_fingerprint,
            source_revision: template.revision(),
            conditions: args.conditions.clone(),
            primers: evidence,
            heterodimer: primers::heterodimer(&inferred[0].0, &inferred[1].0)
                .map_err(|e| e.to_string())?,
        };
        report.validate_receipt(&report.request_fingerprint)?;
        Ok(report)
    }
}
fn complementary_shape(report: &ComplementarityReport, a: usize, b: usize) -> Result<(), String> {
    if report.max_run > a.min(b)
        || report.max_three_prime_run > report.max_run
        || report.warnings.len() > 16
        || report.warnings.iter().any(|warning| warning.len() > 4096)
    {
        return Err("Invalid primer complementarity summary.".into());
    }
    if let Some(run) = &report.strongest {
        if run.a_start >= run.a_end
            || run.a_end > a
            || run.b_start >= run.b_end
            || run.b_end > b
            || run.a_end - run.a_start != run.length
            || run.b_end - run.b_start != run.length
            || run.length != report.max_run
            || run.a_three_prime && run.a_end != a
            || run.b_three_prime && run.b_end != b
        {
            return Err("Invalid primer complementarity coordinates.".into());
        }
    } else if report.max_run != 0 {
        return Err("Primer complementarity coordinates are missing.".into());
    }
    Ok(())
}
impl Report {
    pub fn validate_receipt(&self, revision: &str) -> Result<(), String> {
        self.conditions
            .validate()
            .map_err(|error| error.to_string())?;
        if self.request_fingerprint != revision
            || revision.len() != 64
            || self.source_revision.len() != 64
            || !self
                .source_revision
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit())
            || self.primers.len() != 2
        {
            return Err("Primer analysis belongs to another workflow request.".into());
        }
        for evidence in &self.primers {
            let analysis = &evidence.analysis;
            let binding = &evidence.bindings;
            if analysis.name.len() > 1024
                || analysis.ordered_sequence.is_empty()
                || analysis.ordered_sequence.len() > primers::MAX_OLIGO
                || analysis.annealing.len() + analysis.tail.len() != analysis.ordered_sequence.len()
                || analysis.ordered_sequence != format!("{}{}", analysis.tail, analysis.annealing)
                || binding.source_revision != self.source_revision
                || binding.primer_name != analysis.name
                || binding.annealing != analysis.annealing
                || binding.hits.len() > 10_000
                || binding.hits.len() > binding.options.max_hits
                || binding.warnings.len() > 16
                || analysis.warnings.len() > 16
                || analysis.tm.is_some() == analysis.tm_unavailable.is_some()
                || analysis
                    .tm_unavailable
                    .as_ref()
                    .is_some_and(|text| text.len() > 4096)
                || binding.options.max_hits == 0
                || binding.options.max_hits > 10_000
                || binding.options.max_work == 0
                || binding.options.max_work > 200_000_000
                || binding.options.max_mismatches > analysis.annealing.len()
                || binding.options.min_three_prime_exact > analysis.annealing.len()
                || binding
                    .warnings
                    .iter()
                    .chain(&analysis.warnings)
                    .any(|warning| warning.len() > 4096)
                || analysis.homopolymer_run > analysis.ordered_sequence.len()
            {
                return Err("Invalid primer analysis receipt.".into());
            }
            if let Some(tm) = &analysis.tm {
                if tm.paired_length != analysis.annealing.len() || tm.conditions != self.conditions
                {
                    return Err("Primer Tm names another annealing domain.".into());
                }
                tm.conditions
                    .validate()
                    .map_err(|error| error.to_string())?;
                if !tm.tm_c.is_finite()
                    || !tm.delta_h_kcal_per_mol.is_finite()
                    || !tm.delta_s_cal_per_mol_kelvin_at_1m.is_finite()
                    || !tm.gc_fraction.is_finite()
                    || !(0.0..=1.0).contains(&tm.gc_fraction)
                    || tm.parameter_revision.len() != 64
                    || !tm
                        .parameter_revision
                        .bytes()
                        .all(|byte| byte.is_ascii_hexdigit())
                {
                    return Err("Invalid primer thermodynamic summary.".into());
                }
            }
            for gc in [&analysis.annealing_gc, &analysis.ordered_gc] {
                if !gc.minimum_fraction.is_finite()
                    || !gc.maximum_fraction.is_finite()
                    || !(0.0..=1.0).contains(&gc.minimum_fraction)
                    || !(gc.minimum_fraction..=1.0).contains(&gc.maximum_fraction)
                {
                    return Err("Invalid primer GC bounds.".into());
                }
            }
            complementary_shape(
                &analysis.hairpin,
                analysis.ordered_sequence.len(),
                analysis.ordered_sequence.len(),
            )?;
            complementary_shape(
                &analysis.homodimer,
                analysis.ordered_sequence.len(),
                analysis.ordered_sequence.len(),
            )?;
            for hit in &binding.hits {
                if hit.length != analysis.annealing.len()
                    || hit.start >= collagene_model::MAX_SEQUENCE_LEN
                    || hit.start.checked_add(hit.length).is_none()
                    || hit.three_prime_exact > hit.length
                    || hit.mismatches.len() > hit.length
                    || hit.ambiguous_positions.len() > hit.length
                    || hit
                        .mismatches
                        .iter()
                        .chain(&hit.ambiguous_positions)
                        .any(|position| *position >= hit.length)
                {
                    return Err("Invalid primer binding coordinates.".into());
                }
                let mut pending = vec![(&hit.location, 0)];
                let mut nodes = 0;
                while let Some((location, depth)) = pending.pop() {
                    nodes += 1;
                    if nodes > 8 || depth > 3 {
                        return Err("Invalid primer binding location.".into());
                    }
                    match location {
                        collagene_model::Location::Range {
                            start,
                            end,
                            before: false,
                            after: false,
                        } if start < end && *end <= collagene_model::MAX_SEQUENCE_LEN => (),
                        collagene_model::Location::Complement(child) => {
                            pending.push((child, depth + 1))
                        }
                        collagene_model::Location::Join(children) if children.len() == 2 => {
                            pending.extend(children.iter().map(|child| (child, depth + 1)))
                        }
                        _ => return Err("Invalid primer binding location.".into()),
                    }
                }
            }
        }
        complementary_shape(
            &self.heterodimer,
            self.primers[0].analysis.ordered_sequence.len(),
            self.primers[1].analysis.ordered_sequence.len(),
        )?;
        crate::encoding::bounded_json::preflight(self, 4 << 20).map_err(|e| e.to_string())
    }
    pub fn validate_for(&self, request: &Request) -> Result<(), String> {
        if self.conditions != request.conditions {
            return Err("Primer chemistry differs from the request.".into());
        }
        self.validate_receipt(&request.revision()?)?;
        for (evidence, primer) in self
            .primers
            .iter()
            .zip([&request.forward, &request.reverse])
        {
            if evidence.analysis.name != primer.name
                || evidence.analysis.ordered_sequence != primer.sequence.as_str()
                || evidence.bindings.options != request.binding_options
            {
                return Err("Primer domains or binding settings changed.".into());
            }
            if let Some(tm) = &evidence.analysis.tm {
                if tm.conditions != request.conditions {
                    return Err("Primer thermodynamic conditions changed.".into());
                }
            }
        }
        if let Source::Input(id) = &request.source {
            if request
                .workflow
                .plan
                .inputs
                .iter()
                .find(|input| &input.id == id)
                .is_none_or(|input| input.revision != self.source_revision)
            {
                return Err("The primer template changed.".into());
            }
        }
        Ok(())
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::{documents::history::DocumentHistory, planning::plan::Operation};
    use collagene_model::{Molecule, Topology};
    fn composite() -> Request {
        let mut workflow = Workflow::new("Joined template".into());
        for (index, bases) in ["AAAACCCCGGGGTTTT", "GGGGTTTTACGTAGCA"].iter().enumerate() {
            let molecule = Molecule::dna(format!("Part{index}"), bases, Topology::Linear).unwrap();
            let binding = DocumentHistory::new(format!("source{index}"), molecule.clone())
                .unwrap()
                .binding();
            workflow
                .capture(
                    &molecule,
                    binding.document_id,
                    binding.event_id,
                    None,
                    false,
                )
                .unwrap();
        }
        workflow.builder.as_mut().unwrap().enabled = false;
        workflow.plan.steps = vec![Operation::Overlap {
            fragments: vec![
                Source::Input("component-1".into()),
                Source::Input("component-2".into()),
            ],
            overlaps: vec![8],
            circular: false,
        }];
        Request {
            binding: None,
            workflow,
            source: Source::Step(0),
            forward: OrderedPrimer::new("Junction", "CCCCGGGGTTTTACGT").unwrap(),
            reverse: OrderedPrimer::new("Reverse", "TGCTACGT").unwrap(),
            conditions: Default::default(),
            binding_options: Default::default(),
        }
    }
    fn repeated_source_workflow() -> Workflow {
        fn dna(name: &str, seed: u64) -> Molecule {
            let mut state = seed;
            let bases = (0..1200)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    b"ACGT"[(state & 3) as usize] as char
                })
                .collect::<String>();
            Molecule::dna(name, &bases, Topology::Circular).unwrap()
        }
        let a = dna("Vector A", 731);
        let b = dna("Vector B", 879);
        let mut workflow = Workflow::new("Repeated vector regions".into());
        for (molecule, interval, document) in [
            (&a, (100, 320), "A"),
            (&b, (80, 300), "B"),
            (&a, (650, 930), "A"),
        ] {
            workflow
                .capture(
                    molecule,
                    document.into(),
                    format!("{document}-event"),
                    Some(interval),
                    false,
                )
                .unwrap();
            let id = workflow.components.last().unwrap().id.clone();
            workflow.place_component(&id).unwrap();
        }
        workflow.components[2].parent_input = Some("component-1".into());
        let builder = workflow.builder.as_mut().unwrap();
        builder.circular = false;
        let mut settings = super::super::overlap::Settings::new(
            crate::cloning::overlap::profiles::OverlapMethod::Gibson,
            20,
        );
        settings.backbone = Some("component-1".into());
        builder.method = Some(super::super::BuilderMethod::Overlap(settings));
        workflow.refresh_builder().unwrap();
        workflow
    }
    #[test]
    fn repeated_vector_pcr_uses_its_own_occurrence_for_tm_and_protocols() {
        use crate::output::{bench_protocol::BenchProtocol, workflow_protocol};
        use crate::verification::{engine, output::CheckedProtocol};
        let workflow = repeated_source_workflow();
        let (index, template, binding, forward, reverse) = workflow
            .plan
            .steps
            .iter()
            .enumerate()
            .find_map(|(index, operation)| {
                let Operation::Pcr {
                    template,
                    binding: Some(binding),
                    forward,
                    reverse,
                    ..
                } = operation
                else {
                    return None;
                };
                (binding.component.as_deref() == Some("component-3"))
                    .then_some((index, template, binding, forward, reverse))
            })
            .unwrap();
        assert_eq!(template, &Source::Input("component-1".into()));
        assert_eq!((binding.start, binding.end), (650, 930));
        let request = Request {
            workflow: workflow.clone(),
            source: template.clone(),
            binding: Some(binding.clone()),
            forward: OrderedPrimer::from_primer(forward).unwrap(),
            reverse: OrderedPrimer::from_primer(reverse).unwrap(),
            conditions: workflow.lab_settings.primer_conditions.clone(),
            binding_options: Default::default(),
        };
        take_workflow_admissions();
        let report = request.execute().unwrap();
        assert_eq!(
            take_workflow_admissions(),
            1,
            "The native request admits/hashes the immutable workflow once."
        );
        let source = &workflow.plan.inputs[0].molecule;
        for (evidence, primer) in report.primers.iter().zip([
            request
                .forward
                .bind_at(source, binding.start, false)
                .unwrap(),
            request.reverse.bind_at(source, binding.end, true).unwrap(),
        ]) {
            let expected = primers::analyze_primer(&primer, &request.conditions).unwrap();
            assert_eq!(evidence.analysis.annealing, expected.annealing);
            assert_eq!(
                evidence.analysis.tm.as_ref().unwrap().tm_c,
                expected.tm.as_ref().unwrap().tm_c
            );
        }
        take_workflow_admissions();
        report.validate_for(&request).unwrap();
        assert_eq!(
            take_workflow_admissions(),
            1,
            "An externally received report retains independent request validation."
        );
        let mut stale = request.clone();
        stale.binding.as_mut().unwrap().start += 1;
        assert!(report.validate_for(&stale).is_err());
        assert!(stale.execute().is_err());
        let (plan, target) = workflow.request().unwrap();
        let target = target.unwrap();
        let checked = CheckedProtocol::new(&plan, &target);
        assert!(
            checked.report().product(index).is_some(),
            "{:?}",
            checked.report().findings
        );
        take_workflow_admissions();
        let protocol = BenchProtocol::new(&checked, &workflow).unwrap();
        assert_eq!(
            take_workflow_admissions(),
            1,
            "All PCR stages share one workflow analysis frame."
        );
        let pcr = protocol
            .lab
            .stages
            .iter()
            .find(|stage| stage.step_index == index)
            .unwrap();
        assert!(pcr.title.contains("651–930"), "{}", pcr.title);
        assert!(pcr.unsupported.is_none(), "{:?}", pcr.unsupported);
        assert!(!pcr.program.is_empty());
        let revision = workflow.fingerprint().unwrap();
        for format in [
            workflow_protocol::Format::Html,
            workflow_protocol::Format::Pdf,
        ] {
            let artifact = workflow_protocol::export(&workflow, format, &revision).unwrap();
            if format == workflow_protocol::Format::Html {
                let html = String::from_utf8(artifact.bytes).unwrap();
                assert!(html.contains("651–930"));
                assert!(html.contains("PCR of Vector A"));
            } else {
                assert!(artifact.bytes.starts_with(b"%PDF-"));
            }
        }
        let mut changed_plan = plan.clone();
        if let Operation::Pcr {
            binding: Some(binding),
            ..
        } = &mut changed_plan.steps[index]
        {
            binding.start += 1;
        }
        let refused = engine::verify(&changed_plan, &target);
        assert!(
            refused.product(index).is_none(),
            "A coordinate declaration cannot bypass native primer/copy-boundary verification."
        );
        let mut refreshed = workflow.clone();
        refreshed.components[2].start += 1;
        refreshed.refresh_builder().unwrap();
        assert!(
            refreshed
                .plan
                .steps
                .iter()
                .filter_map(Operation::pcr_binding)
                .any(
                    |binding| binding.component.as_deref() == Some("component-3")
                        && binding.start == 651
                )
        );
        let mut obsolete = request;
        obsolete.workflow = refreshed;
        assert!(report.validate_for(&obsolete).is_err());
    }
    #[test]
    fn declared_bottom_template_keeps_its_component_coordinate_frame_in_protocols() {
        let source = repeated_source_workflow().plan.inputs[0].molecule.clone();
        let mut workflow = Workflow::new("Reverse component".into());
        workflow
            .capture(
                &source,
                "reverse".into(),
                "reverse-event".into(),
                Some((100, 320)),
                true,
            )
            .unwrap();
        workflow.place_component("component-1").unwrap();
        let builder = workflow.builder.as_mut().unwrap();
        builder.circular = false;
        builder.method = Some(super::super::BuilderMethod::Overlap(
            super::super::overlap::Settings::new(
                crate::cloning::overlap::profiles::OverlapMethod::HiFi,
                20,
            ),
        ));
        workflow.refresh_builder().unwrap();
        assert!(workflow.plan.steps.iter().any(|operation| matches!(
            operation,
            Operation::Pcr {
                template: Source::Step(_),
                template_strand: crate::chemistry::Strand::Bottom,
                binding: Some(_),
                ..
            }
        )));
        let revision = workflow.fingerprint().unwrap();
        let artifact = crate::output::workflow_protocol::export(
            &workflow,
            crate::output::workflow_protocol::Format::Html,
            &revision,
        )
        .unwrap();
        let html = String::from_utf8(artifact.bytes).unwrap();
        assert!(html.contains("101–320"));
        assert!(!html.contains("another template sequence"));
        let (plan, target) = workflow.request().unwrap();
        let target = target.unwrap();
        let checked = crate::verification::output::CheckedProtocol::new(&plan, &target);
        let protocol =
            crate::output::bench_protocol::BenchProtocol::new(&checked, &workflow).unwrap();
        let stage = protocol
            .lab
            .stages
            .iter()
            .find(|stage| stage.title.starts_with("PCR of"))
            .unwrap();
        assert!(stage.unsupported.is_none(), "{:?}", stage.unsupported);
        assert!(!stage.program.is_empty());
    }
    #[test]
    fn declared_interval_does_not_disambiguate_multiple_native_pcr_products() {
        let source = Molecule::dna(
            "Repeated template",
            &"AAAACCCCGGGGTTTT".repeat(3),
            Topology::Linear,
        )
        .unwrap();
        let mut workflow = Workflow::new("Ambiguous PCR".into());
        workflow
            .capture(&source, "repeat".into(), "repeat-event".into(), None, false)
            .unwrap();
        workflow.builder.as_mut().unwrap().enabled = false;
        workflow.plan.target_revision = source.revision();
        workflow.plan.steps = vec![Operation::Pcr {
            template: Source::Input("component-1".into()),
            binding: Some(PcrBinding {
                component: None,
                start: 0,
                end: 16,
            }),
            forward: crate::sequence::analysis::Primer::new("F", "AAAACCCC", "").unwrap(),
            reverse: crate::sequence::analysis::Primer::new("R", "AAAACCCC", "").unwrap(),
            template_strand: crate::chemistry::Strand::Top,
            parental_template_treatment: None,
        }];
        let report = crate::verification::engine::verify(&workflow.plan, &source);
        assert!(report.product(0).is_none());
        assert!(
            report.findings.iter().any(|finding| finding.rule
                == crate::verification::checks::RuleId::PcrSelection
                && finding.message.contains("require disambiguation")),
            "{:?}",
            report.findings
        );
    }
    #[test]
    fn shared_workflow_admission_keeps_the_complete_analysis_json_limit() {
        let request = composite();
        let mut frame = Frame::new(&request.workflow).unwrap();
        let analysis = request.analysis();
        let arguments =
            crate::encoding::bounded_json::size(&analysis.arguments(), MAX_ANALYSIS_JSON_BYTES)
                .unwrap();
        let whole = serde_json::to_vec(&analysis).unwrap().len();
        assert_eq!(
            frame.workflow_json_bytes + arguments + b"\"workflow\":,".len(),
            whole
        );
        // Exercise the enclosing edge without allocating another 16 MiB copy:
        // exactly enough frame space for these actual serialized arguments.
        frame.workflow_json_bytes = MAX_ANALYSIS_JSON_BYTES - arguments - b"\"workflow\":,".len();
        assert!(frame.admit(request.analysis()).is_ok());
        let mut forward = request.forward.clone();
        forward.name.push('X');
        let mut grown = request.analysis();
        grown.forward = &forward;
        assert!(frame.admit(grown).is_err());
    }
    #[test]
    fn both_primers_use_the_actual_composite_template_once_not_a_guessed_input() {
        let request = composite();
        for input in &request.workflow.plan.inputs {
            assert!(
                primers::find_binding_sites(
                    &input.molecule,
                    &crate::sequence::analysis::Primer::new(
                        request.forward.name.clone(),
                        request.forward.sequence.as_str(),
                        ""
                    )
                    .unwrap(),
                    &request.binding_options
                )
                .unwrap()
                .hits
                .is_empty()
            );
        }
        let report = request.execute().unwrap();
        assert!(
            report.primers[0]
                .bindings
                .hits
                .iter()
                .any(|hit| hit.start == 4 && !hit.reverse)
        );
        assert!(
            report
                .primers
                .iter()
                .all(|primer| primer.bindings.source_revision == report.source_revision)
        );
        let mut changed = request;
        changed.conditions.total_strand_molar *= 2.;
        assert!(report.validate_for(&changed).is_err());
    }
    #[test]
    fn fresh_export_template_analysis_preserves_wire_identity_and_metrics() {
        let request = composite();
        assert_eq!(
            serde_json::to_vec(&request).unwrap(),
            serde_json::to_vec(&request.analysis()).unwrap()
        );
        let checked =
            super::super::native_sources::PrefixReplay::new(&request.workflow, 1).unwrap();
        let borrowed = Frame::new(&request.workflow)
            .unwrap()
            .analyze_template(
                &request.source,
                &request.binding,
                &request.forward,
                &request.reverse,
                checked.reference(&request.source).unwrap(),
                &request.binding_options,
            )
            .unwrap();
        let standalone = request.execute().unwrap();
        assert_eq!(
            serde_json::to_value(&borrowed).unwrap(),
            serde_json::to_value(&standalone).unwrap()
        );
    }
    #[test]
    fn pair_heterodimer_uses_two_distinct_ordered_oligos() {
        let mut request = composite();
        request.source = Source::Input("component-1".into());
        let input = &mut request.workflow.plan.inputs[0];
        input.molecule =
            Molecule::dna("Pair template", "AAAAAAAAAAAACCCC", Topology::Linear).unwrap();
        input.revision = input.molecule.revision();
        request.forward = OrderedPrimer::new("F", "AAAAAAAAAAAA").unwrap();
        request.reverse = OrderedPrimer::new("R", "TTTTTTTTTTTT").unwrap();
        let report = request.execute().unwrap();
        assert_eq!(report.heterodimer.max_run, 12);
        assert_eq!(report.primers[0].analysis.homodimer.max_run, 0);
        assert_eq!(report.primers[1].analysis.homodimer.max_run, 0);
    }
    #[test]
    fn mismatched_template_alignment_does_not_report_perfect_duplex_tm() {
        let mut request = composite();
        request.source = Source::Input("component-1".into());
        let dna = "GCTAGACCTGATCGTACGATCCTAGGATCGTTCAGACGTAT";
        let input = &mut request.workflow.plan.inputs[0];
        input.molecule = Molecule::dna("Mismatch template", dna, Topology::Linear).unwrap();
        input.revision = input.molecule.revision();
        let mut forward = dna[..20].as_bytes().to_vec();
        forward[5] = if forward[5] == b'A' { b'C' } else { b'A' };
        request.forward =
            OrderedPrimer::new("Mutagenic_fwd", std::str::from_utf8(&forward).unwrap()).unwrap();
        let reverse = collagene_model::Sequence::dna(&dna[20..40])
            .unwrap()
            .reverse_complement()
            .unwrap();
        request.reverse = OrderedPrimer::new("Mutagenic_rev", reverse.as_str()).unwrap();
        request.binding_options.max_mismatches = 1;
        request.binding_options.min_three_prime_exact = 4;
        let report = request.execute().unwrap();
        assert_eq!(report.primers[0].analysis.annealing.len(), 20);
        assert!(report.primers[0].analysis.tm.is_none());
        assert!(
            report.primers[0]
                .analysis
                .tm_unavailable
                .as_ref()
                .unwrap()
                .contains("mismatches")
        );
        assert!(report.primers[1].analysis.tm.is_some());
    }
}
