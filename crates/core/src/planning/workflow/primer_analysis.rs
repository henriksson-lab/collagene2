//! Explicit primer pairs analyzed against one current input or reconstructed step.
//! Reference binding and Tm never establish physical material or PCR success.
use super::{Workflow, preparation::OrderedPrimer};
use crate::{
    cloning::pcr::primers::{self, BindingOptions, ComplementarityReport, ThermoConditions},
    planning::plan::Source,
    protocol::schema::PrimerEvidence,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    pub workflow: Workflow,
    pub source: Source,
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
        self.revision()?;
        let end = match self.source {
            Source::Input(_) => 0,
            Source::Step(index) => index + 1,
        };
        let prefix = super::native_sources::PrefixReplay::new(&self.workflow, end)?;
        let report = self.analysis().analyze(prefix.reference(&self.source)?)?;
        report.validate_for(self)?;
        Ok(report)
    }
}
/// Borrow actual products from one fresh native export evaluation. No saved
/// report, decoded template or historical verification can reach this caller.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn analyze_template(
    workflow: &Workflow,
    source: &Source,
    forward: &OrderedPrimer,
    reverse: &OrderedPrimer,
    template: &collagene_model::Molecule,
    binding_options: &BindingOptions,
) -> Result<Report, String> {
    Analysis {
        workflow,
        source,
        forward,
        reverse,
        conditions: &workflow.lab_settings.primer_conditions,
        binding_options,
    }
    .analyze(template)
}
impl Analysis<'_> {
    pub fn revision(&self) -> Result<String, String> {
        self.workflow.validate_structure()?;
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
        crate::encoding::bounded_json::preflight(self, 16 << 20)
            .and_then(|()| {
                crate::encoding::bounded_json::hash(&("workflow-primer-analysis-2", self))
            })
            .map_err(|e| e.to_string())
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn bound_primers(
        &self,
        template: &collagene_model::Molecule,
    ) -> Result<[(crate::sequence::analysis::Primer, bool); 2], String> {
        let component = match self.source {
            Source::Input(id)
                if self.binding_options.max_mismatches == 0
                    && self
                        .workflow
                        .builder
                        .as_ref()
                        .filter(|builder| builder.enabled)
                        .and_then(|builder| builder.method.as_ref())
                        .and_then(|method| method.preparations())
                        .is_some() =>
            {
                self.workflow
                    .components
                    .iter()
                    .find(|component| &component.id == id)
            }
            _ => None,
        };
        if let Some(component) = component {
            Ok([
                (
                    self.forward.bind_at(template, component.start, false)?,
                    false,
                ),
                (self.reverse.bind_at(template, component.end, true)?, false),
            ])
        } else {
            Ok([
                self.forward.bind(template, false, &self.binding_options)?,
                self.reverse.bind(template, true, &self.binding_options)?,
            ])
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn analyze(&self, template: &collagene_model::Molecule) -> Result<Report, String> {
        let request_fingerprint = self.revision()?;
        let inferred = self.bound_primers(template)?;
        let mut evidence = Vec::with_capacity(2);
        for (primer, mismatched) in &inferred {
            let mut analysis = primers::analyze_primer(primer, &self.conditions)
                .map_err(|error| error.to_string())?;
            if *mismatched {
                analysis.tm = None;
                analysis.tm_unavailable =
                    Some("The template alignment contains mismatches or ambiguous pairing.".into());
            }
            evidence.push(PrimerEvidence {
                analysis,
                bindings: primers::find_binding_sites(template, primer, &self.binding_options)
                    .map_err(|error| error.to_string())?,
            });
        }
        let report = Report {
            request_fingerprint,
            source_revision: template.revision(),
            conditions: self.conditions.clone(),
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
            workflow,
            source: Source::Step(0),
            forward: OrderedPrimer::new("Junction", "CCCCGGGGTTTTACGT").unwrap(),
            reverse: OrderedPrimer::new("Reverse", "TGCTACGT").unwrap(),
            conditions: Default::default(),
            binding_options: Default::default(),
        }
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
        let borrowed = analyze_template(
            &request.workflow,
            &request.source,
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
