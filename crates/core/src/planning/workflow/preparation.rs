//! One explicit per-component source preparation recipe shared by cloning methods.
use crate::{
    chemistry::{EndRepairMethod, EndTreatment},
    cloning::ligation::tailing::TailingBase,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PrimerPair {
    pub forward: OrderedPrimer,
    pub reverse: OrderedPrimer,
}
/// A user-authored oligo. Template pairing is inferred natively, never declared
/// by dividing this sequence into editable annealing and tail fields.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct OrderedPrimer {
    pub name: String,
    /// Normalized authoring DNA; empty and short drafts are valid document
    /// state, while native binding requires a complete annealing sequence.
    pub sequence: String,
}
impl OrderedPrimer {
    pub fn new(name: impl Into<String>, sequence: &str) -> Result<Self, String> {
        if sequence.len() > crate::cloning::pcr::primers::MAX_OLIGO * 2 {
            return Err("Use at most 200 DNA bases per primer.".into());
        }
        let sequence = if sequence.bytes().all(|base| base.is_ascii_whitespace()) {
            String::new()
        } else {
            collagene_model::Sequence::dna(sequence)
                .map_err(|error| error.to_string())?
                .as_str()
                .to_owned()
        };
        let primer = Self {
            name: name.into(),
            sequence,
        };
        primer.validate()?;
        Ok(primer)
    }
    pub fn from_primer(primer: &crate::sequence::analysis::Primer) -> Result<Self, String> {
        Self::new(primer.name.clone(), &primer.ordered_sequence())
    }
    pub fn validate(&self) -> Result<(), String> {
        if self.name.len() > 256
            || self.name.chars().any(char::is_control)
            || self.sequence.len() > crate::cloning::pcr::primers::MAX_OLIGO
            || !self
                .sequence
                .bytes()
                .all(|base| b"ACGTRYSWKMBDHVN".contains(&base))
        {
            return Err(
                "Use at most 200 DNA bases per primer and a name of at most 256 characters.".into(),
            );
        }
        Ok(())
    }
    /// Actual template duplex for thermodynamics, including any matching 5′
    /// bases upstream of the selected component boundary.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn bind_at(
        &self,
        template: &collagene_model::Molecule,
        boundary: usize,
        reverse: bool,
    ) -> Result<crate::sequence::analysis::Primer, String> {
        self.infer_at(template, boundary, reverse, true)
    }
    /// The captured interval owns the template-copy segment of PCR synthesis.
    /// Matching 5′ oligo bases outside it still belong to the supplied primer,
    /// while bind_at includes their pairing in the thermodynamic duplex. This
    /// preserves the exact-PCR simulator's existing overlap/multiturn limits.
    #[cfg(not(target_arch = "wasm32"))]
    fn synthesis_at(
        &self,
        template: &collagene_model::Molecule,
        boundary: usize,
        reverse: bool,
    ) -> Result<crate::sequence::analysis::Primer, String> {
        self.infer_at(template, boundary, reverse, false)
    }
    #[cfg(not(target_arch = "wasm32"))]
    fn infer_at(
        &self,
        template: &collagene_model::Molecule,
        boundary: usize,
        reverse: bool,
        extend: bool,
    ) -> Result<crate::sequence::analysis::Primer, String> {
        self.validate()?;
        if self.sequence.len() < 8 {
            return Err("Enter at least 8 bases per primer.".into());
        }
        template.validate().map_err(|error| error.to_string())?;
        let reference = if reverse {
            template
                .sequence
                .reverse_complement()
                .map_err(|error| error.to_string())?
        } else {
            template.sequence.clone()
        };
        let n = reference.len();
        if n == 0 {
            return Err("The PCR template is empty.".into());
        }
        let circular = template.topology == collagene_model::Topology::Circular;
        if !circular && (boundary > n || !reverse && boundary == n || reverse && boundary == 0) {
            return Err("Primer boundary is outside its template.".into());
        }
        let anchor = if reverse {
            (n - boundary % n) % n
        } else {
            boundary % n
        };
        let ordered = self.sequence.as_str().as_bytes();
        let bases = reference.as_str().as_bytes();
        for cut in 0..=ordered.len() - 8 {
            let length = ordered.len() - cut;
            if length > n || !circular && anchor + length > n {
                continue;
            }
            if !(0..length).all(|offset| ordered[cut + offset] == bases[(anchor + offset) % n]) {
                continue;
            }
            let mut first = cut;
            let mut paired = length;
            while extend && first > 0 && paired < n && (circular || cut - first < anchor) {
                let offset = cut - first + 1;
                let position = (anchor + n - offset) % n;
                if ordered[first - 1] != bases[position] {
                    break;
                }
                first -= 1;
                paired += 1;
            }
            return crate::sequence::analysis::Primer::new(
                self.name.clone(),
                &self.sequence.as_str()[first..],
                &self.sequence.as_str()[..first],
            )
            .map_err(|error| error.to_string());
        }
        Err(format!(
            "{} does not bind the selected component boundary.",
            self.name
        ))
    }
    /// Generic/generated PCRs without an independently selected component edge
    /// use the existing bounded suffix alignment owner. Equally good loci are
    /// rejected, rather than choosing an arbitrary occurrence.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn bind(
        &self,
        template: &collagene_model::Molecule,
        reverse: bool,
        options: &crate::cloning::pcr::primers::BindingOptions,
    ) -> Result<(crate::sequence::analysis::Primer, bool), String> {
        use collagene_oligo_binding as binding;
        self.validate()?;
        if self.sequence.len() < 8 {
            return Err("Enter at least 8 bases per primer.".into());
        }
        let collection = binding::Collection {
            oligos: vec![binding::Oligo {
                id: "primer".into(),
                name: if self.name.trim().is_empty() {
                    "Primer".into()
                } else {
                    self.name.clone()
                },
                ordered: collagene_model::Sequence::dna(&self.sequence)
                    .map_err(|error| error.to_string())?,
                declared_tail_length: 0,
            }],
        };
        let policy = binding::Options {
            minimum_annealing_length: 8,
            maximum_extra_unpaired: self.sequence.len() - 8,
            maximum_mismatches: options.max_mismatches,
            minimum_three_prime_pairing: options.min_three_prime_exact,
            match_score: 2,
            mismatch_score: -3,
            minimum_score: 0,
        };
        let mut budget = binding::Budget::new(binding::BudgetLimits {
            work: options.max_work as u64,
            hits: options.max_hits,
            output_charge: 4 << 20,
        })
        .map_err(|error| error.to_string())?;
        let report = binding::search(
            &template.sequence,
            template.topology,
            &collection,
            &policy,
            &mut budget,
        )
        .map_err(|error| error.to_string())?;
        if !report.complete {
            return Err("Primer binding search reached its limit.".into());
        }
        let direction = if reverse {
            binding::Orientation::Reverse
        } else {
            binding::Orientation::Forward
        };
        let score = report
            .hits
            .iter()
            .filter(|hit| hit.orientation == direction)
            .map(|hit| hit.maximum_score)
            .max()
            .ok_or_else(|| format!("{} has no matching template site.", self.name))?;
        let mut best = report
            .hits
            .iter()
            .filter(|hit| hit.orientation == direction && hit.maximum_score == score);
        let hit = best.next().expect("maximum comes from a retained hit");
        if best.next().is_some() {
            return Err(format!(
                "{} matches multiple template sites; select a component interval.",
                self.name
            ));
        }
        let first = hit.annealing_start;
        let mismatched = hit
            .columns
            .iter()
            .any(|column| column.pairing != binding::Pairing::Certain);
        let primer = crate::sequence::analysis::Primer::new(
            self.name.clone(),
            &self.sequence.as_str()[first..],
            &self.sequence.as_str()[..first],
        )
        .map_err(|error| error.to_string())?;
        Ok((primer, mismatched))
    }
}
/// Acquisition is documentary: a supplier name never establishes chemistry.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Acquisition {
    Supplied,
    DesignedSynthesis { supplier: Option<String> },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PrimerTails {
    /// Both tails use the original top-reference orientation. The reverse primer
    /// receives the reverse complement of `suffix`.
    pub prefix: String,
    pub suffix: String,
}
impl PrimerTails {
    pub fn validate(&self) -> Result<(), String> {
        for bases in [&self.prefix, &self.suffix] {
            if bases.len() > 100
                || (!bases.is_empty()
                    && collagene_model::Sequence::dna(bases)
                        .map_err(|error| error.to_string())?
                        .as_str()
                        != bases)
            {
                return Err("Use at most 100 normalized DNA bases per primer tail.".into());
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub enum Preparation {
    /// An actual catalog fragment, optionally obtained from a tail-bearing PCR.
    /// Without PCR, a forward placement captures the repaired top-strand source
    /// interval; a reverse placement captures the bottom-strand projection into
    /// the original top-reference frame. Start is canonical, end may exceed the
    /// source length only for a wrapped interval on circular DNA.
    Digest {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        generation: Option<crate::chemistry::tracked_duplex::GenerationAssumptions>,
        /// Exact catalog enzyme IDs; aliases and formulations are not enzymes.
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 64>")]
        enzymes: Vec<String>,
        fragment_index: usize,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        conditions: Option<crate::cloning::restriction::conditions::ReactionConditions>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        pcr: Option<PrimerTails>,
        /// Declared retained cloning-site DNA in the placed strand's 5′→3′
        /// frame. Selecting a source preparation may declare these bases; the
        /// final ligation product never supplies or changes this declaration.
        #[serde(deserialize_with = "crate::encoding::required_option")]
        product_flanks: Option<PrimerTails>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        repair: Option<EndRepairMethod>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        tail: Option<TailingBase>,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        end_treatment: Option<EndTreatment>,
    },
    /// An exact blunt PCR product; A/T tails and phosphorylation are separate,
    /// explicit operations. Imported DNA never supplies these end assumptions.
    Pcr {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        tail: Option<TailingBase>,
        phosphorylate: bool,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        primers: Option<PrimerPair>,
    },
    Anneal {
        bottom: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        candidate_index: Option<usize>,
        options: crate::chemistry::AnnealOptions,
        phosphorylate: bool,
    },
    Supplied {
        input: String,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        generation: Option<crate::chemistry::tracked_duplex::GenerationAssumptions>,
        acquisition: Acquisition,
        left: crate::chemistry::Terminus,
        right: crate::chemistry::Terminus,
    },
}
impl Preparation {
    pub fn annealing_settings(&self, top: &str) -> Option<super::annealing::Settings> {
        match self {
            Self::Anneal {
                bottom,
                candidate_index,
                options,
                ..
            } => Some(super::annealing::Settings {
                top: top.into(),
                bottom: bottom.clone(),
                candidate_index: *candidate_index,
                options: options.clone(),
            }),
            _ => None,
        }
    }
    pub fn validate(&self) -> Result<(), String> {
        match self {
            Self::Pcr {
                primers: Some(pair),
                ..
            } => {
                pair.validate()?;
            }
            Self::Supplied {
                input,
                acquisition,
                generation,
                ..
            } => {
                if let Some(generation) = generation {
                    generation.validate().map_err(|error| error.to_string())?;
                }
                if input.is_empty() || input.len() > 256 {
                    return Err("Choose the complete supplied fragment.".into());
                }
                if let Acquisition::DesignedSynthesis {
                    supplier: Some(supplier),
                } = acquisition
                {
                    if supplier.len() > 256 || supplier.chars().any(char::is_control) {
                        return Err("Invalid synthesis supplier.".into());
                    }
                }
            }
            _ => (),
        }
        if let Some(settings) = self.annealing_settings("") {
            settings.validate()?;
        }
        if let Self::Digest {
            generation,
            enzymes,
            fragment_index,
            conditions,
            pcr,
            product_flanks,
            ..
        } = self
        {
            if let Some(generation) = generation {
                generation.validate().map_err(|error| error.to_string())?;
                if pcr.is_some() {
                    return Err(
                        "PCR products use their newly synthesized modification state.".into(),
                    );
                }
            }
            // An empty selection is an unresolved draft, not an arbitrary first
            // enzyme/fragment. Native generation requires an actual selection.
            if enzymes.len() > 64 || *fragment_index > 100_000 {
                return Err("Choose at most 64 enzymes and an actual digest fragment.".into());
            }
            let mut ids = std::collections::BTreeSet::new();
            for id in enzymes {
                if id.is_empty()
                    || id.len() > 96
                    || id.chars().any(char::is_control)
                    || !ids.insert(id)
                {
                    return Err("Choose distinct exact enzyme IDs.".into());
                }
            }
            if let Some(tails) = pcr {
                tails.validate()?;
            }
            if let Some(flanks) = product_flanks {
                flanks.validate()?;
            }
            if let Some(conditions) = conditions {
                crate::encoding::bounded_json::preflight(
                    conditions,
                    crate::cloning::restriction::conditions::MAX_OPTIONS_BYTES,
                )
                .map_err(|error| error.to_string())?;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ComponentPreparation {
    pub component: String,
    pub preparation: Preparation,
}

impl PrimerPair {
    pub fn validate(&self) -> Result<(), String> {
        self.forward.validate()?;
        self.reverse.validate()
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn resolve(
        &self,
        template: &collagene_model::Molecule,
        start: usize,
        end: usize,
    ) -> Result<
        (
            crate::sequence::analysis::Primer,
            crate::sequence::analysis::Primer,
        ),
        String,
    > {
        self.validate()?;
        Ok((
            self.forward.synthesis_at(template, start, false)?,
            self.reverse.synthesis_at(template, end, true)?,
        ))
    }
}

impl super::Workflow {
    pub fn source_material_origin(
        &self,
        input: &str,
    ) -> Option<&crate::material::run::MaterialOrigin> {
        let input = self.source_input(input).ok()?;
        let component = self
            .components
            .iter()
            .find(|component| component.id == input)?;
        component.material_origin.as_ref().or_else(|| {
            component
                .digest_capture
                .as_ref()
                .and_then(|capture| match &capture.recipe.origin {
                    crate::material::derivation::SourceOrigin::Saved(origin) => Some(origin),
                    _ => None,
                })
        })
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod primer_tests {
    use super::*;
    use crate::{
        cloning::pcr::primers,
        sequence::analysis::{self, Primer},
    };
    use collagene_model::{Molecule, Sequence, Topology};
    const DNA: &str = "GCTAGACCTGATCGTACGATCCTAGGATCGTTCAGACGTATCAGTACGA";
    #[test]
    fn full_oligo_pairing_and_tm_are_independent_of_former_domain_split() {
        let source = Molecule::dna("Template", DNA, Topology::Linear).unwrap();
        let split = Primer::new("Insert_fwd", &DNA[8..24], &DNA[4..8]).unwrap();
        let unsplit = Primer::new("Insert_fwd", &DNA[4..24], "").unwrap();
        let a = OrderedPrimer::from_primer(&split).unwrap();
        let b = OrderedPrimer::from_primer(&unsplit).unwrap();
        assert_eq!(a, b);
        let a = a.bind_at(&source, 8, false).unwrap();
        let b = b.bind_at(&source, 8, false).unwrap();
        assert_eq!(a, b);
        assert_eq!(a.annealing.as_str(), &DNA[4..24]);
        assert!(a.tail.is_empty());
        let conditions = primers::ThermoConditions::default();
        let a = primers::analyze_primer(&a, &conditions)
            .unwrap()
            .tm
            .unwrap();
        let b = primers::analyze_primer(&b, &conditions)
            .unwrap()
            .tm
            .unwrap();
        assert_eq!(a.paired_length, 20);
        assert_eq!(a.tm_c, b.tm_c);
    }
    #[test]
    fn inferred_copy_interval_preserves_product_while_tm_includes_adjacent_matching_bases() {
        let source = Molecule::dna("Template", DNA, Topology::Linear).unwrap();
        let reverse = Sequence::dna(&DNA[24..44])
            .unwrap()
            .reverse_complement()
            .unwrap();
        let pair = PrimerPair {
            forward: OrderedPrimer::new("Custom_fwd", &DNA[4..24]).unwrap(),
            reverse: OrderedPrimer::new("Custom_rev", reverse.as_str()).unwrap(),
        };
        let (forward, reverse) = pair.resolve(&source, 8, 40).unwrap();
        assert_eq!(forward.name, "Custom_fwd");
        assert_eq!(reverse.name, "Custom_rev");
        assert_eq!(forward.ordered_sequence(), pair.forward.sequence.as_str());
        assert_eq!(reverse.ordered_sequence(), pair.reverse.sequence.as_str());
        let products = analysis::simulate_pcr(&source, &forward, &reverse).unwrap();
        assert_eq!(products.len(), 1);
        assert_eq!(products[0].sequence.as_str(), &DNA[4..44]);
        assert_eq!(forward.annealing.len(), 16);
        assert_eq!(
            pair.forward
                .bind_at(&source, 8, false)
                .unwrap()
                .annealing
                .len(),
            20
        );
        assert_eq!(
            pair.reverse
                .bind_at(&source, 40, true)
                .unwrap()
                .annealing
                .len(),
            20
        );
    }
    #[test]
    fn actual_binding_extends_across_circular_origin_and_on_reverse_strand() {
        let source = Molecule::dna("Circle", DNA, Topology::Circular).unwrap();
        let full = format!("{}{}", &DNA[DNA.len() - 4..], &DNA[..16]);
        let primer = OrderedPrimer::new("Origin_fwd", &full).unwrap();
        let bound = primer.bind_at(&source, 4, false).unwrap();
        assert_eq!(bound.annealing.as_str(), full);
        assert!(bound.tail.is_empty());
        let complement = source.sequence.reverse_complement().unwrap();
        let primer = OrderedPrimer::new("Reverse_rev", &complement.as_str()[4..24]).unwrap();
        let bound = primer.bind_at(&source, DNA.len() - 8, true).unwrap();
        assert_eq!(bound.annealing.as_str(), primer.sequence.as_str());
        assert!(bound.tail.is_empty());
    }
    #[test]
    fn equally_good_template_loci_and_invalid_bound_primer_drafts_are_rejected() {
        let source = Molecule::dna("Repeated", "ACGACCTTGACGACCTT", Topology::Linear).unwrap();
        let primer = OrderedPrimer::new("Repeated_fwd", "ACGACCTT").unwrap();
        assert!(
            primer
                .bind_at(&source, source.sequence.len(), false)
                .is_err()
        );
        assert!(primer.bind_at(&source, 0, true).is_err());
        assert!(
            primer
                .bind(&source, false, &Default::default())
                .unwrap_err()
                .contains("multiple")
        );
        let mut malformed = Primer::new("Draft", "ACGACCTT", "").unwrap();
        malformed.tail = "invalid".into();
        assert!(OrderedPrimer::from_primer(&malformed).is_err());
    }
    #[test]
    fn empty_and_short_authoring_drafts_never_enter_binding_or_synthesis() {
        let source = Molecule::dna("Template", DNA, Topology::Linear).unwrap();
        for literal in ["", "A", "ACGTACG"] {
            let draft = OrderedPrimer::new("Editing_fwd", literal).unwrap();
            draft.validate().unwrap();
            assert_eq!(draft.sequence, literal);
            assert!(
                draft
                    .bind_at(&source, 0, false)
                    .unwrap_err()
                    .contains("at least 8")
            );
            assert!(
                draft
                    .bind(&source, false, &Default::default())
                    .unwrap_err()
                    .contains("at least 8")
            );
            let pair = PrimerPair {
                forward: draft,
                reverse: OrderedPrimer::new("Reverse_rev", "ACGTACGT").unwrap(),
            };
            pair.validate().unwrap();
            assert!(
                pair.resolve(&source, 0, DNA.len())
                    .unwrap_err()
                    .contains("at least 8")
            );
        }
        assert_eq!(OrderedPrimer::new("Whitespace", "  ").unwrap().sequence, "");
        assert!(OrderedPrimer::new("Invalid", "AC?T").is_err());
        assert!(OrderedPrimer::new("Too long", &"A".repeat(201)).is_err());
    }
}
