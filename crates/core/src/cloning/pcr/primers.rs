//! Primer analysis, reference binding and constrained pair design.
//! Thermodynamic conditions and structure profiles retain explicit scientific scope.
use crate::sequence::analysis::{self, Primer};
use collagene_model::{Alphabet, Error, Location, Molecule, Sequence, Topology};
use serde::{Deserialize, Serialize};
pub mod design;
pub mod thermodynamics;
use thermodynamics::{Applicability, Correction, SaltModel};

pub const MAX_OLIGO: usize = 200;
pub const TM_MODEL: &str = "SantaLucia1998 perfect DNA duplex; sodium entropy correction";
const MAX_BINDING_WORK: usize = 200_000_000;

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct ThermoConditions {
    pub model: SaltModel,
    /// Sum of both strands for the equal-concentration perfect-duplex model.
    pub total_strand_molar: f64,
}
impl Default for ThermoConditions {
    fn default() -> Self {
        Self {
            model: SaltModel::SodiumEntropy1998 { sodium_molar: 0.05 },
            total_strand_molar: 500e-9,
        }
    }
}
impl ThermoConditions {
    pub fn validate(&self) -> Result<(), Error> {
        self.model.validate()?;
        if !self.total_strand_molar.is_finite()
            || !(1e-12..=1e-2).contains(&self.total_strand_molar)
        {
            return Err(Error::Unsupported(
                "Tm requires total equal-strand concentration 1 pM–10 mM".into(),
            ));
        }
        Ok(())
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GcBounds {
    pub minimum_fraction: f64,
    pub maximum_fraction: f64,
}
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct TmReport {
    pub model: String,
    pub conditions: ThermoConditions,
    pub tm_c: f64,
    pub delta_h_kcal_per_mol: f64,
    pub delta_s_cal_per_mol_kelvin_at_1m: f64,
    pub parameter_revision: String,
    pub paired_length: usize,
    pub gc_fraction: f64,
    pub correction: Correction,
    pub applicability: Applicability,
    pub self_complementary: bool,
}
impl TmReport {
    /// One shared equal-concentration solver. The caller owns the admitted
    /// parameter model, end corrections and any self-complementary symmetry term.
    pub(crate) fn from_totals(
        model: &str,
        conditions: &ThermoConditions,
        length: usize,
        gc_fraction: f64,
        h: f64,
        s: f64,
        self_complementary: bool,
    ) -> Result<Self, Error> {
        conditions.validate()?;
        if !(2..=MAX_OLIGO).contains(&length) || !h.is_finite() || !s.is_finite() {
            return Err(Error::Unsupported(
                "bounded finite duplex thermodynamic totals required".into(),
            ));
        }
        if !gc_fraction.is_finite() || !(0.0..=1.0).contains(&gc_fraction) {
            return Err(Error::Unsupported("finite GC fraction required".into()));
        }
        let concentration =
            conditions.total_strand_molar / if self_complementary { 1.0 } else { 4.0 };
        let reference_tm_kelvin = h * 1000.0 / (s + 1.987 * concentration.ln());
        if !reference_tm_kelvin.is_finite() || reference_tm_kelvin <= 0.0 {
            return Err(Error::Unsupported(
                "undefined positive reference temperature".into(),
            ));
        }
        let (correction, applicability, tm_kelvin) = match &conditions.model {
            SaltModel::SodiumEntropy1998 { sodium_molar } => {
                let corrected_s = s + 0.368 * (length - 1) as f64 * sodium_molar.ln();
                (
                    Correction::SodiumEntropy {
                        corrected_delta_s_cal_per_mol_kelvin: corrected_s,
                    },
                    Applicability::SodiumModel,
                    h * 1000.0 / (corrected_s + 1.987 * concentration.ln()),
                )
            }
            SaltModel::Owczarzy2008 { .. } => thermodynamics::reciprocal_correction(
                &conditions.model,
                length,
                gc_fraction,
                reference_tm_kelvin,
                self_complementary,
            )?,
        };
        if !tm_kelvin.is_finite() || tm_kelvin <= 0.0 {
            return Err(Error::Unsupported(
                "Tm is undefined under these conditions".into(),
            ));
        }

        Ok(TmReport {
            model: model.into(),
            conditions: conditions.clone(),
            tm_c: tm_kelvin - 273.15,
            delta_h_kcal_per_mol: h,
            delta_s_cal_per_mol_kelvin_at_1m: s,
            parameter_revision: thermodynamics::parameter_revision(),
            paired_length: length,
            gc_fraction,
            correction,
            applicability,
            self_complementary,
        })
    }

    /// Shape/model/condition admission only, not proof that a supplied sequence was measured.
    pub fn validate_for_conditions(&self, conditions: &ThermoConditions) -> Result<(), Error> {
        conditions.validate()?;
        let expected = Self::from_totals(
            conditions.model.label(),
            conditions,
            self.paired_length,
            self.gc_fraction,
            self.delta_h_kcal_per_mol,
            self.delta_s_cal_per_mol_kelvin_at_1m,
            self.self_complementary,
        )?;
        if *self != expected {
            return Err(Error::Unsupported(
                "Tm parameter/model/condition or correction evidence differs".into(),
            ));
        }

        Ok(())
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ComplementaryRun {
    /// Both intervals use each oligo's own 5′→3′ coordinates. Pairing is antiparallel.
    pub a_start: usize,
    pub a_end: usize,
    pub b_start: usize,
    pub b_end: usize,
    pub length: usize,
    pub certain: bool,
    pub a_three_prime: bool,
    pub b_three_prime: bool,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ComplementarityReport {
    pub max_run: usize,
    /// Longest contiguous run involving at least one physical 3′ terminus.
    pub max_three_prime_run: usize,
    pub strongest: Option<ComplementaryRun>,
    pub warnings: Vec<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerAnalysis {
    pub name: String,
    pub annealing: String,
    pub tail: String,
    pub ordered_sequence: String,
    pub annealing_gc: GcBounds,
    pub ordered_gc: GcBounds,
    pub tm: Option<TmReport>,
    pub tm_unavailable: Option<String>,
    pub homopolymer_run: usize,
    pub hairpin: ComplementarityReport,
    pub homodimer: ComplementarityReport,
    pub warnings: Vec<String>,
}
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
pub struct BindingOptions {
    pub max_mismatches: usize,
    pub min_three_prime_exact: usize,
    pub max_hits: usize,
    pub max_work: usize,
}
impl Default for BindingOptions {
    fn default() -> Self {
        Self {
            max_mismatches: 0,
            min_three_prime_exact: 0,
            max_hits: 1000,
            max_work: 20_000_000,
        }
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BindingHit {
    pub start: usize,
    pub length: usize,
    pub reverse: bool,
    pub crosses_origin: bool,
    pub certain: bool,
    /// Disjoint and compatible-ambiguous bases, in the primer annealing domain's own 5′→3′ coordinates.
    pub mismatches: Vec<usize>,
    pub ambiguous_positions: Vec<usize>,
    pub three_prime_exact: usize,
    pub location: Location,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BindingReport {
    pub source_revision: String,
    pub primer_name: String,
    pub annealing: String,
    pub options: BindingOptions,
    pub hits: Vec<BindingHit>,
    pub truncated: bool,
    pub placements_examined: usize,
    pub warnings: Vec<String>,
}

fn checked_primer(primer: &Primer) -> Result<Primer, Error> {
    if primer.name.len() > 1024
        || primer.annealing.len() > MAX_OLIGO
        || primer.tail.len() > MAX_OLIGO
        || primer.annealing.len().saturating_add(primer.tail.len()) > MAX_OLIGO
    {
        return Err(Error::TooLarge);
    }
    if primer.annealing.alphabet() != Alphabet::Dna {
        return Err(Error::Unsupported(
            "oligo tools require DNA annealing domains".into(),
        ));
    }
    Primer::new(&primer.name, primer.annealing.as_str(), &primer.tail)
}
fn gc(text: &str) -> GcBounds {
    let (mut minimum, mut maximum) = (0usize, 0usize);
    for b in text.bytes() {
        let mask = analysis::base_mask(b);
        minimum += usize::from(mask & !6 == 0);
        maximum += usize::from(mask & 6 != 0);
    }
    GcBounds {
        minimum_fraction: minimum as f64 / text.len() as f64,
        maximum_fraction: maximum as f64 / text.len() as f64,
    }
}
fn concrete(text: &str) -> bool {
    text.bytes()
        .all(|b| analysis::base_mask(b).count_ones() == 1)
}
fn complement_mask(mask: u8) -> u8 {
    ((mask & 1) << 3) | ((mask & 2) << 1) | ((mask & 4) >> 1) | ((mask & 8) >> 3)
}
fn homopolymer(text: &str) -> usize {
    let (mut best, mut current, mut last) = (0, 0, 0);
    for b in text.bytes() {
        if b == last && analysis::base_mask(b).count_ones() == 1 {
            current += 1;
        } else {
            current = usize::from(analysis::base_mask(b).count_ones() == 1);
        }
        best = best.max(current);
        last = b;
    }
    best
}
impl ThermoConditions {
    /// Equal-concentration perfect DNA-duplex model; not an annealing recommendation.
    pub fn perfect_duplex_tm(&self, text: &str) -> Result<TmReport, Error> {
        let conditions = self;
        if text.len() > MAX_OLIGO {
            return Err(Error::TooLarge);
        }
        conditions.validate()?;
        if text.len() < 2 || !text.bytes().all(|base| b"ACGT".contains(&base)) {
            return Err(Error::Unsupported(
                "perfect-duplex Tm requires at least two unambiguous DNA bases".into(),
            ));
        }
        // Factual values from SantaLucia1998 Table2, not copied from software.
        let (mut h, mut s) = (0., 0.);
        for end in [text.as_bytes()[0], text.as_bytes()[text.len() - 1]] {
            let (eh, es) = if end == b'A' || end == b'T' {
                (2.3, 4.1)
            } else {
                (0.1, -2.8)
            };
            h += eh;
            s += es;
        }
        for pair in text.as_bytes().windows(2) {
            let (ph, ps) =
                thermodynamics::canonical::Profile::SantaLucia1998.enthalpy_entropy(pair)?;
            h += ph;
            s += ps;
        }
        let self_complementary = Sequence::dna(text)?.reverse_complement()?.as_str() == text;
        if self_complementary {
            s -= 1.4;
        }
        TmReport::from_totals(
            conditions.model.label(),
            conditions,
            text.len(),
            text.bytes().filter(|b| matches!(b, b'G' | b'C')).count() as f64 / text.len() as f64,
            h,
            s,
            self_complementary,
        )
    }
}

fn screen(a: &str, b: &str, hairpin: bool) -> ComplementarityReport {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    let mut report=ComplementarityReport {max_run:0,max_three_prime_run:0,strongest:None,warnings:vec!["Ungapped contiguous complementarity screen only; no folding energy, loop/bulge/mismatch structure or polymerase extension probability is predicted.".into()]};
    for offset in -(b.len() as isize - 1)..a.len() as isize {
        let (mut run, mut certain) = (0usize, true);
        for i in 0..a.len() {
            let br = i as isize - offset;
            if br < 0 || br >= b.len() as isize {
                run = 0;
                certain = true;
                continue;
            }
            let j = b.len() - 1 - br as usize;
            let valid = !hairpin || (j > i && j - i > 3); // minimum three unpaired loop bases
            let am = analysis::base_mask(a[i]);
            let bm = complement_mask(analysis::base_mask(b[j]));
            if !valid || am & bm == 0 {
                run = 0;
                certain = true;
                continue;
            }
            run += 1;
            certain &= am.count_ones() == 1 && bm.count_ones() == 1;
            let a_start = i + 1 - run;
            let b_end = j + run;
            let a_three_prime = i + 1 == a.len();
            let b_three_prime = b_end == b.len();
            if a_three_prime || b_three_prime {
                report.max_three_prime_run = report.max_three_prime_run.max(run);
            }
            if run > report.max_run
                || run == report.max_run
                    && report
                        .strongest
                        .as_ref()
                        .is_some_and(|r| !r.certain && certain)
            {
                report.max_run = run;
                report.strongest = Some(ComplementaryRun {
                    a_start,
                    a_end: i + 1,
                    b_start: j,
                    b_end,
                    length: run,
                    certain,
                    a_three_prime,
                    b_three_prime,
                });
            }
        }
    }
    report
}
pub fn analyze_primer(
    primer: &Primer,
    conditions: &ThermoConditions,
) -> Result<PrimerAnalysis, Error> {
    conditions.validate()?;
    let primer = checked_primer(primer)?;
    let ordered = primer.ordered_sequence();
    let (tm, tm_unavailable) = match conditions.perfect_duplex_tm(primer.annealing.as_str()) {
        Ok(v) => (Some(v), None),
        Err(e) => (None, Some(e.to_string())),
    };
    let mut warnings = vec![
        "Tm describes an equal-concentration perfect DNA duplex of the annealing domain; it is not a recommended PCR annealing temperature. Salt effects follow only the explicitly selected model; mismatches, modifications, additives and folding thermodynamics are not established.".into(),
        "Secondary-structure screens include the ordered 5′ tail; the initial template-binding Tm excludes it.".into(),
    ];
    if let Some(value) = &tm {
        warnings.push(value.applicability.label().into());
        if matches!(conditions.model, SaltModel::Owczarzy2008 { .. }) {
            warnings.push("Mixed-ion correction assumes a non-self-complementary perfect duplex and declared simple buffer; estimated free Mg is conditional, not a measurement or PCR-cycle model.".into());
        }
    }
    if !concrete(&ordered) {
        warnings.push("Ambiguous bases yield GC bounds and possible complementarity; no single mixture Tm is assigned.".into());
    }
    Ok(PrimerAnalysis {
        name: primer.name.clone(),
        annealing: primer.annealing.as_str().into(),
        tail: primer.tail.clone(),
        annealing_gc: gc(primer.annealing.as_str()),
        ordered_gc: gc(&ordered),
        tm,
        tm_unavailable,
        homopolymer_run: homopolymer(&ordered),
        hairpin: screen(&ordered, &ordered, true),
        homodimer: screen(&ordered, &ordered, false),
        ordered_sequence: ordered,
        warnings,
    })
}
pub fn heterodimer(a: &Primer, b: &Primer) -> Result<ComplementarityReport, Error> {
    let (a, b) = (checked_primer(a)?, checked_primer(b)?);
    Ok(screen(&a.ordered_sequence(), &b.ordered_sequence(), false))
}
fn mapped_location(start: usize, length: usize, n: usize, reverse: bool) -> Location {
    let location = if start + length <= n {
        Location::range(start, start + length)
    } else {
        Location::Join(vec![
            Location::range(start, n),
            Location::range(0, start + length - n),
        ])
    };
    if reverse {
        Location::Complement(Box::new(location))
    } else {
        location
    }
}
pub fn find_binding_sites(
    molecule: &Molecule,
    primer: &Primer,
    options: &BindingOptions,
) -> Result<BindingReport, Error> {
    molecule.validate()?;
    let primer = checked_primer(primer)?;
    if molecule.sequence.alphabet() != Alphabet::Dna {
        return Err(Error::Unsupported(
            "primer binding requires a DNA reference".into(),
        ));
    }
    let m = primer.annealing.len();
    let n = molecule.sequence.len();
    if options.max_mismatches > m
        || options.min_three_prime_exact > m
        || options.max_hits == 0
        || options.max_hits > 10_000
        || options.max_work == 0
        || options.max_work > MAX_BINDING_WORK
    {
        return Err(Error::Unsupported(
            "invalid binding mismatch/3′/hit/work limits".into(),
        ));
    }
    let mut report = BindingReport {
        source_revision: molecule.revision(),
        primer_name: primer.name.clone(),
        annealing: primer.annealing.as_str().into(),
        options: options.clone(),
        hits: vec![],
        truncated: false,
        placements_examined: 0,
        warnings: vec![
            "Reference-sequence compatibility only: mismatch counts do not predict amplification, specificity outside this document, or experimental success. Tails are excluded from initial binding.".into(),
        ],
    };
    if m > n {
        return Ok(report);
    }
    let limit = if molecule.topology == Topology::Circular {
        n
    } else {
        n - m + 1
    };
    let reverse = primer.annealing.reverse_complement()?;
    let mut work = 0usize;
    'orientations: for (query, is_reverse) in
        [(primer.annealing.as_str(), false), (reverse.as_str(), true)]
    {
        for start in 0..limit {
            if work
                .checked_add(m)
                .is_none_or(|next| next > options.max_work)
            {
                report.truncated = true;
                break 'orientations;
            }
            work += m;
            report.placements_examined += 1;
            let (mut mismatches, mut ambiguous) = (Vec::new(), Vec::new());
            let mut exact = vec![false; m];
            for (j, q) in query.bytes().enumerate() {
                let a = analysis::base_mask(molecule.sequence.as_str().as_bytes()[(start + j) % n]);
                let b = analysis::base_mask(q);
                let p = if is_reverse { m - 1 - j } else { j };
                if a & b == 0 {
                    mismatches.push(p);
                } else if a.count_ones() != 1 || b.count_ones() != 1 {
                    ambiguous.push(p);
                } else {
                    exact[p] = true;
                }
            }
            let three_prime_exact = exact.iter().rev().take_while(|v| **v).count();
            if mismatches.len() > options.max_mismatches
                || three_prime_exact < options.min_three_prime_exact
            {
                continue;
            }
            if report.hits.len() == options.max_hits {
                report.truncated = true;
                break 'orientations;
            }
            mismatches.sort_unstable();
            ambiguous.sort_unstable();
            report.hits.push(BindingHit {
                start,
                length: m,
                reverse: is_reverse,
                crosses_origin: start + m > n,
                certain: mismatches.is_empty() && ambiguous.is_empty(),
                mismatches,
                ambiguous_positions: ambiguous,
                three_prime_exact,
                location: mapped_location(start, m, n, is_reverse),
            });
        }
    }
    report.hits.sort_by_key(|h| (h.start, h.reverse));
    if report.truncated {
        report.warnings.push("Binding enumeration was truncated by the work/hit budget; absence of additional sites is not established.".into());
    }
    Ok(report)
}
