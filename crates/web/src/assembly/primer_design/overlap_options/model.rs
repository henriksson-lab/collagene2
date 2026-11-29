use collagene_core::cloning::overlap::extension::primers::Options;
use serde::{Deserialize, Serialize};
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Form {
    pub minimum: String,
    pub maximum: String,
    pub tm: String,
    pub flank: String,
    pub max_oligo: String,
    pub pairs: String,
    pub min_paired: String,
    pub comparisons: String,
    pub candidates: String,
}
#[derive(Clone, Copy)]
pub(crate) enum Field {
    Minimum,
    Maximum,
    Tm,
    Flank,
    MaxOligo,
    Pairs,
    MinPaired,
    Comparisons,
    Candidates,
}
impl Default for Form {
    fn default() -> Self {
        let options = Options::default();
        Self {
            minimum: options.primer_options.min_length.to_string(),
            maximum: options.primer_options.max_length.to_string(),
            tm: options.primer_options.criteria.target_tm_c.to_string(),
            flank: options.homology_flank.to_string(),
            max_oligo: options.max_oligo_length.to_string(),
            pairs: options.primer_options.criteria.max_pairs.to_string(),
            min_paired: options.min_paired_bases.to_string(),
            comparisons: options.max_comparisons.to_string(),
            candidates: options.max_candidates.to_string(),
        }
    }
}
impl Form {
    pub fn value(&self, field: Field) -> &str {
        match field {
            Field::Minimum => &self.minimum,
            Field::Maximum => &self.maximum,
            Field::Tm => &self.tm,
            Field::Flank => &self.flank,
            Field::MaxOligo => &self.max_oligo,
            Field::Pairs => &self.pairs,
            Field::MinPaired => &self.min_paired,
            Field::Comparisons => &self.comparisons,
            Field::Candidates => &self.candidates,
        }
    }
    pub fn set(&mut self, field: Field, value: String) {
        *match field {
            Field::Minimum => &mut self.minimum,
            Field::Maximum => &mut self.maximum,
            Field::Tm => &mut self.tm,
            Field::Flank => &mut self.flank,
            Field::MaxOligo => &mut self.max_oligo,
            Field::Pairs => &mut self.pairs,
            Field::MinPaired => &mut self.min_paired,
            Field::Comparisons => &mut self.comparisons,
            Field::Candidates => &mut self.candidates,
        } = value;
    }
    pub fn native(&self) -> Result<Options, String> {
        fn number(text: &str, name: &str) -> Result<usize, String> {
            if text.is_empty() || text.len() > 20 || !text.bytes().all(|byte| byte.is_ascii_digit())
            {
                return Err(format!("Enter a whole number for {name}."));
            }
            text.parse().map_err(|_| format!("{name} is too large."))
        }
        if self.tm.len() > 32 {
            return Err("The target temperature field is too long.".into());
        }
        let mut options = Options::default();
        options.primer_options.min_length = number(&self.minimum, "minimum annealing length")?;
        options.primer_options.max_length = number(&self.maximum, "maximum annealing length")?;
        options.primer_options.criteria.target_tm_c = self
            .tm
            .parse()
            .map_err(|_| "Enter a target annealing Tm.")?;
        if !options.primer_options.criteria.target_tm_c.is_finite() {
            return Err("Target annealing Tm must be finite.".into());
        }
        options.primer_options.criteria.max_pairs = number(&self.pairs, "ranked primer pairs")?;
        options.homology_flank = number(&self.flank, "unchanged OE flank")?;
        options.max_oligo_length = number(&self.max_oligo, "maximum oligo length")?;
        options.min_paired_bases = number(&self.min_paired, "minimum terminal pairing")?;
        options.max_comparisons = number(&self.comparisons, "terminal comparison budget")?;
        options.max_candidates = number(&self.candidates, "retained terminal pairings")?;
        Ok(options)
    }
}
