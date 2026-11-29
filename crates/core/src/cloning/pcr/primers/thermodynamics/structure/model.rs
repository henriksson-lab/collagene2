use super::{Limits, parameters};
use crate::encoding::bounded_json;
use collagene_model::{Alphabet, Error, Sequence};
use serde::{Deserialize, Serialize};

pub const ENGINE: &str = "dna-unbranched-energy-2";
pub const SCOPE: &str = "Unmodified DNA standard-state sequence-model minimum stacking states at 37 °C / 1 M NaCl / pH 7, with explicit parameter coverage. Unbranched canonical-paired hairpins and connected dimers only; unsupported closing contexts, GT closures, multibranch/coaxial states, folded exterior arms and pseudoknots are not ruled out. No structure Tm, abundance, PCR activity or success probability is established.";
pub(super) fn bad(s: &str) -> Error {
    Error::Unsupported(format!("DNA structure: {s}"))
}
macro_rules! input {
    ($($declaration:tt)*) => {
        #[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $($declaration)*
    };
}
input! {
    pub enum Profile {
        PrimaryDnaUnbranched37V1,
    }
}
impl Profile {
    pub fn label(&self) -> &'static str {
        "Primary DNA structure reference: 37 °C, 1 M NaCl"
    }
    pub fn scope(&self) -> &'static str {
        SCOPE
    }
    pub fn revision(&self) -> Result<String, Error> {
        parameters::revision()
    }
}
input! {
    pub struct Conditions {
        pub temperature_milli_c: i32,
        pub sodium_micromolar: u32,
        pub magnesium_micromolar: u32,
        pub ph_milli: u16,
    }
}
impl Conditions {
    pub fn reference() -> Self {
        Self {
            temperature_milli_c: 37000,
            sodium_micromolar: 1_000_000,
            magnesium_micromolar: 0,
            ph_milli: 7000,
        }
    }
    pub fn validate(&self) -> Result<(), Error> {
        if self != &Self::reference() {
            return Err(bad(
                "This energy profile admits only 37 °C, 1 M NaCl, no magnesium and pH 7; duplex Tm ion corrections are not folding energies",
            ));
        }
        Ok(())
    }
}
input! {
    pub struct Strand {
        pub id: String,
        pub ordered: Sequence,
        /// Part of the ordered molecule, included in folding; never silently stripped.
        pub declared_tail_length: usize,
    }
}
impl Strand {
    pub fn in_declared_tail(&self, index: usize) -> Result<bool, Error> {
        if index >= self.ordered.len() {
            return Err(bad("coordinate outside ordered oligo"));
        }
        Ok(index < self.declared_tail_length)
    }
}
input! {
    pub enum EndConstraint {
        None,
        AThreePrime,
        BThreePrime,
        EitherThreePrime,
        BothThreePrime,
    }
}
input! {
    pub enum Mode {
        Hairpin {
            three_prime: bool,
        },
        Dimer {
            ends: EndConstraint,
        },
    }
}
impl Mode {
    pub(super) fn bottom(&self) -> usize {
        if matches!(self, Self::Hairpin { .. }) {
            0
        } else {
            1
        }
    }
}
input! {
    pub struct Options {
        pub max_loop_unpaired: usize,
        pub max_retained_structures: usize,
    }
}
impl Default for Options {
    fn default() -> Self {
        Self {
            max_loop_unpaired: 30,
            max_retained_structures: 10,
        }
    }
}
input! {
    pub struct Request {
        pub profile: Profile,
        pub conditions: Conditions,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Strand,2>")]
        pub strands: Vec<Strand>,
        pub mode: Mode,
        pub options: Options,
        pub limits: Limits,
    }
}
impl Request {
    pub fn validate(&self) -> Result<(), Error> {
        self.conditions.validate()?;
        self.limits.validate()?;
        let expected = if self.mode.bottom() == 0 { 1 } else { 2 };
        if self.strands.len() != expected
            || self.options.max_loop_unpaired > 200
            || self.options.max_retained_structures > 100
        {
            return Err(Error::TooLarge);
        }
        for s in &self.strands {
            if s.id.is_empty()
                || s.id.len() > 64
                || !s
                    .id
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_.:-".contains(&b))
                || s.ordered.alphabet() != Alphabet::Dna
                || s.ordered.is_empty()
                || s.ordered.len() > 200
                || s.declared_tail_length > s.ordered.len()
                || !s.ordered.as_str().bytes().all(|b| b"ACGT".contains(&b))
            {
                return Err(bad(
                    "Bounded concrete DNA occurrences and explicit tail intervals required",
                ));
            }
        }
        if expected == 2 && self.strands[0].id == self.strands[1].id {
            return Err(bad("Two modeled strand occurrences need distinct IDs"));
        }
        bounded_json::preflight(self, 8192)
    }
    /// Chemical identity in this explicitly unmodified sequence model. IDs and
    /// tail/domain annotations identify occurrences, not a different species.
    /// Call `validate` separately before using a request scientifically.
    pub fn same_species(&self) -> bool {
        matches!(self.mode, Mode::Dimer { .. })
            && self.strands.len() == 2
            && self.strands[0].ordered == self.strands[1].ordered
    }
    pub(super) fn cloned_payload_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            + self.strands.len() * std::mem::size_of::<Strand>()
            + self
                .strands
                .iter()
                .map(|s| s.id.len() + s.ordered.len())
                .sum::<usize>()
    }
    pub fn revision(&self) -> Result<String, Error> {
        self.validate()?;
        bounded_json::hash(&(ENGINE, self.profile.revision()?, self))
    }
    pub(super) fn base(&self, strand: usize, index: usize) -> u8 {
        self.strands[strand].ordered.as_str().as_bytes()[index]
    }
    pub(super) fn pair_geometry(&self, pair: Pair) -> bool {
        let a = self.base(0, pair.a);
        let b = self.base(self.mode.bottom(), pair.b);
        collagene_model::complement(a, Alphabet::Dna) == b
            || matches!((a, b), (b'G', b'T') | (b'T', b'G'))
    }
    pub(super) fn canonical(&self, pair: Pair) -> bool {
        collagene_model::complement(self.base(0, pair.a), Alphabet::Dna)
            == self.base(self.mode.bottom(), pair.b)
    }
    pub(super) fn objective(&self, pairs: &[Pair]) -> bool {
        let a = pairs
            .iter()
            .any(|p| self.canonical(*p) && p.a + 1 == self.strands[0].ordered.len());
        let b = pairs.iter().any(|p| {
            self.canonical(*p) && p.b + 1 == self.strands[self.mode.bottom()].ordered.len()
        });
        match &self.mode {
            Mode::Hairpin { three_prime } => !*three_prime || a || b,
            Mode::Dimer { ends } => match ends {
                EndConstraint::None => true,
                EndConstraint::AThreePrime => a,
                EndConstraint::BThreePrime => b,
                EndConstraint::EitherThreePrime => a || b,
                EndConstraint::BothThreePrime => a && b,
            },
        }
    }
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(deny_unknown_fields)]
pub struct Pair {
    pub a: usize,
    pub b: usize,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
pub enum EndState {
    Bare,
    TopDangle,
    BottomDangle,
    TerminalMismatch,
}
impl EndState {
    /// Actual exterior nucleotide availability in stored 5′→3′ coordinates.
    pub(super) fn available(self, r: &Request, p: Pair, outer: bool) -> bool {
        let top = if outer {
            p.a > 0
        } else {
            p.a + 1 < r.strands[0].ordered.len()
        };
        let bottom = if outer {
            p.b + 1 < r.strands[r.mode.bottom()].ordered.len()
        } else {
            p.b > 0
        };
        match self {
            Self::Bare => true,
            Self::TopDangle => top,
            Self::BottomDangle => bottom,
            Self::TerminalMismatch => top && bottom,
        }
    }
    pub(super) fn exchanged(self) -> Self {
        match self {
            Self::TopDangle => Self::BottomDangle,
            Self::BottomDangle => Self::TopDangle,
            other => other,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(deny_unknown_fields)]
pub struct Structure {
    /// Outer to inner: A indices increase and actual stored B indices decrease.
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Pair,200>")]
    pub pairs: Vec<Pair>,
    pub outer_end: EndState,
    pub inner_end: EndState,
}
impl Structure {
    pub fn validate(&self, r: &Request) -> Result<(), Error> {
        r.validate()?;
        self.validate_geometry(r)
    }
    pub(super) fn validate_geometry(&self, r: &Request) -> Result<(), Error> {
        if self.pairs.is_empty() || self.pairs.len() > 200 {
            return Err(Error::TooLarge);
        }
        for p in &self.pairs {
            if p.a >= r.strands[0].ordered.len()
                || p.b >= r.strands[r.mode.bottom()].ordered.len()
                || !r.pair_geometry(*p)
                || (r.mode.bottom() == 0 && p.a >= p.b)
            {
                return Err(bad("Pair coordinates or canonical source calls differ"));
            }
        }
        for p in self.pairs.windows(2) {
            if p[0].a >= p[1].a || p[0].b <= p[1].b {
                return Err(bad(
                    "Only ordered unbranched antiparallel paths are admitted",
                ));
            }
        }
        if r.mode.bottom() == 0 && self.inner_end != EndState::Bare {
            return Err(bad("Hairpin loop closure owns its inner end"));
        }
        if !self.outer_end.available(r, self.pairs[0], true)
            || (r.mode.bottom() != 0
                && !self.inner_end.available(
                    r,
                    *self.pairs.last().ok_or_else(|| bad("empty structure"))?,
                    false,
                ))
        {
            return Err(bad("selected end state lacks actual exterior nucleotides"));
        }
        Ok(())
    }
    pub(super) fn symmetric(&self, r: &Request) -> bool {
        r.same_species()
            && self.outer_end == self.inner_end.exchanged()
            && self
                .pairs
                .iter()
                .zip(self.pairs.iter().rev())
                .all(|(p, q)| p.a == q.b && p.b == q.a)
    }
}
