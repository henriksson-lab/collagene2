use super::{Budget, EndState, Mode, Pair, Request, Structure, model::bad, parameters as p};
use crate::encoding::bounded_json;
use collagene_model::Error;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub enum TermKind {
    CanonicalStack,
    IsolatedMismatch,
    Bulge,
    InternalLength,
    Asymmetry,
    HairpinLength,
    SpecialLoopBonus,
    TerminalMismatch,
    Dangle,
    Association,
    TerminalAT,
    StructuralSymmetry,
}
impl TermKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::CanonicalStack => "Base-pair stack",
            Self::IsolatedMismatch => "Isolated mismatch",
            Self::Bulge => "Bulge",
            Self::InternalLength => "Internal loop size",
            Self::Asymmetry => "Loop asymmetry",
            Self::HairpinLength => "Hairpin loop size",
            Self::SpecialLoopBonus => "Sequence-specific loop correction",
            Self::TerminalMismatch => "Terminal mismatch",
            Self::Dangle => "Dangling base",
            Self::Association => "Strand association",
            Self::TerminalAT => "Terminal A/T pair",
            Self::StructuralSymmetry => "Strand-exchange symmetry",
        }
    }
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub enum TermSource {
    Sh2004PublishedG37,
    Terminal2001PublishedG37,
    PrimaryMismatchHsAt31015,
    DeclaredReferenceState,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Term {
    pub kind: TermKind,
    pub source: TermSource,
    pub outer: Pair,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub inner: Option<Pair>,
    pub key: String,
    pub microkcal_per_mol: i64,
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub enum MissingKind {
    GtStackOrClosure,
    LoopLength,
    ComplementaryClosingFlanks,
    BulgeATCounting,
    SharedSingleLoopBase,
    InternalCanonicalIsland,
}
impl MissingKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::GtStackOrClosure => "G/T interaction parameters unavailable",
            Self::LoopLength => "Loop length parameters unavailable",
            Self::ComplementaryClosingFlanks => "Loop closure parameters unavailable",
            Self::BulgeATCounting => "A/T bulge closure parameters unavailable",
            Self::SharedSingleLoopBase => "Shared loop nucleotide parameters unavailable",
            Self::InternalCanonicalIsland => {
                "Paired island in an internal loop is outside this model"
            }
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Missing {
    pub kind: MissingKind,
    pub outer: Pair,
    pub key: String,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Evaluation {
    pub context_revision: String,
    pub structure: Structure,
    pub objective_satisfied: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub energy_microkcal_per_mol: Option<i64>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Term,1024>")]
    pub terms: Vec<Term>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Missing,256>")]
    pub missing: Vec<Missing>,
}
impl TermSource {
    pub fn citation(self) -> &'static str {
        match self {
            Self::Sh2004PublishedG37 => {
                "https://doi.org/10.1146/annurev.biophys.32.110601.141800; published G37 and complete SI S1 additive bonuses"
            }
            Self::Terminal2001PublishedG37 => {
                "https://patents.google.com/patent/WO2001094611A2/en; Tables 2/3 G37; inconsistent H/S not used"
            }
            Self::PrimaryMismatchHsAt31015 => {
                "Existing primary isolated-mismatch H/S profile, evaluated at 310.15 K; not the SH2004 rounded G37 column"
            }
            Self::DeclaredReferenceState => {
                "Declared standard-state convention; SH2004 rounded symmetry correction for an invariant twofold graph"
            }
        }
    }
}
impl Evaluation {
    pub(super) fn payload_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            + self.context_revision.capacity()
            + self.structure.pairs.capacity() * std::mem::size_of::<Pair>()
            + self.terms.capacity() * std::mem::size_of::<Term>()
            + self.missing.capacity() * std::mem::size_of::<Missing>()
            + self.terms.iter().map(|t| t.key.capacity()).sum::<usize>()
            + self.missing.iter().map(|m| m.key.capacity()).sum::<usize>()
    }
    /// Documentary arithmetic/shape validation, not fresh scientific authority.
    pub fn validate(&self, request: &Request) -> Result<(), Error> {
        self.structure.validate(request)?;
        if self.objective_satisfied != request.objective(&self.structure.pairs)
            || self.context_revision != request.revision()?
            || self.terms.len() > 1024
            || self.missing.len() > 256
            || self.terms.iter().any(|t| {
                t.key.len() > 32
                    || !self.structure.pairs.contains(&t.outer)
                    || t.inner.is_some_and(|p| !self.structure.pairs.contains(&p))
            })
            || self
                .missing
                .iter()
                .any(|m| m.key.len() > 32 || !self.structure.pairs.contains(&m.outer))
        {
            return Err(bad("evaluation binding or bounds differ"));
        }
        let expected = if self.missing.is_empty() {
            Some(p::checked_sum(
                self.terms.iter().map(|t| t.microkcal_per_mol),
            )?)
        } else {
            None
        };
        if self.energy_microkcal_per_mol != expected {
            return Err(bad("incomplete motifs cannot supply a total energy"));
        }
        Ok(())
    }
    pub fn kcal_per_mol(&self) -> Option<f64> {
        self.energy_microkcal_per_mol.map(|n| n as f64 / 1_000_000.)
    }
}
/// Explicit structure evaluation consumes the same monotonic ledger as search.
pub fn evaluate(
    request: &Request,
    structure: &Structure,
    budget: &mut Budget,
) -> Result<Evaluation, Error> {
    request.validate()?;
    if request.limits != budget.limits() {
        return Err(bad("shared budget limits differ"));
    }
    let context = request.revision()?;
    let value = evaluate_bound(request, structure, &context, budget)?;
    // The explicit evaluator publishes its own trace. Search uses the private
    // evaluator and admits only traces it actually retains, without double charge.
    let bytes = bounded_json::size(&value, 1024 * 1024)?.max(value.payload_bytes());
    if !budget.trace(bytes) {
        return Err(Error::TooLarge);
    }
    Ok(value)
}
struct Builder<'a> {
    request: &'a Request,
    budget: &'a mut Budget,
    terms: Vec<Term>,
    missing: Vec<Missing>,
}
impl Builder<'_> {
    fn term(
        &mut self,
        kind: TermKind,
        source: TermSource,
        outer: Pair,
        inner: Option<Pair>,
        key: String,
        value: i64,
    ) -> Result<(), Error> {
        if self.terms.len() >= 1024 || !self.budget.work(2 + key.len()) {
            return Err(Error::TooLarge);
        }
        self.terms.push(Term {
            kind,
            source,
            outer,
            inner,
            key,
            microkcal_per_mol: value,
        });
        Ok(())
    }
    fn known(
        &mut self,
        kind: TermKind,
        outer: Pair,
        inner: Option<Pair>,
        key: String,
        value: i64,
    ) -> Result<(), Error> {
        self.term(
            kind,
            TermSource::Sh2004PublishedG37,
            outer,
            inner,
            key,
            value,
        )
    }
    fn missing(&mut self, kind: MissingKind, outer: Pair, key: String) -> Result<(), Error> {
        if self.missing.len() >= 256 || !self.budget.work(2 + key.len()) {
            return Err(Error::TooLarge);
        }
        self.missing.push(Missing { kind, outer, key });
        Ok(())
    }
    fn terminal(
        &mut self,
        pair: Pair,
        inner: Option<Pair>,
        a: u8,
        x: u8,
        b: u8,
        y: u8,
    ) -> Result<(), Error> {
        if !self.budget.work(48) {
            return Err(Error::TooLarge);
        }
        let key = p::key(a, x, b, y);
        match p::terminal(a, x, b, y) {
            Some(g) => self.term(
                TermKind::TerminalMismatch,
                TermSource::Terminal2001PublishedG37,
                pair,
                inner,
                key,
                g,
            ),
            None => self.missing(MissingKind::ComplementaryClosingFlanks, pair, key),
        }
    }
    fn at_end(&mut self, pair: Pair) -> Result<(), Error> {
        if matches!(self.request.base(0, pair.a), b'A' | b'T') {
            self.known(
                TermKind::TerminalAT,
                pair,
                None,
                "free helix end AT".into(),
                50_000,
            )?
        }
        Ok(())
    }
    fn end(&mut self, pair: Pair, state: EndState, outer: bool) -> Result<(), Error> {
        let r = self.request;
        let bottom = r.mode.bottom();
        let a = r.base(0, pair.a);
        let b = r.base(bottom, pair.b);
        let x = if outer {
            pair.a.checked_sub(1)
        } else {
            pair.a
                .checked_add(1)
                .filter(|i| *i < r.strands[0].ordered.len())
        };
        let y = if outer {
            pair.b
                .checked_add(1)
                .filter(|i| *i < r.strands[bottom].ordered.len())
        } else {
            pair.b.checked_sub(1)
        };
        match state {
            EndState::Bare => Ok(()),
            EndState::TerminalMismatch => {
                let (Some(x), Some(y)) = (x, y) else {
                    return Err(bad(
                        "terminal stacking requires two actual exterior nucleotides",
                    ));
                };
                if outer {
                    self.terminal(pair, None, b, r.base(bottom, y), a, r.base(0, x))
                } else {
                    self.terminal(pair, None, a, r.base(0, x), b, r.base(bottom, y))
                }
            }
            EndState::TopDangle | EndState::BottomDangle => {
                let (five, closing, base) = if state == EndState::TopDangle {
                    (
                        outer,
                        a,
                        r.base(0, x.ok_or_else(|| bad("no top dangling nucleotide"))?),
                    )
                } else {
                    (
                        !outer,
                        b,
                        r.base(
                            bottom,
                            y.ok_or_else(|| bad("no bottom dangling nucleotide"))?,
                        ),
                    )
                };
                if !self.budget.work(32) {
                    return Err(Error::TooLarge);
                }
                let g = p::dangle(five, closing, base)
                    .ok_or_else(|| bad("admitted concrete dangling motif missing"))?;
                self.known(
                    TermKind::Dangle,
                    pair,
                    None,
                    format!(
                        "{}:{}{}",
                        if five { "5prime" } else { "3prime" },
                        base as char,
                        closing as char
                    ),
                    g,
                )
            }
        }
    }
    fn transition(&mut self, outer: Pair, inner: Pair) -> Result<(), Error> {
        let r = self.request;
        let bottom = r.mode.bottom();
        let a = inner.a - outer.a - 1;
        let b = outer.b - inner.b - 1;
        if !self.budget.work(1) {
            return Err(Error::TooLarge);
        }
        if a + b > r.options.max_loop_unpaired {
            return Err(bad("structure gap exceeds declared search domain"));
        }
        if a == 0 && b == 0 {
            return self.known(
                TermKind::CanonicalStack,
                outer,
                Some(inner),
                p::key(
                    r.base(0, outer.a),
                    r.base(0, inner.a),
                    r.base(bottom, outer.b),
                    r.base(bottom, inner.b),
                ),
                p::canonical(r.base(0, outer.a), r.base(0, inner.a))?,
            );
        }
        if a == 1 && b == 1 {
            let x = r.base(0, outer.a + 1);
            let y = r.base(bottom, outer.b - 1);
            if collagene_model::complement(x, collagene_model::Alphabet::Dna) == y {
                return self.missing(
                    MissingKind::InternalCanonicalIsland,
                    outer,
                    "1x1 canonical island".into(),
                );
            }
            for (top0, top1, bot0, bot1) in [
                (r.base(0, outer.a), x, r.base(bottom, outer.b), y),
                (x, r.base(0, inner.a), y, r.base(bottom, inner.b)),
            ] {
                if !self.budget.work(48) {
                    return Err(Error::TooLarge);
                }
                let g = p::mismatch(top0, top1, bot0, bot1)
                    .ok_or_else(|| bad("isolated mismatch fact missing"))?;
                self.term(
                    TermKind::IsolatedMismatch,
                    TermSource::PrimaryMismatchHsAt31015,
                    outer,
                    Some(inner),
                    p::key(top0, top1, bot0, bot1),
                    g,
                )?;
            }
            return Ok(());
        }
        if a == 0 || b == 0 {
            if matches!(r.base(0, outer.a), b'A' | b'T')
                || matches!(r.base(0, inner.a), b'A' | b'T')
            {
                return self.missing(
                    MissingKind::BulgeATCounting,
                    outer,
                    format!("bulge{}", a + b),
                );
            }
            if !self.budget.work(17) {
                return Err(Error::TooLarge);
            }
            match p::loop_value(a + b, 1) {
                Some(g) => self.known(
                    TermKind::Bulge,
                    outer,
                    Some(inner),
                    format!("bulge{}", a + b),
                    g,
                )?,
                None => {
                    return self.missing(MissingKind::LoopLength, outer, format!("bulge{}", a + b));
                }
            }
            if a + b == 1 {
                self.known(
                    TermKind::CanonicalStack,
                    outer,
                    Some(inner),
                    "one-base bulge bridge".into(),
                    p::canonical(r.base(0, outer.a), r.base(0, inner.a))?,
                )?
            }
            return Ok(());
        }
        if a == 1 || b == 1 {
            return self.missing(
                MissingKind::SharedSingleLoopBase,
                outer,
                format!("internal{a}x{b}"),
            );
        }
        if !self.budget.work(17) {
            return Err(Error::TooLarge);
        }
        match p::loop_value(a + b, 0) {
            Some(g) => self.known(
                TermKind::InternalLength,
                outer,
                Some(inner),
                format!("internal{}", a + b),
                g,
            )?,
            None => {
                return self.missing(MissingKind::LoopLength, outer, format!("internal{}", a + b));
            }
        }
        self.known(
            TermKind::Asymmetry,
            outer,
            Some(inner),
            format!("asymmetry{a}:{b}"),
            a.abs_diff(b) as i64 * 300_000,
        )?;
        self.terminal(
            outer,
            Some(inner),
            r.base(0, outer.a),
            r.base(0, outer.a + 1),
            r.base(bottom, outer.b),
            r.base(bottom, outer.b - 1),
        )?;
        self.terminal(
            inner,
            None,
            r.base(bottom, inner.b),
            r.base(bottom, inner.b + 1),
            r.base(0, inner.a),
            r.base(0, inner.a - 1),
        )
    }
    fn hairpin(&mut self, pair: Pair) -> Result<(), Error> {
        let r = self.request;
        let length = pair.b - pair.a - 1;
        if length < 3 || length > r.options.max_loop_unpaired {
            return Err(bad("hairpin length outside declared geometry domain"));
        }
        if !self.budget.work(17) {
            return Err(Error::TooLarge);
        }
        match p::loop_value(length, 2) {
            Some(g) => self.known(
                TermKind::HairpinLength,
                pair,
                None,
                format!("loop{length}"),
                g,
            )?,
            None => return self.missing(MissingKind::LoopLength, pair, format!("hairpin{length}")),
        }
        if length == 3 || length == 4 {
            if !self.budget.work(131) {
                return Err(Error::TooLarge);
            }
            let sequence = &r.strands[0].ordered.as_str()[pair.a..=pair.b];
            // The COMPLETE published finite exception roster is pinned. No match
            // means the source's generic rule, not a missing numeric table cell.
            if let Some(g) = p::special(sequence) {
                self.known(TermKind::SpecialLoopBonus, pair, None, sequence.into(), g)?
            }
        }
        if length == 3 {
            if matches!(r.base(0, pair.a), b'A' | b'T') {
                self.known(
                    TermKind::TerminalAT,
                    pair,
                    None,
                    "triloop closing AT".into(),
                    500_000,
                )?
            }
        } else {
            self.terminal(
                pair,
                None,
                r.base(0, pair.a),
                r.base(0, pair.a + 1),
                r.base(0, pair.b),
                r.base(0, pair.b - 1),
            )?
        }
        Ok(())
    }
}
pub(super) const EVALUATION_PAYLOAD: usize = 1024 * (std::mem::size_of::<Term>() + 32)
    + 256 * (std::mem::size_of::<Missing>() + 32)
    + 200 * std::mem::size_of::<Pair>()
    + std::mem::size_of::<Evaluation>()
    + 64; // The returned descriptor and its owned exact context pin also stay live.
pub(super) fn evaluate_bound(
    request: &Request,
    structure: &Structure,
    context: &str,
    budget: &mut Budget,
) -> Result<Evaluation, Error> {
    if structure.pairs.is_empty() || structure.pairs.len() > 200 {
        return Err(Error::TooLarge);
    }
    if !budget.work(structure.pairs.len() * 6) {
        return Err(Error::TooLarge);
    }
    structure.validate_geometry(request)?;
    if !budget.enter(EVALUATION_PAYLOAD) {
        return Err(Error::TooLarge);
    }
    let result = (|| {
        if !budget.work(structure.pairs.len() * 24 + 128) || !budget.evaluation() {
            return Err(Error::TooLarge);
        }
        let mut b = Builder {
            request,
            budget,
            terms: vec![],
            missing: vec![],
        };
        let first = structure.pairs[0];
        let last = *structure
            .pairs
            .last()
            .ok_or_else(|| bad("empty structure"))?;
        for pair in &structure.pairs {
            if !request.canonical(*pair) {
                b.missing(
                    MissingKind::GtStackOrClosure,
                    *pair,
                    "GT paired contact".into(),
                )?
            }
        }
        if b.missing.is_empty() {
            for pair in structure.pairs.windows(2) {
                b.transition(pair[0], pair[1])?
            }
            b.at_end(first)?;
            b.end(first, structure.outer_end, true)?;
            if matches!(request.mode, Mode::Hairpin { .. }) {
                b.hairpin(last)?
            } else {
                b.known(
                    TermKind::Association,
                    first,
                    None,
                    "one association".into(),
                    1_960_000,
                )?;
                b.at_end(last)?;
                b.end(last, structure.inner_end, false)?;
            }
            if structure.symmetric(request) {
                b.term(
                    TermKind::StructuralSymmetry,
                    TermSource::DeclaredReferenceState,
                    first,
                    Some(last),
                    "invariant twofold homo graph".into(),
                    430_000,
                )?
            }
        }
        let energy = if b.missing.is_empty() {
            Some(p::checked_sum(b.terms.iter().map(|t| t.microkcal_per_mol))?)
        } else {
            None
        };
        Ok(Evaluation {
            context_revision: context.into(),
            structure: structure.clone(),
            objective_satisfied: request.objective(&structure.pairs),
            energy_microkcal_per_mol: energy,
            terms: b.terms,
            missing: b.missing,
        })
    })();
    budget.leave(EVALUATION_PAYLOAD);
    result
}
