use super::*;
use crate::{construct_qc::CodePin, encoding::bounded_json};
use collagene_model::{
    Alphabet, Molecule,
    annotations::biological_path::{BiologicalPath, PathLimits},
};

pub(super) struct Bound<'a> {
    pub source: &'a Molecule,
    pub path: BiologicalPath,
    pub code: CodePin,
}
impl Request {
    pub fn validate_shape(&self) -> Result<(), Error> {
        self.limits.validate()?;
        collagene_model::bounds::ModelBudget::default().location(&self.coding)?;
        bounded_json::preflight(self, MAX_REQUEST_BYTES)?;
        if self.source_revision.len() != 64
            || !self
                .source_revision
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
            || self.frame > 2
            || self.positions.is_empty()
            || self.positions.len() > MAX_POSITIONS
            || self.oligo_window.start >= self.oligo_window.end
            || self.oligo_window.end - self.oligo_window.start > 512
        {
            return Err(bad(
                "exact DNA source/coding frame,1..20 positions and1..512-call oligo window required",
            ));
        }
        let mut previous = None;
        for position in &self.positions {
            if previous.is_some_and(|old| old >= position.codon_index) {
                return Err(bad("codon positions must be strictly ordered and unique"));
            }
            coverage::targets(&position.target_residues)?;
            position.scheme.patterns()?;
            let start = position
                .codon_index
                .checked_mul(3)
                .and_then(|start| start.checked_add(usize::from(self.frame)))
                .ok_or(Error::TooLarge)?;
            let end = start.checked_add(3).ok_or(Error::TooLarge)?;
            if start < self.oligo_window.start || end > self.oligo_window.end {
                return Err(bad(
                    "the oligo window must contain every selected source codon",
                ));
            }
            previous = Some(position.codon_index);
        }
        Ok(())
    }
    pub fn preflight(&self, source: &Molecule) -> Result<(), Error> {
        self.validate_shape()?;
        collagene_model::bounds::model_preflight(&[source])?;
        if self.source_revision != source.revision() || source.sequence.alphabet() != Alphabet::Dna
        {
            return Err(bad("the exact DNA source revision changed"));
        }
        Ok(())
    }
}
pub(super) fn bind<'a>(source: &'a Molecule, request: &Request) -> Result<Bound<'a>, Error> {
    request.preflight(source)?;
    let path = BiologicalPath::from_location(
        &request.coding,
        source.sequence.len(),
        PathLimits {
            max_calls: 1_000_000,
            max_spans: 4096,
        },
    )?;
    if request.oligo_window.end > path.len() {
        return Err(bad("oligo window exceeds the actual coding path"));
    }
    let code = CodePin::for_id(request.genetic_code)?;
    if !code.descriptor.context_dependent_stop_codons.is_empty() {
        return Err(Error::Unsupported("codon libraries require an ordinary codon table without context-dependent termination; choose an explicit supported code".into()));
    }
    let bound = Bound { source, path, code };
    for ordinal in request.oligo_window.start..request.oligo_window.end {
        if !b"ACGT".contains(&bound.base(ordinal)?) {
            return Err(bad("fixed source-window calls must be concrete DNA"));
        }
    }
    Ok(bound)
}
impl Bound<'_> {
    pub fn call(&self, ordinal: usize) -> Result<Call, Error> {
        let call = self
            .path
            .call_at(ordinal)
            .ok_or_else(|| bad("coding ordinal is outside the actual source"))?;
        Ok(Call {
            position: call.position,
            reverse: call.reverse,
        })
    }
    pub fn base(&self, ordinal: usize) -> Result<u8, Error> {
        let call = self.call(ordinal)?;
        let base = self.source.sequence.as_str().as_bytes()[call.position];
        Ok(if call.reverse {
            collagene_model::complement(base, Alphabet::Dna)
        } else {
            base
        })
    }
    pub fn window(&self, request: &Request) -> Result<String, Error> {
        (request.oligo_window.start..request.oligo_window.end)
            .map(|ordinal| self.base(ordinal).map(char::from))
            .collect()
    }
}
