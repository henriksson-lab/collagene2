use collagene_core::sequence::codon_library as native;
use collagene_model::{Molecule, annotations::insdc};
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PositionDraft {
    pub id: usize,
    pub ordinal: String,
    pub targets: String,
    pub scheme: String,
    pub patterns: String,
}
impl PositionDraft {
    pub fn new(id: usize, ordinal: usize) -> Self {
        Self {
            id,
            ordinal: ordinal.to_string(),
            targets: "ACDEFGHIKLMNPQRSTVWY".into(),
            scheme: "nnk".into(),
            patterns: String::new(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Draft {
    pub coding: String,
    pub frame: String,
    pub code: u8,
    pub positions: Vec<PositionDraft>,
    pub window_first: String,
    pub window_last: String,
    pub reverse: bool,
    pub work: String,
    pub oligos: String,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stamp {
    pub identity: String,
    pub revision: String,
    pub epoch: u64,
    pub draft: Draft,
}
impl Stamp {
    pub fn validate(&self, current: &Self) -> Result<(), String> {
        if self != current {
            return Err(
                "Source version, coding assumptions or library choices changed. Assess again."
                    .into(),
            );
        }
        Ok(())
    }
}
fn whole(text: &str) -> Result<usize, String> {
    if text.is_empty() || text.len() > 20 || !text.bytes().all(|byte| byte.is_ascii_digit()) {
        return Err("Enter a bounded whole number.".into());
    }
    text.parse()
        .map_err(|_| "Whole number exceeds its bound.".into())
}
impl Draft {
    pub fn new(source_length: usize) -> Self {
        Self {
            coding: String::new(),
            frame: "0".into(),
            code: 1,
            positions: vec![PositionDraft::new(0, 1)],
            window_first: "1".into(),
            window_last: source_length.min(200).to_string(),
            reverse: false,
            work: "20000000".into(),
            oligos: "512".into(),
        }
    }
    pub fn request(&self, source: &Molecule) -> Result<native::Request, String> {
        if self.coding.len() > 16_384 || self.positions.is_empty() || self.positions.len() > 20 {
            return Err("Declare a coding path and1..20 positions.".into());
        }
        let coding = insdc::parse_location(&self.coding, source.sequence.len())
            .map_err(|error| error.to_string())?;
        let positions = self
            .positions
            .iter()
            .map(|row| {
                if row.ordinal.len() > 20
                    || row.targets.len() > 21
                    || row.patterns.len() > 128
                    || row.scheme.len() > 16
                {
                    return Err("Position settings exceed their text bounds.".into());
                }
                let scheme = match row.scheme.as_str() {
                    "nnk" => native::Scheme::Nnk,
                    "nns" => native::Scheme::Nns,
                    "22c" => native::Scheme::TwentyTwoC,
                    "custom" => native::Scheme::Explicit {
                        patterns: row
                            .patterns
                            .split_whitespace()
                            .map(str::to_ascii_uppercase)
                            .collect(),
                    },
                    _ => return Err("Choose an explicit codon scheme.".into()),
                };
                Ok(native::Position {
                    codon_index: whole(&row.ordinal)?
                        .checked_sub(1)
                        .ok_or("Codon positions start at1.")?,
                    target_residues: row.targets.to_ascii_uppercase(),
                    scheme,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let request = native::Request {
            source_revision: source.revision(),
            genetic_code: self.code,
            coding,
            frame: u8::try_from(whole(&self.frame)?).map_err(|_| "Frame must be0,1 or2.")?,
            positions,
            oligo_window: native::Window {
                start: whole(&self.window_first)?
                    .checked_sub(1)
                    .ok_or("Window bases start at1.")?,
                end: whole(&self.window_last)?,
                reverse: self.reverse,
            },
            limits: native::Limits {
                max_work: whole(&self.work)?,
                max_oligos: whole(&self.oligos)?,
                max_report_bytes: native::MAX_REPORT_BYTES,
            },
        };
        request
            .preflight(source)
            .map_err(|error| error.to_string())?;
        Ok(request)
    }
    pub fn choose_alternative(&mut self, position_id: usize, pattern: &str) -> Result<(), String> {
        if pattern.len() != 3
            || !pattern
                .bytes()
                .all(|byte| b"ACGTRYSWKMBDHVN".contains(&byte))
        {
            return Err("Invalid codon alternative.".into());
        }
        let row = self
            .positions
            .iter_mut()
            .find(|row| row.id == position_id)
            .ok_or("Position was removed; assess again.")?;
        row.scheme = "custom".into();
        row.patterns = pattern.into();
        Ok(())
    }
}
