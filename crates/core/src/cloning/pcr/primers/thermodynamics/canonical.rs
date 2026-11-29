//! One orientation owner for explicitly selected canonical DNA parameter families.
use collagene_model::Error;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Profile {
    SantaLucia1998,
    SantaLuciaHicks2004G37,
}
/// The orientation and source identity are shared; no reverse-complement table copy.
fn index(pair: &[u8]) -> Result<usize, Error> {
    match pair {
        b"AA" | b"TT" => Ok(0),
        b"AT" => Ok(1),
        b"TA" => Ok(2),
        b"CA" | b"TG" => Ok(3),
        b"GT" | b"AC" => Ok(4),
        b"CT" | b"AG" => Ok(5),
        b"GA" | b"TC" => Ok(6),
        b"CG" => Ok(7),
        b"GC" => Ok(8),
        b"GG" | b"CC" => Ok(9),
        _ => Err(Error::Unsupported(
            "Canonical DNA stack requires two concrete bases".into(),
        )),
    }
}
pub(crate) const G37_MICROKCAL: [i64; 10] = [
    -1_000_000, -880_000, -580_000, -1_450_000, -1_440_000, -1_280_000, -1_300_000, -2_170_000,
    -2_240_000, -1_840_000,
];
impl Profile {
    pub fn enthalpy_entropy(self, pair: &[u8]) -> Result<(f64, f64), Error> {
        if self != Self::SantaLucia1998 {
            return Err(Error::Unsupported("The selected structure profile supplies fixed 37 °C energies, not a temperature model".into()));
        }
        Ok([
            (-7.9, -22.2),
            (-7.2, -20.4),
            (-7.2, -21.3),
            (-8.5, -22.7),
            (-8.4, -22.4),
            (-7.8, -21.0),
            (-8.2, -22.2),
            (-10.6, -27.2),
            (-9.8, -24.4),
            (-8.0, -19.9),
        ][index(pair)?])
    }
    pub fn g37_microkcal(self, pair: &[u8]) -> Result<i64, Error> {
        if self != Self::SantaLuciaHicks2004G37 {
            return Err(Error::Unsupported(
                "Explicit structure G37 profile required".into(),
            ));
        }
        Ok(G37_MICROKCAL[index(pair)?])
    }
}
