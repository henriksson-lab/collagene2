use super::{facts, model::bad};
use crate::encoding::bounded_json;
use collagene_model::Error;

pub(super) const SH04: &str =
    "SH2004 Tables 1/3/4 and SI S1; DOI 10.1146/annurev.biophys.32.110601.141800; published G37";
pub(super) const TERMINAL: &str = "SantaLucia/Peyret 2001 WO2001094611A2 Tables 2/3 G37; original PDF SHA256 6a53e09fdc63ff4b41c0cf697a48da8a115ec3c9f17675a17c08877edd37f3aa; H/S inconsistency not used";
pub(super) const MISMATCH: &str = "Existing isolated internal-mismatch primary H/S family evaluated at 310.15 K; not SH2004 rounded G37; pH 7";
pub(super) fn revision() -> Result<String, Error> {
    static PIN: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    if let Some(value) = PIN.get() {
        return Ok(value.clone());
    }
    let value = bounded_json::hash(&(
        "dna-unbranched-facts-1",
        SH04,
        TERMINAL,
        MISMATCH,
        super::super::canonical::G37_MICROKCAL,
        facts::TERMINAL,
        facts::DANGLES,
        facts::LOOPS,
        facts::SPECIAL,
        collagene_oligo_binding::thermodynamics::profile_revision(),
        "canonical loops; unbranched; no zero missing terms; SH04 symmetry 0.43; no H0 extension",
    ))?;
    let _ = PIN.set(value.clone());
    Ok(value)
}
pub(super) fn key(a: u8, x: u8, b: u8, y: u8) -> String {
    [a, x, b'/', b, y].into_iter().map(char::from).collect()
}
pub(super) fn terminal(a: u8, x: u8, b: u8, y: u8) -> Option<i64> {
    let k = key(a, x, b, y);
    facts::TERMINAL
        .iter()
        .find_map(|(s, g)| (*s == k).then_some(*g))
}
pub(super) fn dangle(five: bool, pair: u8, base: u8) -> Option<i64> {
    facts::DANGLES
        .iter()
        .find_map(|(f, p, b, g)| (*f == five && *p == pair && *b == base).then_some(*g))
}
pub(super) fn loop_value(length: usize, kind: u8) -> Option<i64> {
    facts::LOOPS
        .iter()
        .find(|r| r.0 == length)
        .and_then(|r| match kind {
            0 => r.1,
            1 => Some(r.2),
            _ => r.3,
        })
}
pub(super) fn special(sequence: &str) -> Option<i64> {
    facts::SPECIAL
        .iter()
        .find_map(|(s, g)| (*s == sequence).then_some(*g))
}
pub(super) fn canonical(a: u8, b: u8) -> Result<i64, Error> {
    super::super::canonical::Profile::SantaLuciaHicks2004G37.g37_microkcal(&[a, b])
}
pub(super) fn mismatch(a: u8, x: u8, b: u8, y: u8) -> Option<i64> {
    let stack = collagene_oligo_binding::thermodynamics::Stack {
        top: [a as char, x as char],
        bottom: [b as char, y as char],
    };
    stack
        .enthalpy_entropy_tenths()
        .map(|(h, s)| i64::from(h) * 100_000 - i64::from(s) * 31_015)
}
pub(super) fn checked_sum(mut terms: impl Iterator<Item = i64>) -> Result<i64, Error> {
    terms.try_fold(0i64, |a, b| {
        a.checked_add(b)
            .ok_or_else(|| bad("energy arithmetic overflow"))
    })
}
