//! Exact primary-labelled lambda windows. Protein letters are from CC0 archive
//! records; anchor offsets are independently transcribed from the author figures.
use serde::Serialize;
#[derive(Serialize)]
pub(super) struct Reference {
    pub id: &'static str,
    window: &'static str,
    internal31_offset: usize,
    source_url: &'static str,
    source_sha256: &'static str,
}
pub(super) const REFERENCES: [Reference; 2] = [
    Reference {
        id: "AHo2001-2FB4-lambda-loop1",
        window: "CSGTSSNIGSSTVNW",
        internal31_offset: 7,
        source_url: "https://files.rcsb.org/download/2FB4.cif",
        source_sha256: "ffb133adc86590c1b548e79164fb2aaab2cb371ca460f615cfa6e909cfe635b7",
    },
    Reference {
        id: "AHo2001-8FAB-lambda-loop1",
        window: "CSANALPNQYAYW",
        internal31_offset: 6,
        source_url: "https://files.rcsb.org/download/8FAB.cif",
        source_sha256: "5bdbc1f325bc5e6e10a464eaac7e6bf7b0c6647113818cec72b244691934026b",
    },
];
pub(super) fn anchor(window: &[u8]) -> Result<Option<(usize, &'static str)>, ()> {
    let mut result: Option<(usize, &'static str)> = None;
    for reference in &REFERENCES {
        if reference.window.as_bytes() == window {
            if result.is_some_and(|(offset, _)| offset != reference.internal31_offset) {
                return Err(());
            }
            if result.is_none() {
                result = Some((reference.internal31_offset, reference.id));
            }
        }
    }
    Ok(result)
}
