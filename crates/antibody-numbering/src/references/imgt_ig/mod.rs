//! Exact source-licensed IG reference snapshots; scope follows actual retained source facts.
use super::Corpus;
use crate::{Error, Result};

pub const RAT_ID: &str = "imgt-rat-ig-202643-4";
pub const RABBIT_ID: &str = "imgt-rabbit-ig-202643-4";
pub const PIG_ID: &str = "imgt-pig-ig-202643-4";
pub const MOUSE_ID: &str = "imgt-mouse-ig-202643-4";
pub const ALPACA_ID: &str = "imgt-alpaca-igh-202643-4";
pub const RHESUS_ID: &str = "imgt-rhesus-ig-202643-4";
pub const EDITION: &str = "202643-4";

#[cfg(test)]
mod tests;

pub(super) fn load(id: &str) -> Result<Corpus> {
    let (raw, species, taxon, v, j, sources): (&[u8], &str, &str, usize, usize, usize) = match id {
        RAT_ID => (
            include_bytes!("../../../data/imgt-rat-ig-202643-4/references.json"),
            "Rattus norvegicus",
            "NCBITAXON:10116",
            329,
            12,
            6,
        ),
        RABBIT_ID => (
            include_bytes!("../../../data/imgt-rabbit-ig-202643-4/references.json"),
            "Oryctolagus cuniculus",
            "NCBITAXON:9986",
            134,
            25,
            6,
        ),
        PIG_ID => (
            include_bytes!("../../../data/imgt-pig-ig-202643-4/references.json"),
            "Sus scrofa",
            "NCBITAXON:9823",
            64,
            19,
            6,
        ),
        MOUSE_ID => (
            include_bytes!("../../../data/imgt-mouse-ig-202643-4/references.json"),
            "Mus musculus",
            "NCBITAXON:10090",
            644,
            21,
            6,
        ),
        ALPACA_ID => (
            include_bytes!("../../../data/imgt-alpaca-igh-202643-4/references.json"),
            "Vicugna pacos",
            "NCBITAXON:30538",
            74,
            6,
            2,
        ),
        RHESUS_ID => (
            include_bytes!("../../../data/imgt-rhesus-ig-202643-4/references.json"),
            "Macaca mulatta",
            "NCBITAXON:9544",
            400,
            22,
            6,
        ),
        _ => return Err(Error::Invalid("unsupported exact IMGT IG corpus")),
    };
    if raw.len() > super::MAX_CORPUS_BYTES {
        return Err(Error::Limit("installed IMGT IG corpus bytes"));
    }
    let corpus: Corpus =
        serde_json::from_slice(raw).map_err(|_| Error::Invalid("current IMGT IG corpus JSON"))?;
    corpus.validate()?;
    if corpus.id != id
        || corpus.edition != EDITION
        || corpus.taxonomy.scientific_name != species
        || corpus.taxonomy.taxonomy_id != taxon
        || corpus.license != "CC-BY-4.0"
        || corpus.sources.len() != sources
        || corpus.v_entries.len() != v
        || corpus.j_entries.len() != j
        || corpus.sources.iter().any(|source| {
            !matches!(source.locus.as_str(), "IGH" | "IGK" | "IGL")
                || source.release_version != 2026434
                || source.release_date != "2026-10-22"
        })
        || corpus
            .v_entries
            .iter()
            .any(|entry| entry.source_header.is_none())
        || corpus
            .j_entries
            .iter()
            .any(|entry| entry.source_header.is_none())
    {
        return Err(Error::Invalid("exact IMGT IG corpus source association"));
    }
    Ok(corpus)
}
