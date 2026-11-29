//! One exact CC0 OGRDB rhesus lambda source; runtime loads only compact facts.
//! Species/cohort metadata is independent of the exact installed corpus pin.
use super::Corpus;
use crate::{Error, Result};

pub const ID: &str = "ogrdb-rhesus-iglvj-v2";
pub const EDITION: &str = "2.2026-02-05";
pub const JSON_SHA256: &str = "99ddd02166818417790c3ab6d7162dc64af0b0643ac89df0f1f00e06e15e97e5";
pub const GAPPED_SHA256: &str = "eda5754afd0a89ac781798354fccf97ed1f2895bd9728a3e8c1f363b1c605724";
pub const SET_PAGE_SHA256: &str =
    "388e291b26d4945231aa7d91a493974f581fc81436b9070225e09998da4de04b";
const DATA: &[u8] = include_bytes!("../../../data/ogrdb-rhesus-iglvj-v2/references.json");

#[cfg(test)]
mod tests;

pub(super) fn load() -> Result<Corpus> {
    if DATA.len() > super::MAX_CORPUS_BYTES {
        return Err(Error::Limit("rhesus installed corpus bytes"));
    }
    let corpus: Corpus =
        serde_json::from_slice(DATA).map_err(|_| Error::Invalid("rhesus installed corpus JSON"))?;
    corpus.validate()?;
    if corpus.id != ID
        || corpus.edition != EDITION
        || corpus.taxonomy.scientific_name != "Macaca mulatta"
        || corpus.taxonomy.taxonomy_id != "NCBITAXON:9544"
        || corpus.license != "CC0-1.0"
        || corpus.sources.len() != 1
        || corpus.v_entries.len() != 398
        || corpus.j_entries.len() != 14
    {
        return Err(Error::Invalid("exact rhesus corpus metadata"));
    }
    let source = &corpus.sources[0];
    if source.set_id != "OGRDB:G00093"
        || source.set_ref != "OGRDB:IGL_VJ.2"
        || source.release_version != 2
        || source.release_date != "2026-02-05T00:00:00"
        || source.sha256 != JSON_SHA256
        || source.locus != "IGL"
        || source.original_records != 437
        || source.excluded.len() != 25
    {
        return Err(Error::Invalid("exact rhesus source inventory"));
    }
    Ok(corpus)
}
