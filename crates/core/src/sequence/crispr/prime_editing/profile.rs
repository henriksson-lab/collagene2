use super::*;
use crate::{encoding::bounded_json, sequence::crispr};
const RAW: &str = "GGCCGUAGUGCUUGCUCUGAGUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCAGGAGGAAGCAGUGCAACCAAACCACAGCGUGCUCAGUCUG";
const SCAFFOLD: &str =
    "GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGC";
fn installed() -> Result<Profile, Error> {
    let mut profile = Profile {
        pin: ProfilePin {
            id: "spcas9-h840a-shuto2024-scaffold".into(),
            revision: String::new(),
        },
        guide_profile_revision: crispr::profile_revision(&crispr::spcas9())?,
        nick_offset: 17,
        scaffold_rna: SCAFFOLD.into(),
        record: ScaffoldRecord {
            source_url: "https://www.rcsb.org/fasta/entry/8WUU/display".into(),
            entry: "8WUU".into(),
            entry_version: "1.4".into(),
            entity: 4,
            author_chain: "B".into(),
            raw_rna: RAW.into(),
            raw_sequence_sha256: "80eea279c82df1d4b535f805db3bf74260e806eb2a3652adc86e6cb01cfc0924".into(),
            scaffold_start: 20,
            scaffold_end: 96,
        },
        citations: vec![
            Citation {
                url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC6907074/".into(),
                locator: "Fig.1c and prime-editing design: H840A nick on PAM-containing strand, PBS pairing and RTT synthesis".into(),
                scope: "Declared sequence geometry; no experimental efficiency or outcome distribution imported".into(),
            },
            Citation {
                url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC11222144/".into(),
                locator: "Main: scaffold G21-C96; Fig.1a/b: RNA spacer-scaffold-RTT-PBS order".into(),
                scope: "Scaffold bases independently extracted from author-deposited RNA entity4. PDB8WUU contains D10A/H840A; that inactive structural complex is not catalytic authority".into(),
            },
        ],
    };
    if &RAW[20..96] != SCAFFOLD {
        return Err(bad("installed scaffold extraction differs"));
    }
    profile.pin.revision = bounded_json::hash(&(ENGINE_VERSION, "profile", &profile))?;
    Ok(profile)
}
pub fn profiles() -> Result<Vec<Profile>, Error> {
    Ok(vec![installed()?])
}
impl ProfilePin {
    pub(super) fn resolve(&self) -> Result<Profile, Error> {
        if self.id.len() > 128 || !digest(&self.revision) {
            return Err(bad("invalid profile pin"));
        }
        let profile = installed()?;
        if self != &profile.pin {
            return Err(bad("unsupported or stale prime geometry profile"));
        }
        Ok(profile)
    }
}
