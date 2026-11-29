use super::*;
use crate::{encoding::bounded_json, sequence::crispr};
const REPEAT: &str = "AATTTCTACTCTTGTAGAT";
const TOP1: &str = "AGATCTGATGGTCCATGTCTGTTACTCAATTTCTACTCTTGTAGATTGGTTGCCCAC";
const TOP2: &str = "CCTAGTCATTGGAATTTCTACTCTTGTAGATCTAGGAATATTGAAGGGGGCAGGAATTTCTACTCTTGTAGATGTGCTCAATGAAAGGAGATAAGG";
fn installed() -> Result<Profile, Error> {
    let mut profile = Profile {
        pin: ProfilePin {
            id: "ascpf1-zetsche2017-array1".into(),
            revision: String::new(),
        },
        ortholog: Ortholog::AcidaminococcusCpf1,
        guide_profile_revision: crispr::profile_revision(&crispr::cas12a())?,
        repeat_rna: REPEAT.replace('T', "U"),
        spacer_length: 23,
        repeat_before_each_spacer: true,
        terminal_repeat: TerminalRepeat::Absent,
        source_url: "https://static-content.springer.com/esm/art%3A10.1038%2Fnbt.3737/MediaObjects/41587_2017_BFnbt3737_MOESM25_ESM.pdf".into(),
        source_sha256: "0d922c9b63bc33ec247fad90e0470ebcfa321d3d1046333741710a833a0e9414".into(),
        source_top_oligos: vec![TOP1.into(), TOP2.into()],
        repeat_intervals_in_top_oligos: vec![
            vec![Interval { start: 27, end: 46 }],
            vec![Interval { start: 12, end: 31 }, Interval { start: 54, end: 73 }],
        ],
        citations: vec![
            Citation {
                url: "https://doi.org/10.1038/nbt.3737".into(),
                locator: "Corrected Fig.2a/b: AsCpf1 array-1,19nt DR/23nt guide; Methods: repeat then guide; Supplementary Tables2/3: exact guides and array1 top oligos".into(),
                scope: "Specific published architecture only. Top oligos start with a four-base cloning suffix; the full repeat is independently read from three internal indexed occurrences. Cloning overhangs, expression vector and terminator are not included. Final spacer has no appended terminal repeat".into(),
            },
            Citation {
                url: "https://doi.org/10.1038/nbt0217-178b".into(),
                locator: "Correction to the source article".into(),
                scope: "Use corrected source facts; no processing/editing efficiency or phenotype model imported".into(),
            },
        ],
    };
    for (oligo, intervals) in profile
        .source_top_oligos
        .iter()
        .zip(&profile.repeat_intervals_in_top_oligos)
    {
        for interval in intervals {
            if oligo.get(interval.start..interval.end) != Some(REPEAT) {
                return Err(bad("installed indexed repeat extraction changed"));
            }
        }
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
            return Err(bad("invalid array profile pin"));
        }
        let profile = installed()?;
        if self != &profile.pin {
            return Err(bad("unsupported or stale array architecture profile"));
        }
        Ok(profile)
    }
}
