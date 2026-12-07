use super::*;
use collagene_core::formats::{geneious, sequence};
use collagene_model::Error;
fn basic() -> String {
    xml(&record(DEFAULT, "test", "ACGT", "linear", ""))
}
#[test]
fn crc_directory_closure_sizes_paths_and_advertised_expansion_are_admitted_before_decode() {
    let good = archive("t.geneious", &basic(), true, true);
    let end = good.len() - 22;
    let central = u32::from_le_bytes(good[end + 16..end + 20].try_into().unwrap()) as usize;
    let mut corrupt = good.clone();
    corrupt[central + 16] ^= 1;
    assert!(sequence::import_bytes(&corrupt).is_err());
    let mut huge = good.clone();
    huge[central + 24..central + 28].copy_from_slice(&((16u32 << 20) + 1).to_le_bytes());
    assert!(matches!(
        sequence::import_bytes(&huge),
        Err(Error::TooLarge)
    ));
    let mut hidden = good.clone();
    hidden.push(0);
    assert!(sequence::import_bytes(&hidden).is_err());
    assert!(sequence::import_bytes(&archive("../t.geneious", &basic(), false, false)).is_err());
    let mut encrypted = good.clone();
    encrypted[6] |= 1;
    encrypted[central + 8] |= 1;
    assert!(sequence::import_bytes(&encrypted).is_err());
    let mut multientry = good;
    multientry[end + 10..end + 12].copy_from_slice(&2u16.to_le_bytes());
    assert!(sequence::import_bytes(&multientry).is_err());
}
#[test]
fn positive_marker_versions_depth_entities_and_scalar_conflicts_cannot_fall_through() {
    for xml in [
        basic().replace("10.0.5", "99.0"),
        basic().replace("1.3-11", "1.3-12"),
        basic()
            .replace("<geneious ", "<unrelated ")
            .replace("</geneious>", "</unrelated>"),
        basic().replace(
            "<charSequence>ACGT</charSequence>",
            "<charSequence>ACGT</charSequence><charSequence>TTTT</charSequence>",
        ),
        basic().replace(
            "<charSequence>ACGT</charSequence>",
            "<charSequence>ACGT<!-- split -->TTTT</charSequence>",
        ),
        basic().replace(
            "<sequence_length>4</sequence_length>",
            "<sequence_length>3</sequence_length>",
        ),
        format!("<!DOCTYPE geneious [<!ENTITY x 'AAAA'>]>{}", basic()),
        format!(
            "<geneious version=\"10.0.5\">{}{}</geneious>",
            "<nested>".repeat(65),
            "</nested>".repeat(65)
        ),
    ] {
        assert!(sequence::import_bytes(&archive("t.geneious", &xml, true, false)).is_err());
    }
    let ordinary_zip = archive("manifest.json", "{\"internal_version\":0}", false, false);
    assert!(geneious::try_import(&ordinary_zip).unwrap().is_none());
    assert!(sequence::import_bytes(&ordinary_zip).is_err());
    let alien = xml(
        r#"<geneiousDocument class="UnknownProtein"><sequence>ACGT</sequence></geneiousDocument>"#,
    );
    assert!(sequence::import_bytes(&archive("t.geneious", &alien, true, true)).is_err());
}
#[test]
fn many_records_retain_a_single_original_container() {
    // One modest literal XML repeated across many models would amplify a full
    // per-record container attachment beyond the native report envelope.
    let records = record(DEFAULT, "small", "ACGT", "linear", "").repeat(240);
    let file = archive("large.geneious", &xml(&records), false, false);
    assert!(file.len() < 1 << 20);
    let report = sequence::import_bytes(&file).unwrap();
    assert_eq!(report.molecules.len(), 240);
    assert_eq!(report.sources.len(), 1);
    assert_eq!(report.sources.values().next().unwrap().bytes, file);
    report.validate_bounds().unwrap();
}
