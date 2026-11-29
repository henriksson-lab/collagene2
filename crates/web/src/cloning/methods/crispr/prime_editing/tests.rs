use super::model::{Form, Stamp};
use collagene_core::{
    formats,
    material::lineage::EventBinding,
    sequence::{
        crispr::{self, prime_editing as native},
        literal_edit::Edit,
        template::GuideBinding,
    },
};
fn stamp() -> Stamp {
    let molecule = formats::sequence::import_text(">source\nACGTACGTACGTACGTACGTTGGAACCGGTTAACC\n")
        .unwrap()
        .molecules
        .remove(0);
    let options = crispr::GuideOptions::default();
    let candidate = crispr::design_guides(&molecule, &options)
        .unwrap()
        .candidates
        .into_iter()
        .find(|guide| !guide.reverse && guide.guide_positions[0] == 0)
        .unwrap();
    let revision = molecule.revision();
    Stamp {
        source: EventBinding {
            document_id: "source".into(),
            event_id: "a".repeat(64),
            revision: revision.clone(),
        },
        target: EventBinding {
            document_id: "target".into(),
            event_id: "b".repeat(64),
            revision,
        },
        epoch: 1,
        guide: GuideBinding { options, candidate },
        edit: Edit {
            start: 20,
            delete_length: 1,
            replacement: "A".into(),
        },
        form: Form::default(),
    }
}
#[test]
fn prime_capture_keeps_equal_dna_events_target_edit_profile_and_lengths_distinct() {
    let original = stamp();
    original.validate(&original).unwrap();
    for index in 0..6 {
        let mut changed = original.clone();
        match index {
            0 => changed.source.event_id = "c".repeat(64),
            1 => changed.target.event_id = "d".repeat(64),
            2 => changed.epoch += 1,
            3 => changed.form.pbs = "8".into(),
            4 => changed.edit.replacement = "G".into(),
            _ => changed.form.profile_id = "other".into(),
        }
        assert!(original.validate(&changed).is_err());
    }
}
#[test]
fn prime_lengths_and_profile_are_operator_choices_without_recipe_defaults() {
    let mut stamp = stamp();
    let profiles = native::profiles().unwrap();
    assert!(stamp.request(&profiles).is_err());
    stamp.form.profile_id = profiles[0].pin.id.clone();
    stamp.form.pbs = "8".into();
    stamp.form.rtt = "10".into();
    stamp.form.homology = "5".into();
    let request = stamp.request(&profiles).unwrap();
    assert_eq!(
        (
            request.pbs_length,
            request.rtt_length,
            request.post_edit_homology
        ),
        (8, 10, 5)
    );
    stamp.form.pbs = "1".repeat(21);
    assert!(stamp.request(&profiles).is_err());
}
