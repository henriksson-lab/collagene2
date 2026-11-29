use super::model::{Form, Stamp};
use collagene_core::{cloning::ligation::profiles, planning::plan::DesignPlan};

fn form() -> Form {
    Form::new(&DesignPlan {
        name: "one plan".into(),
        target_revision: "a".repeat(64),
        inputs: Vec::new(),
        steps: Vec::new(),
        standard: None,
    })
}
#[test]
fn joint_capture_rejects_source_epoch_plan_and_settings_changes() {
    let captured = Stamp {
        parent_revision: "b".repeat(64),
        epoch: 7,
        source_generation: 3,
        invalidation: 4,
        form: form(),
    };
    assert!(captured.validate(&captured).is_ok());
    let mut current = captured.clone();
    current.source_generation += 1;
    assert!(
        captured.validate(&current).is_err(),
        "equal DNA in another event must invalidate"
    );
    current = captured.clone();
    current.epoch += 1;
    assert!(captured.validate(&current).is_err());
    current = captured.clone();
    current.parent_revision = "c".repeat(64);
    assert!(captured.validate(&current).is_err());
    current = captured.clone();
    current.form.native_evaluations = "6".into();
    assert!(captured.validate(&current).is_err());
}
#[test]
fn explicit_joint_settings_preserve_shared_pcr_once_and_reject_duplicate_windows() {
    let mut form = form();
    let profile = profiles::list().unwrap().remove(0);
    let row = super::model::ReactionDraft {
        step: 2,
        enabled: true,
        profile_id: profile.profile.profile_id.clone(),
        weight_numerator: "2".into(),
        weight_denominator: "4".into(),
        windows: "1 -1 1".into(),
        reject_palindromes: false,
        distinct_reverse_complements: false,
        minimum_hamming: "0".into(),
    };
    form.reactions = vec![row.clone(), super::model::ReactionDraft { step: 4, ..row }];
    form.mutable = vec![(0, true), (1, false)];
    let settings = form.settings(&[profile.clone()]).unwrap();
    assert_eq!(settings.mutable_preparations, vec![0]);
    assert_eq!(settings.reactions.len(), 2);
    assert_eq!(settings.reactions[0].windows[0].min_shift, -1);
    assert_eq!(settings.reactions[1].assembly_step, 4);
    form.reactions[0].windows = "1 0 1\n1 -1 0".into();
    assert!(form.settings(&[profile.clone()]).is_err());
    form.reactions[0].enabled = false;
    form.reactions[0].windows = "x".repeat(4097);
    assert!(
        form.settings(&[profile]).is_err(),
        "disabled settings remain bounded"
    );
}
