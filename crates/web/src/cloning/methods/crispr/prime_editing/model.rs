use collagene_core::{
    material::lineage::EventBinding,
    sequence::{crispr::prime_editing as native, literal_edit::Edit, template::GuideBinding},
};
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Form {
    pub profile_id: String,
    pub pbs: String,
    pub rtt: String,
    pub homology: String,
    pub max_work: String,
}
impl Default for Form {
    fn default() -> Self {
        Self {
            profile_id: String::new(),
            pbs: String::new(),
            rtt: String::new(),
            homology: String::new(),
            max_work: native::MAX_WORK.to_string(),
        }
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stamp {
    pub source: EventBinding,
    pub target: EventBinding,
    pub epoch: u64,
    pub guide: GuideBinding,
    pub edit: Edit,
    pub form: Form,
}
impl Stamp {
    pub fn validate(&self, current: &Self) -> Result<(), String> {
        if self != current {
            return Err(
                "The source, target, guide or prime-guide settings changed. Assess again.".into(),
            );
        }
        Ok(())
    }
    pub fn request(&self, profiles: &[native::Profile]) -> Result<native::Request, String> {
        let number = |text: &str| -> Result<usize, String> {
            if text.is_empty() || text.len() > 20 || !text.bytes().all(|byte| byte.is_ascii_digit())
            {
                return Err(
                    "Enter explicit bounded whole numbers for PBS, RTT and homology.".into(),
                );
            }
            text.parse().map_err(|_| "Number exceeds its bound.".into())
        };
        if self.form.profile_id.len() > 128 {
            return Err("Profile identifier exceeds its bound.".into());
        }
        let profile = profiles
            .iter()
            .find(|profile| profile.pin.id == self.form.profile_id)
            .ok_or("Choose an exact installed prime-guide profile.")?;
        if self.source == self.target {
            return Err("Choose an independent target event.".into());
        }
        Ok(native::Request {
            source_revision: self.source.revision.clone(),
            intended_target_revision: self.target.revision.clone(),
            guide: self.guide.clone(),
            profile: profile.pin.clone(),
            edit: self.edit.clone(),
            pbs_length: number(&self.form.pbs)?,
            rtt_length: number(&self.form.rtt)?,
            post_edit_homology: number(&self.form.homology)?,
            limits: native::Limits {
                max_work: number(&self.form.max_work)?,
                max_report_bytes: native::MAX_REPORT_BYTES,
            },
        })
    }
}
