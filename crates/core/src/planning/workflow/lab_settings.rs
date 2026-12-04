//! Shared reagent choices for one workflow. Only lightweight product identity
//! lives here; native lab-protocol generation owns mixes and cycling programs.
use serde::{Deserialize, Serialize};
macro_rules! choices {
    ($name:ident {$first:ident => ($first_key:literal,$first_label:literal),$($variant:ident => ($key:literal,$label:literal)),*$(,)?})=>{
        #[derive(Clone,Copy,Debug,PartialEq,Eq,Serialize,Deserialize)]
        #[cfg_attr(feature="json-schema", derive(schemars::JsonSchema))]
        pub enum $name {$first,$($variant),*}
        impl Default for $name {fn default()->Self {Self::$first}}
        impl $name {
            pub const ALL:&'static[Self]=&[Self::$first,$(Self::$variant),*];
            pub fn key(self)->&'static str {match self {Self::$first=>$first_key,$(Self::$variant=>$key),*}}
            pub fn label(self)->&'static str {match self {Self::$first=>$first_label,$(Self::$variant=>$label),*}}
            pub fn from_key(key:&str)->Option<Self> {match key {$first_key=>Some(Self::$first),$($key=>Some(Self::$variant),)*_=>None}}
        }
    };
}
choices! {PcrPolymerase {
    NebQ5MasterMix => ("neb-q5","NEB Q5 High-Fidelity 2× Master Mix"),
    NebQ5HotStartMasterMix => ("neb-q5-hot-start","NEB Q5 Hot Start High-Fidelity 2× Master Mix"),
    NebPhusionHfMasterMix => ("neb-phusion-hf","NEB Phusion High-Fidelity 2× Master Mix, HF"),
    ThermoPhusionHfMasterMix => ("thermo-phusion-hf","Thermo Fisher Phusion HF 2× Master Mix"),
    ThermoPlatinumSuperFiIIMasterMix => ("thermo-platinum-superfi-ii","Thermo Fisher Platinum SuperFi II 2× Master Mix"),
    ThermoDreamTaqMasterMix => ("thermo-dreamtaq","Thermo Fisher DreamTaq 2× PCR Master Mix (A-tailed)"),
    KapaHiFiHotStartReadyMix => ("kapa-hifi-hot-start","KAPA HiFi HotStart ReadyMix 2×")
}}
impl PcrPolymerase {
    pub fn adds_a_overhang(self) -> bool {
        matches!(self, Self::ThermoDreamTaqMasterMix)
    }
}
choices! {PcrCleanup {
    Standard => ("standard", "Purification"),
    GelExtraction => ("gel-extraction", "Gel purification"),
    DpnI => ("dpni", "DpnI treatment")
}}
choices! {Ligase {
    NebT4 => ("neb-t4","NEB T4 DNA Ligase"),
    ThermoT4 => ("thermo-t4","Thermo Fisher T4 DNA Ligase")
}}
choices! {RestrictionSupplier {
    Neb => ("neb","NEB"),
    ThermoFisher => ("thermo-fisher","Thermo Fisher")
}}
choices! {Kinase {
    NebT4 => ("neb-t4-pnk","NEB T4 Polynucleotide Kinase"),
    ThermoT4 => ("thermo-t4-pnk","Thermo Fisher T4 Polynucleotide Kinase")
}}
choices! {Phosphatase {
    NebQuickCip => ("neb-quick-cip","NEB Quick CIP"),
    ThermoFastAp => ("thermo-fastap","Thermo Fisher FastAP")
}}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct LabSettings {
    pub pcr_polymerase: PcrPolymerase,
    pub pcr_cleanup: PcrCleanup,
    pub primer_conditions: crate::cloning::pcr::primers::ThermoConditions,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    #[cfg_attr(
        feature = "json-schema",
        schemars(schema_with = "crate::encoding::schema::required_nullable::<String>")
    )]
    pub overlap_backbone: Option<String>,
    pub ligase: Ligase,
    pub restriction_supplier: RestrictionSupplier,
    pub phosphatase: Phosphatase,
    pub kinase: Kinase,
    #[serde(
        deserialize_with = "collagene_model::decode::bounded_vec::<_, AnnealingOverride, 256>"
    )]
    pub pcr_annealing: Vec<AnnealingOverride>,
}
/// An explicit setting for one template/oligo pair and selected polymerase.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct AnnealingOverride {
    pub binding_key: String,
    pub polymerase: PcrPolymerase,
    pub temperature_deci_c: i16,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AnnealingTemperature {
    pub deci_c: i16,
    pub estimated: bool,
    pub overridden: bool,
}
impl AnnealingTemperature {
    pub fn label(self) -> String {
        if self.deci_c % 10 == 0 {
            format!("{} °C", self.deci_c / 10)
        } else {
            format!("{:.1} °C", f64::from(self.deci_c) / 10.)
        }
    }
}
impl PcrPolymerase {
    pub fn calculator_url(self) -> Option<&'static str> {
        match self {
            Self::NebQ5MasterMix | Self::NebQ5HotStartMasterMix | Self::NebPhusionHfMasterMix => {
                Some("https://tmcalculator.neb.com/")
            }
            Self::ThermoPhusionHfMasterMix => Some("https://www.thermofisher.com/tmcalculator"),
            _ => None,
        }
    }
    fn estimated_annealing(self, paired: [(Option<f64>, usize); 2]) -> Option<(i16, bool)> {
        match self {
            Self::ThermoPlatinumSuperFiIIMasterMix => return Some((600, false)),
            Self::KapaHiFiHotStartReadyMix => return Some((650, false)),
            _ => (),
        }
        let [(Some(a), an), (Some(b), bn)] = paired else {
            return None;
        };
        if !a.is_finite() || !b.is_finite() {
            return None;
        }
        // Independent starting estimate using our SantaLucia Tm, not a
        // reproduction of the proprietary NEB calculator. SnapGene's published
        // guidance for Q5/Phusion is +6..12 C above modern duplex Tm; use +9 C,
        // or +6 C for <=20 nt (NEB's short-primer versus long-primer rule).
        let temperature = match self {
            Self::ThermoDreamTaqMasterMix => a.min(b) - 5.,
            _ => (a + if an <= 20 { 6. } else { 9. })
                .min(b + if bn <= 20 { 6. } else { 9. })
                .min(72.),
        };
        let value = temperature.round() * 10.;
        (200.0..=800.0)
            .contains(&value)
            .then_some((value as i16, true))
    }
}
impl LabSettings {
    pub fn annealing_key(
        source_revision: &str,
        forward: &str,
        reverse: &str,
        conditions: &crate::cloning::pcr::primers::ThermoConditions,
    ) -> Result<String, String> {
        conditions.validate().map_err(|error| error.to_string())?;
        let pair = if forward <= reverse {
            [forward, reverse]
        } else {
            [reverse, forward]
        };
        let mut hash = blake3::Hasher::new();
        for part in ["pcr-temperature-2", source_revision, pair[0], pair[1]] {
            hash.update(&(part.len() as u64).to_le_bytes());
            hash.update(part.as_bytes());
        }
        let chemistry = postcard::to_allocvec(conditions).map_err(|error| error.to_string())?;
        hash.update(&(chemistry.len() as u64).to_le_bytes());
        hash.update(&chemistry);
        Ok(hash.finalize().to_hex().to_string())
    }
    pub fn validate(&self) -> Result<(), String> {
        self.primer_conditions
            .validate()
            .map_err(|error| error.to_string())?;
        if self
            .overlap_backbone
            .as_ref()
            .is_some_and(|id| id.is_empty() || id.len() > 256)
        {
            return Err("Choose an existing backbone component.".into());
        }
        if self.pcr_annealing.len() > 256 {
            return Err("Too many PCR temperature settings.".into());
        }
        let mut keys = std::collections::BTreeSet::new();
        for entry in &self.pcr_annealing {
            if entry.binding_key.len() != 64
                || !entry
                    .binding_key
                    .bytes()
                    .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
                || !(200..=800).contains(&entry.temperature_deci_c)
                || !keys.insert((&entry.binding_key, entry.polymerase.key()))
            {
                return Err("Invalid PCR annealing temperature setting.".into());
            }
        }
        Ok(())
    }
    pub fn set_pcr_temperature(
        &mut self,
        key: String,
        temperature: Option<i16>,
    ) -> Result<(), String> {
        let mut settings = self.clone();
        settings
            .pcr_annealing
            .retain(|entry| entry.binding_key != key || entry.polymerase != self.pcr_polymerase);
        if let Some(temperature_deci_c) = temperature {
            settings.pcr_annealing.push(AnnealingOverride {
                binding_key: key,
                polymerase: self.pcr_polymerase,
                temperature_deci_c,
            });
        }
        settings.validate()?;
        *self = settings;
        Ok(())
    }
    pub fn pcr_temperature(
        &self,
        key: &str,
        paired: [(Option<f64>, usize); 2],
    ) -> Option<AnnealingTemperature> {
        if let Some(entry) = self
            .pcr_annealing
            .iter()
            .find(|entry| entry.binding_key == key && entry.polymerase == self.pcr_polymerase)
        {
            return Some(AnnealingTemperature {
                deci_c: entry.temperature_deci_c,
                estimated: false,
                overridden: true,
            });
        }
        self.pcr_polymerase
            .estimated_annealing(paired)
            .map(|(deci_c, estimated)| AnnealingTemperature {
                deci_c,
                estimated,
                overridden: false,
            })
    }

    pub fn validate_for_plan(
        &self,
        plan: &crate::planning::plan::DesignPlan,
    ) -> Result<(), String> {
        self.validate_for_steps(&plan.steps)
    }
    pub(super) fn validate_for_steps(
        &self,
        steps: &[crate::planning::plan::Operation],
    ) -> Result<(), String> {
        self.validate()?;
        use crate::cloning::ligation::tailing::TailingBase;
        use crate::planning::plan::{Operation, Source};
        if !self.pcr_polymerase.adds_a_overhang() {
            return Ok(());
        }
        for (index, step) in steps.iter().enumerate() {
            let preparation = match step {
                Operation::Topo { request, .. } | Operation::CheckedTopo { request, .. } => {
                    Some(&request.recipe)
                }
                Operation::TopoActions { request, .. } => Some(&request.preparation.recipe),
                _ => None,
            };
            if preparation.is_some_and(|recipe| recipe.materials.iter().any(|material| {
                matches!(material,crate::cloning::topo::MaterialRecipe::ExactPcr {tail,..} if *tail != Some(TailingBase::A))
            })) {
                return Err("DreamTaq adds A tails. Choose a proofreading polymerase for blunt TOPO PCR inserts.".into());
            }
            if !matches!(
                step,
                Operation::Pcr { .. } | Operation::PcrWithMismatches { .. }
            ) {
                continue;
            }
            let mut has_tail = false;
            for consumer in steps.iter().skip(index + 1).filter(|consumer| {
                consumer.sources().iter().any(
                    |source| matches!(source,Source::Step(source_index) if *source_index==index),
                )
            }) {
                if matches!(consumer,Operation::Tail3Prime {template:Source::Step(source_index),base:TailingBase::A} if *source_index==index)
                {
                    has_tail = true;
                } else {
                    return Err("DreamTaq adds A tails. Choose a proofreading polymerase for this blunt-PCR workflow.".into());
                }
            }
            if !has_tail {
                return Err("DreamTaq adds A tails. Declare A-tailed PCR products or choose a proofreading polymerase.".into());
            }
        }
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn annealing_overrides_are_bound_to_template_pair_and_polymerase() {
        let mut settings = LabSettings::default();
        let key =
            LabSettings::annealing_key("source-a", "ACGT", "TGCA", &settings.primer_conditions)
                .unwrap();
        assert_eq!(
            key,
            LabSettings::annealing_key("source-a", "TGCA", "ACGT", &settings.primer_conditions)
                .unwrap()
        );
        let paired = [(Some(55.2), 24), (Some(58.1), 24)];
        assert_eq!(settings.pcr_temperature(&key, paired).unwrap().deci_c, 640);
        settings
            .set_pcr_temperature(key.clone(), Some(635))
            .unwrap();
        assert_eq!(
            settings.pcr_temperature(&key, paired).unwrap().label(),
            "63.5 °C"
        );
        assert!(
            settings
                .set_pcr_temperature(key.clone(), Some(1000))
                .is_err()
        );
        assert_eq!(settings.pcr_temperature(&key, paired).unwrap().deci_c, 635);
        let mut other_conditions = settings.primer_conditions.clone();
        other_conditions.total_strand_molar *= 2.0;
        let chemistry_key =
            LabSettings::annealing_key("source-a", "ACGT", "TGCA", &other_conditions).unwrap();
        assert_ne!(chemistry_key, key);
        assert!(
            !settings
                .pcr_temperature(&chemistry_key, paired)
                .unwrap()
                .overridden
        );
        let changed =
            LabSettings::annealing_key("source-b", "ACGT", "TGCA", &settings.primer_conditions)
                .unwrap();
        assert!(
            !settings
                .pcr_temperature(&changed, paired)
                .unwrap()
                .overridden
        );
        settings.pcr_polymerase = PcrPolymerase::ThermoPlatinumSuperFiIIMasterMix;
        assert_eq!(
            settings
                .pcr_temperature(&key, [(None, 0); 2])
                .unwrap()
                .deci_c,
            600
        );
        settings.pcr_polymerase = PcrPolymerase::NebQ5MasterMix;
        settings.set_pcr_temperature(key.clone(), None).unwrap();
        assert!(settings.pcr_temperature(&key, [(None, 0); 2]).is_none());
        assert!(
            settings
                .pcr_temperature(&key, [(Some(f64::NAN), 20); 2])
                .is_none()
        );
    }
    #[test]
    fn reagent_keys_roundtrip_and_missing_choices_are_not_defaulted() {
        for choice in PcrPolymerase::ALL {
            assert_eq!(PcrPolymerase::from_key(choice.key()), Some(*choice));
        }
        assert_eq!(PcrPolymerase::from_key("unknown"), None);
        assert!(serde_json::from_str::<LabSettings>("{}").is_err());
        let settings = LabSettings {
            pcr_polymerase: PcrPolymerase::KapaHiFiHotStartReadyMix,
            pcr_cleanup: PcrCleanup::GelExtraction,
            ..Default::default()
        };
        let encoded = postcard::to_allocvec(&settings).unwrap();
        assert_eq!(
            postcard::from_bytes::<LabSettings>(&encoded).unwrap(),
            settings
        );
    }
}
