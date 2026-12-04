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
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct LabSettings {
    pub pcr_polymerase: PcrPolymerase,
    pub ligase: Ligase,
    pub restriction_supplier: RestrictionSupplier,
    pub phosphatase: Phosphatase,
    pub kinase: Kinase,
}
impl LabSettings {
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
        use crate::cloning::ligation::tailing::TailingBase;
        use crate::planning::plan::{Operation, Source};
        if !self.pcr_polymerase.adds_a_overhang() {
            return Ok(());
        }
        for (index, step) in steps.iter().enumerate() {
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
    fn reagent_keys_roundtrip_and_missing_choices_are_not_defaulted() {
        for choice in PcrPolymerase::ALL {
            assert_eq!(PcrPolymerase::from_key(choice.key()), Some(*choice));
        }
        assert_eq!(PcrPolymerase::from_key("unknown"), None);
        assert!(serde_json::from_str::<LabSettings>("{}").is_err());
        let settings = LabSettings {
            pcr_polymerase: PcrPolymerase::KapaHiFiHotStartReadyMix,
            ..Default::default()
        };
        let encoded = postcard::to_allocvec(&settings).unwrap();
        assert_eq!(
            postcard::from_bytes::<LabSettings>(&encoded).unwrap(),
            settings
        );
    }
}
