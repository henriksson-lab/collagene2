//! MCP assembly integration tests, grouped by biological responsibility.

mod actual_strand_intent_tools;
mod assembly_diagnostics_tools;
mod assembly_edit_intent_tools;
mod assembly_edited_primer_tools;
mod assembly_intent_tools;
mod assembly_junction_edit_tools;
mod assembly_junction_tools;
mod assembly_recipe_tools;
mod assembly_substitution_tools;
mod overlap_primer_design_tools;
mod primer_reuse_tools;
mod selective_junction_tools;

mod library_primer_tools;

mod hierarchical_fusion_tools;

#[path = "controls/mod.rs"]
mod control_construct_tools;
