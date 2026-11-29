//! MCP analysis integration tests, grouped by biological responsibility.

mod alignment_tools;
mod antibody_tools;
mod base_editing_tools;
mod codon_tools;
mod contig_tools;
mod crispr_tools;
mod design_checks;
mod dotplot_tools;
mod genome_tools;
mod ivt_linearization_tools;
mod ivt_tools;
mod methylation_tools;
mod protein_liability_tools;
mod read_alignment_tools;
mod rna_chemistry_tools;
mod scientific_tools;
mod sequence_similarity_tools;
mod structure_tools;
mod variant_tools;
#[path = "vector_class/mod.rs"]
mod vector_class_tools;

#[path = "causal_qc/mod.rs"]
mod causal_qc_tools;

#[path = "screening/mod.rs"]
mod screening_tools;

#[path = "design_consensus/mod.rs"]
mod design_consensus_tools;

#[path = "codon_library/mod.rs"]
mod codon_library_tools;

#[path = "prime_editing/mod.rs"]
mod prime_editing_tools;

#[path = "crispr_arrays/mod.rs"]
mod crispr_array_tools;

#[path = "linked_translation/mod.rs"]
mod linked_translation_tools;
#[path = "protein_design/mod.rs"]
mod protein_design_tools;
