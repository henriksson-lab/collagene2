# Protein design, linked coding references and requested controls

These features pass native/WASM compilation and the connected321-case focused
batch. Graphical and installed-platform review remain pending.

## Protein fusion and coding candidates

Open **Biology → Protein design** on a protein document. Select retained protein
sources, specify ordered residue intervals and literal amino-acid linkers, and
choose whether to include a terminal stop. Repeated source intervals remain
separate occurrences, including their projected annotations.

Optionally request up to four coding variants with the existing uniform,
explicit or installed reference-host codon preferences. The installed observed
host profile is *E. coli* K-12 MG1655. Native translation and the independent
codon-constraint checker assess the candidates. Codon preferences do not predict
expression, folding or experimental success.

A result can be exported or opened as an exact source-bound sequence reference.
Opening retains the complete report and all original source parents. It does
not create a physical preparation or a verified cloning route.

MCP exposes `compile_protein_design` and `export_protein_design` using the same
native compiler. Source/workspace/options changes invalidate the captured result.

## Linked coding-sequence detail

For a protein created by a retained native translation, the antibody inspector
can display the original nucleotide source and actual codons for selected protein
intervals. The source highlight follows forward, reverse, joined and circular
source paths. TSV and FASTA exports preserve the selected reference coordinates.

The inspector reconstructs the stored translation policy and checks the current
protein against it. An unrelated protein with identical letters is not accepted
as translation ancestry. Frame/trailing bases and an omitted CDS terminal stop
remain explicit. Repeated coordinate paths are unavailable where the current
biological-path model cannot provide a unique inverse.

MCP exposes `inspect_linked_translation` with inspect/export actions.

## Explicit control-reference proposals

Inside the cloning-plan editor, expand **Control reference proposals**. Add each
requested comparison, then run **Propose requested controls**:

- The unmodified template of a selected PCR, including an actual earlier PCR
  product when that is the template.
- An input that the user declares to be assembly background, provided it
  contributes to the final route.
- An explicitly selected input or intermediate with a user-stated rationale.

One fresh native verification reconstructs the actual sources. An unavailable
product stays unavailable. Equivalent final-target references are reported;
requests for the same immutable source share one proposal. Different sources
are kept distinct even when their sequences happen to match. No factorial panel
or probability model is generated.

Export the complete review as JSON, TSV, HTML or PDF, or export one selected
control source as GenBank or FASTA. Export reconstructs and checks the same plan
and request again. These are sequence-reference proposals: a label such as
“positive control” cannot establish function, stock identity or a completed
preparation. Editing steps or source versions clears the queued comparisons so
an old step number cannot silently target another operation.

MCP exposes `propose_control_constructs` with inspect/export actions on an exact
saved plan reference. It does not modify the saved plan or source documents.
