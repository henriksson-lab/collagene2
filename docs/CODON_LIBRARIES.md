# Degenerate-codon library mixtures

Open **Codon design → Degenerate-codon library mixtures** on a DNA reference. Declare an exact coding path, the initial0/1/2 skipped bases and the genetic code. Coordinates can be copied from a CDS annotation, but the chosen coordinates, frame and code remain explicit assumptions. Joined and reverse paths use the native biological call order.

Add up to20 ordered codon positions with requested one-letter residues. Choose NNK, NNS,22c (NDT/VHG/TGG) or1–4 explicit IUPAC codon pools per position. A literal `*` requests a stop; stops are otherwise reported as extra residues. Declare the actual oligo window on the coding path and its output orientation. All source calls in this window must be concrete, and it must contain all three calls of every selected codon. Unselected ambiguity outside the window is outside the count scope.

**Assess finite library** reports exact distinct oligo-window DNA counts, selected-position residue signatures, missing/extra residues and selected-site stop/off-target counts. These are decimal strings, preserving large integers exactly. Stop tokens are retained in the signatures; this is not an enumeration of full-length protein products. No uniform pool frequencies, sampling, synthesis balance, expression or experimental success is assumed.

The panel offers bounded single-IUPAC-codon alternatives from the3375-pattern domain, ordered by missing targets, extra residues, codon count and pattern text. Choosing an alternative updates only that explicit position and requires reassessment. Incomplete search is visible and is not a whole-library optimum.

Mixture oligos are the actual source-window designs, not an enumeration of all concrete molecules. Equal pattern templates export once while retaining their original pool memberships. Overlapping different templates remain separate; their shared concrete DNA is counted once. The output roster is capped independently at512 oligos; exceeding it retains the counts and refuses an incomplete order. Requested expansion-membership overflow is refused before output allocation.

Download full JSON or spreadsheet-safe CSV/TSV. Generated tables use **SequenceDesign** purpose and carry no Primer, annealing domain or `primer_bind` annotation. In the oligo import panel, explicitly choose **Sequence design / mixture; annealing unassessed** and map only the ordered sequence. Keep the collection without opening primer documents. Standard primer imports explicitly use **Primer** purpose. Current oligo collections are schema2 /`oligo-table-v2`; superseded internal collections are rejected.

Source-event/revision, epoch, coding choices and window changes invalidate the current report and export. This workflow creates sequence designs and documentary artifacts; it does not reconstruct physical stock or prove that a degenerate oligo anneals in PCR.

The22c factual scheme follows [Kille et al.](https://doi.org/10.1021/sb300037w). The single-codon enumeration domain is described by [Jacobs et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4357694/). The implementation is independently written; no upstream program, paper assets or third-party runtime is shipped. This batch does not reproduce SwiftLib's multi-position optimization.

Implementation and fixtures are source-complete in scratch; native/WASM/SDK execution and visual acceptance remain pending parent integration.
