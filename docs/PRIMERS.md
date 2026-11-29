# Primer analysis and design

Open **Primers** to analyze an oligo, inspect binding sites or design a pair.
Enter the annealing sequence and added 5′ tail separately. Ordered-oligo checks
include the tail; initial template-binding calculations use the annealing domain.
Changing the sequence, source or settings invalidates the displayed result.

## Chemistry and binding

Choose sodium-only nearest-neighbor thermodynamics or the independently
implemented mixed-ion correction, with explicit strand concentration, monovalent
ions, magnesium and dNTP settings. Concentration conventions and the admitted
conditions are retained with the result. Missing chemistry is not treated as zero.
Tm describes the selected duplex model; it is not a PCR success prediction or a
universal recommended annealing temperature. Unadmitted mismatch, modification
and solvent corrections remain unavailable.

Binding review scans both orientations, including circular-origin crossings.
It distinguishes certain matches, ambiguity, mismatches and the certain 3′ run.
A limited search does not establish that other binding sites are absent. Review
independently reconstructed PCR products before applying a pair.

## Hairpins, dimers and pools

**DNA hairpins and dimers** evaluates bounded, unbranched structures of concrete,
unmodified ordered DNA up to 200 bases, including tails. Add a partner primer or
use **Review structures** on a designed pair. Paired-base diagrams and signed
energy contributions explain retained results; source references are expandable.
An optional 3′ constraint restricts the structures considered.

The current energy profile applies only at 37 °C, 1 M NaCl, no magnesium, pH 7. These
reference energies are separate from the duplex-Tm reaction settings. Missing
parameters, incomplete searches and omitted traces have distinct notices.
Multibranch/coaxial structures, pseudoknots and other unadmitted contexts remain
unassessed; a retained minimum is not a global folding or structure-Tm claim.
Equal ordered DNA is treated as the same chemical species regardless of names.

Pool review uses the same energy evaluator and one shared budget across requested
hairpin/self/cross interactions. It retains unsupported or unsearched edges.
Intended roles do not hide cross-pair PCR products against the selected reference
roster; that roster does not establish genome-wide specificity.

## Pair design

Set the source window, allowed 5′ positions and annealing lengths for each primer,
or force a manual primer at an exact binding interval. Optional constraints cover
allowed/required/excluded binding regions, required product regions and junctions.
Product-size constraints explicitly choose template span or ordered product,
including added bases. Circular coordinates use an unwrapped window of at most
one source turn.

Results show binding positions, both product lengths, ranking and rejection/search
limits. Select a pair explicitly before using it for PCR or saving annotations.
Overlap/extension synthesis uses this same positional solver, with the required
fragment boundaries supplied by the preparation workflow.

## Reuse and exchange

**Save primer annotation** retains the ordered sequence, annealing domain, tail
and calculation context. Saved-primer reuse validates these fields and extracts
supported strand-oriented source locations; it does not silently correct an
intentional mismatch or infer an oligo from fuzzy geometry. Imported primer
references remain references until freshly checked.

MCP exposes analysis, constrained design, structure and pool tools using the same
native owners. `resolve_primer` returns a literal oligo from an immutable source
reference for explicit downstream analysis. Normal users use typed controls;
there is no manual JSON-to-AI workflow. Primer-order and annotated sequence
exports retain the distinct annealing/tail domains.

The implementation is original MIT Rust, with no Primer3 code, parameter files
or external scientific executable. Primary thermodynamics include
[SantaLucia 1998](https://doi.org/10.1073/pnas.95.4.1460) and
[Owczarzy 2008](https://doi.org/10.1021/bi702363u). The
[structure parameter notice](../crates/core/src/cloning/pcr/primers/thermodynamics/structure/NOTICE.md)
records admitted motif sources and coverage. Current new analysis/design source
awaits the connected native/WASM checks; see [implementation status](IMPLEMENTATION_STATUS.md).
