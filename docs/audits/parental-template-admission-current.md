# Parental-template treatment: scientific admission boundary

Reviewed 29 November 2026. The current implementation adds positive-dependent
cleavage admission and same-execution parent/PCR advice. The physical inverse-PCR
path remains PCR → phosphorylation → circular ligation. Cleavage eligibility is
separate from physical template removal or purification. Validation evidence is
recorded separately from this scientific admission.

## Why ordinary restriction geometry is insufficient

DpnI has GATC recognition and nominal blunt cleavage between the middle bases.
It requires N6-adenine methylation. The ordinary checked-digest implementation
permits an otherwise unsupported identity on explicitly unmodified recognition
positions. Applying that shortcut to DpnI would invert its biology. The current catalogue
encodes an explicit positive requirement, evaluated before the unmodified shortcut.
Ordinary assumed-complete cleavage refuses that requirement; source-aware checked
cleavage uses the admitted actual-strand predicates.

Actual stored-strand calls, rather than source-host labels, must distinguish:

| Evidence at the paired adenines | Required handling |
| --- | --- |
| Both explicitly modified | Eligible under an admitted, source-specific profile; no completion claim |
| Both explicitly unmodified | Not a canonical substrate under that profile |
| Exactly one modified | Hemimethylated; retain conditional slower-cleavage evidence, without deterministic completion or categorical protection |
| Either unknown | Unresolved; no host-label substitution |

NEB documents hemimethylated cleavage as slower. Its stated ratio is not enough
to derive arbitrary time-dependent residual amounts. NEB and the historical
Thermo manual also disagree about overlapping CpG sensitivity; do not install
one generic rule that hides that difference. Exact overlapping-context rules
need source-specific admission, with unsupported contexts unresolved.

Primary references: [NEB DpnI product](https://www.neb.com/en/products/r0176-dpni),
[NEB hemimethylation FAQ](https://www.neb.com/en/faqs/will-dpni-cleave-hemimethylated-dna),
[Thermo MAN0012335 historical manual](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012335_DpnI_10_UuL_2500U_UG.pdf),
[Mierzejewska et al. 2014](https://doi.org/10.1093/nar/gku546),
[Siwek et al. 2012](https://doi.org/10.1093/nar/gks428).
These are source locators, not archived/authenticated experimental datasets.
Do not redistribute supplier prose or figures as MIT assets.

## Native workflow requirements

Bind the exact parental-template occurrence and the actual newly synthesized
PCR product through the same native operation execution. Equal sequence or a
name containing “PCR” does not establish that relationship. Preserve actual
stored-strand modifications and coordinates, including reverse/circular axes
and saved-material ancestry. Reuse the current plan, conditions, quantity and
protocol owners; do not create an auxiliary execution plan or infer chemistry
from imported report summaries.

The protocol must retain named parent/product, explicit assumptions, actual
site coordinates, scan completeness, eligible/hemi/unknown cases and potential
background. Fragmentation does not establish complete consumption, purification,
transformability or absence of parental colonies. Parent carryover can remain
an explicit named decoy in the existing screening owner; no concentration or
probability is invented.

The existing inverse-PCR controls handle primer design and physical product
reconstruction. One optional collapsed treatment section extends that workflow,
backed by the native model and reused in the general plan-result display.
The inspected official Benchling/Geneious help did not establish a dedicated
DpnI cleanup UI; that search limit is not evidence those products lack one.

## Required independent fixtures

Use equal-sequence duplexes with distinct actual paired methylation calls;
fully modified, hemi, unmodified and unknown remain distinguishable. Include
fresh-PCR parent/product binding, reverse/circular GATC, wrong same-DNA parent,
unsupported CpG context, ragged recognition, no-site versus capped scans, stale
profile/source pins, saved-material ancestry and HTML/PDF caveats. A literal
geometry oracle is `AAGATCTT`: GATC starts at 2, both nominal cut boundaries are
4, and the relevant aligned stored-strand adenines are each at index 3.

Runtime admission belongs to the current catalogue and positional predicate owners; this document alone grants no material authority.
