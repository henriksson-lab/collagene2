# Conditional physical BP/LR exchange

Implementation admission, 29 November 2026. Native and WASM compilation, 107
distinct focused cases and the default 236-tool MCP stdio check pass.
[Execution and source evidence](physical-exchange-current-integration.json).
This note defines the model, not reaction efficacy.

The admitted lambda-derived geometry exchanges the forward 5′→3′ strand at the
left overlap boundary and its antiparallel partner at the right boundary.
The independent primary description identifies the seven-base overlap and both
exchange boundaries. [Tirumalai, Healey and Landy, 1997](https://pmc.ncbi.nlm.nih.gov/articles/PMC21009/).

The oriented primary diagrams were inspected directly: Hsu and Landy's Figure 1
marks 5′ ends, and Ross and Landy's Figure 5 shows nucleotide-level cut arrows.
Hsu and Landy's prose also calls the stagger 3′ protruding; that wording conflicts
with the oriented boundary interpretation and remains a documented inconsistency.
No publisher correction is asserted. [Hsu and Landy, 1984](https://pmc.ncbi.nlm.nih.gov/articles/PMC1965284/),
[Ross and Landy, 1983](https://pmc.ncbi.nlm.nih.gov/articles/PMC2211524/).

Our coordinate inference uses canonical overlap `[o,o+7)`: Top reference-axis
boundary `o`, Bottom reference-axis boundary `o+7`. Stored Bottom indices run in
the opposite direction, so its boundary is `L-o-7` in a paired length-`L` source.
A reverse hit both reflects coordinates and swaps strands. Source bases and
source boundaries use different transforms; circular spans must be normalized
to the same displayed product origin. Equal overlap letters cannot establish
which parent supplied an atom.

The implementation captures actual strand-source segments during the same graph
walk that creates the selected reference candidate. It retains every reciprocal
component. Private tracked state copies surviving positional modifications,
supported source nicks and termini; only actual completed-exchange bonds become
newly sealed bonds. Annotation co-sourcing remains feature correspondence and
does not replace physical DNA ancestry. There is no synthesis or modification
reset in this operation.

Only installed exact profile contexts are admitted. Substrates must satisfy the
represented paired extent, calls and crossover-continuity checks. Unsupported
ragged/mismatched crossover domains, unadmitted profiles and incomplete site
classification withhold physical products. Activity is a separate explicit
user hypothesis; there is no general methylation-tolerance rule, repair,
purification, probability, linking-number model or experimental-success claim.

Geometry selection binds ordered roles, actual Top DNA, topology and exchange
settings. Full source references, exact retained events/origins and reconstructed
strand states remain separately bound. This avoids a plan-hash cycle when an
upstream operation adds plan metadata. A geometry report or decoded physical
report cannot restore material authority.

Passing native fixtures check independently labelled atoms at both overlap
polarities, reciprocal conservation, circular origins, positional modifications,
supported exterior nicks, unsupported crossover chemistry, downstream DpnI
states and genuine saved-source replay. Source generations omitted by the user
remain wholly unknown, matching ordinary verifier input semantics.

Primary figures were inspected in scratch only. They are not distributed or
relicensed under the project's MIT license. Code and small factual coordinate
rules are independently implemented.
