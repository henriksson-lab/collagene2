# Antibody numbering implementation

`collagene-antibody-numbering` is an independently implemented MIT Rust/WASM
module for explicit position labels, bounded profile alignment and source-bound
conditional antibody/TCR tracks. Numbering and region definitions are selected
independently. Current source includes human IG IMGT, Kabat1991, Chothia1997,
Martin2008 and finite AHo2001 numbering, with independently selected IMGT, Kabat,
canonical-chart Chothia, North2011 or AbM regions. Exact installed mouse IG scopes
also admit the finite mouse-applicable Kabat/Chothia/North rules. Other installed
IG species and human/mouse TCR retain IMGT numbering/regions. AHo structural and
class-specific anchors require their actual primary evidence; unresolved sections
remain explicit. Unsupported choices refuse analysis.

The expanded source batch passes native/WASM compilation and321 focused cases
across the connected workflows. [Current evidence](audits/connected-workflows-current-integration.json). The previous
reference/track and multi-row checkpoint passed native/WASM compilation,
124 focused cases and the247-tool memory-only stdio check. See
[execution evidence](audits/reference-tracks-current-integration.json) for exact
source/binary identities and limits; this does not establish graphical acceptance.
Conditional germline correspondence does not certify receptor identity, biological
function, complete rearranged domains or independently calibrated numbering.

## Reference selection and model identity

`domain_candidates::Options.references` contains one current
`v_mapping::ReferenceSelection { corpus: CorpusPin, loci }`. The exact pin includes
an installed corpus ID, edition and content hash. The nonempty distinct locus list
must belong to that corpus. Taxonomy, strain/cohort and source functionality remain
descriptive metadata. Matching never predicts or silently changes those choices.

| Installed scope | Retained V / J records | Data terms |
| --- | --- | --- |
| Human IG heavy/kappa/lambda, OGRDB G00060.10/G00061.5/G00062.4 | 354 / 23 | CC0 |
| Mouse C57BL/6 IGH, OGRDB v5 | 95 / 4 | CC0 |
| Mouse exact C57BL/6J lambda V plus provider all-strain lambda J | 3 / 6 | CC0 |
| Human TCR alpha/beta/gamma/delta, IMGT 202643-4 | 344 / 87 | CC BY 4.0 |
| Mouse TCR alpha/beta/gamma/delta, IMGT 202643-4, mixed strains | 356 / 65 | CC BY 4.0 |
| Rhesus lambda, OGRDB v2 | 398 / 14 | CC0 |
| Rat IG heavy/kappa/lambda, IMGT 202643-4 | 329 / 12 | CC BY 4.0 |
| Rabbit IG heavy/kappa/lambda, IMGT 202643-4 | 134 / 25 | CC BY 4.0 |
| Pig IG heavy/kappa/lambda, IMGT 202643-4 | 64 / 19 | CC BY 4.0 |
| Mouse exact M. musculus IG heavy/kappa/lambda, IMGT 202643-4 | 644 / 21 | CC BY 4.0 |
| Alpaca IG heavy only, IMGT 202643-4 | 74 / 6 | CC BY 4.0 |
| Rhesus IG heavy/kappa/lambda, IMGT 202643-4 | 400 / 22 | CC BY 4.0 |

These are retained data counts, not counts of canonical model-training alleles.
Atypical anchors and exact inclusion/exclusion reasons remain documentary facts.
Provider ORF/function annotations are independent of coding/coordinate eligibility
and are not expression/activity predictions. A mixed-strain mouse TCR corpus is
not a C57BL/6J corpus; shared TRAV/DV sequences do not establish alpha versus delta.
The exact mouse IG scope excludes foreign-species records from its downloaded raw
files. Allele labels are not unique record identities: accession and allele remain
bound together. Complete required prefixes may be retained when later3′ sequence
is partial; missing5′ occupancy is not reconstructed. Alpaca IGH alone does not
establish a VHH, function or a complete rearranged domain.

`references::installed()` exposes the finite registry. `references::load(&CorpusPin)`
requires the exact installed identity; imported reports cannot register references.
Immutable validated corpora, pins, summaries and diagnostics are cached. Imported
owned corpus values still require structural validation. No executable or network
lookup occurs at runtime.

V references carry explicit ordered named IMGT positions, one codon and protein
symbol per column. Mouse TRA/TRD positions 8A and 84A are not substituted with raw
column ordinals. J references retain actual complete codons, including position129
where supported; terminal partial codons remain unnumbered. Original source
headers, source coordinates, hashes, omissions and J-phase interpretation stay
attached. Data-specific attribution and terms remain separate from MIT code.

Models and reports bind the selected corpus/loci, native rules, integer scoring,
limits, exact source/event or alignment row, and workspace epoch. Current engines
are reference corpus5, V mapping7, V/J candidates7, domain tracks12, numbering
windows2 and alignment wrapper11. The worker wire schema is156. Superseded internal
versions are rejected directly; there is one current representation.

## Protein and alignment display

Analysis/reference/numbering controls remain collapsed in the existing Biology
and alignment inspectors. Supported intervals and alternative overlapping
candidates retain exact source coordinates; they are not certified separate domains.
The selected candidate controls detailed numbering, regions and diagnostics.

The alignment viewer can retain analyses for multiple rows at once. Every row keeps
its own reference scope, numbering, region definition, candidate and visibility.
A global visibility control hides or shows the collection. Changing focus or
analysis settings does not reinterpret other rows. Changing the actual alignment
revision or workspace clears the collection. Retention is bounded to32 rows and
128,000 track residues; source admission is atomic. Only visible cells are drawn,
with distinct residue and numbering lines. Gaps receive no numbering labels; the
focused-cell readout exposes exact labels when spacing hides some on the canvas.

## Region and track export

Protein and focused-row inspectors export supported intervals or CDR1/2/3 as
rectangular numbered-residue TSV, ungapped protein FASTA or colored HTML. The
alignment's retained-track inspector exports visible rows together in alignment
order, retaining each row's selected candidate. TSV has one header; FASTA record
IDs distinguish source bindings; HTML has one document with separate row sections.
No failed row is silently skipped. Unresolved CDR boundaries refuse complete-region
export, while partial supported-interval assignments remain blank.

The shared core exporter checks the exact document event or alignment revision/row,
source letters, actual gap map, scientific context, references and rules without
rerunning alignment. It does not promote imported reports into fresh scientific
proof. Alignment columns and protein coordinates remain distinct; nucleotide
coordinates are not invented from protein-only sources. Exports enforce an8MiB
ceiling while writing and escape markup, opaque FASTA metadata and spreadsheet
fields. Row retention and exports are read-only projections of local analysis.

For a genuinely retained native translation, linked detail reconstructs the exact
translation policy and source event before exposing nucleotide/codon coordinates.
Reverse, joined and circular reference paths retain their actual coordinates;
frame/trailing bases and an omitted CDS stop stay explicit. Matching protein
letters or metadata alone cannot supply that ancestry. See
[linked coding detail](PROTEIN_DESIGN_AND_CONTROLS.md#linked-coding-sequence-detail).

## Labels and conditional CDR3 allocation

A `Position` retains an integer number and an explicit insertion kind: none,
uppercase letters or a positive decimal insertion index. Labels such as `111.1`
and `111.10` remain distinct. Decimal suffixes are indices, never floating-point
fractions. Syntax parsing is strict and cannot certify a numbering scheme or a
biological position. It rejects leading-zero aliases, lowercase insertion letters,
zero decimal indices and malformed labels. No generic ordering is supplied:
source order must follow the actual scheme, not lexical or floating-point sorting.

`imgt_cdr3_positions` follows the published [IMGT CDR3 correspondence chart](https://www.imgt.org/IMGTScientificChart/Numbering/CDR3-IMGTgaps.html).
For shorter loops it leaves the specified central gaps. Longer loops receive
alternating extra positions on the 112 and 111 sides; source order traverses the
111 insertions upward and the 112 insertions downward. The supported length range
is 2–2,048 residues as a resource-bounded rule allocator, not a claim that every
such loop is biologically realizable. This function does not renumber other loops
or translate labels between schemes.

`number_anchored_imgt_cdr3` takes an exact immutable protein source and explicitly
provided zero-based Cys/J-anchor coordinates with provenance. It checks literal C
and F/W-G-X-G anchor context, source bounds, loop stops and length, then allocates
labels to the intervening source residues. The flanking anchors are excluded from
the CDR3 residue list. Ambiguous conserved anchor identities refuse. This is
conditional on the user's anchor interpretation: those letters alone cannot prove
that the positions are actual IMGT 104/118 or that an antibody/domain exists.

Source, anchor assumptions, rule data and results remain bound together. The
streaming source hash matches the shared molecule revision; source annotation
changes also invalidate prior contexts. `ConditionalCdr3::validate_for` reconstructs
from independently supplied source and anchors. Current engine is
`antibody-numbering-1`, with no older internal reader. The conditional source
profile is capped at 2,000 residues and uses the shared model/text/location bounds.

## Full-domain scientific requirements

Numbering, domain classification and CDR definitions are separate layers. An
automatic detector must derive candidate variable-domain alignments against
explicit independently checked references, preserve ambiguous/partial outcomes,
and assign actual labels before deriving regions. It must support the accepted
scheme/chain/species scope, independently verify assignments and expose the
numbering/region tracks on proteins and alignments. Raw residue offsets and motif
matches cannot replace these requirements.

The [IMGT chart](https://www.imgt.org/IMGTScientificChart/Numbering/IMGTIGVLsuperfamily.html)
also warns that some cross-numbering correspondences cannot be converted
automatically. CDR1/2 positioning has additional context-specific rules; the
CDR3 allocator must not be reused as an unverified general loop-numbering rule.
Future reference manifests must retain source bytes/hashes, explicit numbering
scheme evidence, authorship and dataset terms. Depositor residue numbers alone
will not be assumed to be Kabat, Chothia or IMGT numbering.

The [wwPDB archive policy](https://www.rcsb.org/pages/policies) provides a CC0
source for future structure-derived fixtures. That policy applies to archive
data, not every integrated external annotation. Only the explicitly attributed selected reference data are bundled; no IMGT tool code or trained model is included. The human
reference corpus below uses separately attributed CC0 OGRDB data; conditional
anchor-rule fixtures remain entirely authored examples.

Four native fixture groups and the optional-schema WASM check pass. Fixtures
include literal published loop allocations, distinct long insertion labels,
a 2–2,048 length/uniqueness/boundary sweep, source/provenance/report tampering,
resolved and unresolved anchors, interrupted loops and resource/coordinate refusal.
These are not evidence of automatic detection, full-domain numbering or integrated
GUI/platform acceptance.

## Profile-alignment kernel

`profile::align` performs bounded semiglobal affine alignment against a declared
integer-scoring profile. Source flanks are free; the whole profile must be consumed.
Match, deletion and insertion states have explicit transitions, with no direct
insertion/deletion edges. Required match states cannot be deleted, and insertion
permission is specified after each model state. Stops block emitting states; a
new alignment may start after a stop. The profile must have at least one required
state, avoiding empty all-deletion matches.

The native profile version is 1 and kernel engine is
`antibody-profile-alignment-1`. Emission columns use the shared 22-residue ordering
in `collagene-model`. Null forbids an emission; finite weights and nonpositive
affine gap costs are bounded integers. No unvalidated third-party trained profile
is bundled. A profile name/provenance string does not certify its biological
calibration or provide a numbering scheme.

B/Z/J/X alternatives come from the shared molecular model, also used by liability
screening. The engine computes a conservative lower bound on the best score using
minimum emission scores, and an upper bound using maximum scores. The lower bound
need not be tight; absent lower paths can coexist with possible upper paths. The
upper bound is attainable across residue assignments. Threshold status describes
only these score bounds under the supplied model, not antibody identity or a
numbering certificate. Neither probabilities nor biological risk scores are emitted.

Each bound retains a deterministic representative state path with original source
and model indices, plus an explicit flag for multiple optimal paths. A tied
representative must not be silently promoted to a unique numbering map. Endpoint
ties choose the earliest source end; state ties choose match, deletion, insertion
order. Insertions and deletions remain in the path instead of disappearing into
an offset. Full automatic numbering still needs validated profiles, classification,
path-to-label rules, ambiguity handling and independent biological fixtures.

Profiles are limited to 512 match states, sources to 2,000 positions and the
caller-selected grid budget to two million cells. Every cell holds three states;
the same bounded matrix is reused for both bounds. Emissions are cached by input
symbol. Cancellation produces an error rather than a partial successful report.
Source, complete profile, algorithm/topology interpretation and limits bind the
report; `profile::Report::validate_for` reconstructs all scores, paths and tie flags.
It validates computation under the profile, not the model's biological accuracy.

Five additional native fixture groups check explicit affine paths, required and
optional states, tied endpoints, stop barriers, thresholds, impossible emissions,
ambiguity bounds, current-version/budget checks, cancellation and report tampering.
An independent recursive path-language oracle covers all 340 canonical inputs of
lengths 1–4 for three small profiles (1,020 comparisons); concrete residue expansion
checks ambiguous score bounds. Together with the four numbering and seven affected
liability fixtures, 16 native cases pass. Optional-schema WASM checks cover both
consumers of the shared amino-acid alternatives.


## Embedded human V/J references

The `references` module loads a version-pinned CC0 corpus from OGRDB releases
G00060 v10, G00061 v5 and G00062 v4. It retains 354 provider-annotated functional
human V alleles: 194 heavy, 74 kappa and 86 lambda. Explicit provider IMGT labels
cover positions 1–104. Aligned nucleotides, derived protein columns, allele/source
identity, CDR1/2 boundaries and complete inclusion/exclusion accounting travel
together. Gaps are preserved; six alleles with atypical conserved cysteines remain
present and flagged. They must not be silently corrected or admitted as canonical
conserved-anchor references.

The source API responses are pinned by SHA-256. An authored generator verifies
source identity, frame, codon gaps, prefix agreement and label/CDR agreement.
Runtime loading performs no network or executable calls. Current corpus version5 rejects
unsupported internal versions; its content revision binds the complete retained
reference data and source/exclusion metadata. Native structural validation checks
columns, identities, source ownership and region agreement. A separate integration
fixture checks every generated protein against the existing Rust translation
engine, independently of the Python generator's codon dictionary.

These are germline reference facts. Unlabeled V CDR3 tails are excluded; there is no
rearranged CDR3, query-domain assignment, nonhuman coverage, Kabat/Chothia correspondence
or calibrated classification model in this corpus. Reference metadata is distinct
from an automatic query-domain assignment. Automatic detection still requires
profile construction/calibration, ambiguity and alternative-domain handling,
numbering reconstruction and independent biological validation, followed by the
worker/MCP/protein/alignment tracks. The corpus does not complete those gates.

[Source attribution, license and rebuild instructions](../crates/antibody-numbering/data/ogrdb-human-vj/ATTRIBUTION.md)
· [Provider content license](https://ogrdb.airr-community.org/render_page/licensing_statement.html)
· [AIRR numbering/delineation contract](https://docs.airr-community.org/en/latest/datarep/germline.html).

## Query-to-reference V-prefix mapping

`v_mapping::models` constructs models for the explicitly selected corpus and loci.
The full human selection has heavy, kappa and lambda models from its pinned corpus. The six atypical Cys23/Cys104 alleles are
excluded from this canonical-anchor modeling policy, with their identities
retained. The other 348 alleles yield 140, 60 and 72 distinct aligned protein
sequences, respectively. Identical protein sequences count once, irrespective of
how many synonymous alleles encode them. This is reference-sequence weighting,
not an estimate of repertoire abundance or a biological prior.

Each populated column retains its actual provider position. All-gap columns
have no emitting model state and stay explicit as omitted reference positions;
subsequent positions are not renumbered. Per-column counts include gaps and every
residue. For an observed residue, the integer score is `observed_reward +
floor(frequency_bonus * count / occupied_sequences)`; unobserved residues receive
the separately declared penalty. Required Cys23/Cys104 states emit only C. Other
populated states permit deletions and insertions according to the affine kernel.
These are authored heuristic scores, not trained likelihoods or calibrated
antibody evidence. Callers supply all weights and their score threshold explicitly.

`v_mapping::map_query` searches each selected locus independently at every
full-profile source endpoint. It does not select a chain or species by comparing scores from
differently sized profiles. Above the declared score filter, a unique path at an
endpoint through a fully resolved query can
produce candidate reference correspondences, deleted model positions and query
insertion indices. Inserted residues receive no invented numbering labels. Any
ambiguous residue anywhere in the source conservatively withholds the projection;
tied optimal paths at that endpoint also withhold it. Distinct endpoints remain
separate candidates. Alignment bounds and paths remain available
for inspection. Even a unique, high-scoring correspondence does not certify an
antibody, complete domain, actual IMGT numbering or a CDR/framework assignment.
The current model is not an independently calibrated domain detector.

Model construction, corpus identity, explicit scoring, profile-engine semantics,
source revision and limits bind the mapping report. Model validation reconstructs
from the current embedded corpus; report validation reconstructs every alignment
and projection. The cell budget covers all selected model grids together, not a separate
reuse of the caller's full budget per locus. Cancellation never returns a partial
successful report. Source and per-model bounds remain those of the native kernel.

Native fixtures check independent literal reference counts and missing columns,
real V-prefix source anchors, all-locus evidence, duplicate best matches,
ambiguity, declared thresholds, budgets, cancellation and tampering. This does not
replace independent biological calibration and full-domain scheme validation.
Validated full-domain assignment, accepted alternative schemes and nonhuman scope,
alternative-domain handling, region derivation and application tracks remain open.


## J/FR4 reference facts

The installed human IG corpus retains all23 provider-annotated functional human J
alleles from the pinned releases (7 IGH, 7 IGK, 9 IGL). Original sequence, coding
interval, coding DNA and raw provider frame/anchor values survive the transform.
For these OGRDB responses, the conserved anchor is verified as a coding-sequence
offset and its phase agrees with the complete-codon start. This is an explicitly
checked provider-specific convention, not a generic AIRR import rule.

Complete codons starting at the conserved W/F yield FR4 reference proteins. The
canonical motif is checked against the original DNA translation. Labels start at
published IMGT position 118 and run sequentially across complete codons: through
128 for these heavy references, 127 for these light references. These J labels
are authored rule-derived facts, not provider-supplied per-column labels. The
terminal one-nucleotide partial codon remains separate and untranslated; it is
not assigned an FR4 amino acid or combined with invented constant-region bases.
[IMGT FR4 definition](https://www.imgt.org/IMGTeducation/Tutorials/3Dstructure/_UK/DOMAINs/fleches.html)
· [Coding/splice boundary](https://imgt.org/IMGTScientificChart/Numbering/IMGTnumberingCR.html).

The single current corpus representation is version5 / engine
`antibody-reference-corpus-5`. Old internal versions are rejected. V-reference
models and tests consume the updated corpus directly; there is no V-only adapter
or fallback. Counts and source-exclusion ledgers cover V and J separately. Native
fixtures check every J translation with the existing Rust engine, including the
retained untranslated nucleotide, and refuse invalid raw coordinates, anchor
phases, label extents and terminal metadata.

These are J reference facts. The conditional pairing section below connects them
to query V paths. Full scheme validation/calibration, alternative-domain handling
and worker/MCP/application tracks remain required.


## Bounded endpoint search

`profile::align_endpoints` returns the best full-profile alignment **at each source
end** that meets the declared attainable-score threshold. It uses the same matrix
fill, transitions and traceback as the general single-best query. A single matrix
is reused for upper and lower bounds; traceback retention does not require one
matrix per endpoint. Candidate endpoints are retained in ascending source order.
Reachable and score-qualified endpoint counts cover the whole input even after
the retention cap is reached. A zero cap requests counts only. A truncated result
must not be interpreted as absence of additional qualifying endpoints.

The endpoint engine is `antibody-profile-endpoints-2`, with at most 128 retained
endpoints per profile. Each endpoint has its own score bounds, source/model path
and tied-path flag. Repeated independent sequence blocks therefore retain separate
endpoints. Multiple optimal starts or state paths **at the same end** remain tied;
they are not exhaustively enumerated. This mode also does not enumerate suboptimal
starts at a shared endpoint. Its counts describe score-qualified endpoints, not
biologically confirmed domains or all possible numbering assignments.

V mapping now uses engine `antibody-v-reference-mapping-7`. Its former single-best
representation is replaced directly: one endpoint report per locus and explicitly
end-bound projections. The caller supplies an aggregate grid-cell budget and a
per-locus retention cap. Counts, truncation, thresholds and exact model/source
context survive report validation. Unsupported mapping engines reject without
an adapter or fallback. Biological calibration, full-domain numbering and region
derivation, accepted scheme/species coverage and worker/MCP/application tracks
remain open.

Native endpoint fixtures compare all 1,020 small input/profile pairs at every
source end against independent complete path enumeration, including terminal
insertions and deletion paths. They also check concrete ambiguity bounds,
thresholded and counts-only results, retention limits, reconstruction and
cancellation. Tandem real-reference V-prefix fixtures retain both endpoints and
exercise truncation without turning duplicate blocks into an unreported global tie.


## Conditional V/J candidates and CDR3 reconstruction

`domain_candidates::find_candidates` connects retained V endpoints with an
invariant terminal C104 anchor to downstream complete FR4 windows in the same human locus profile.
Callers explicitly declare V scoring, CDR3 length limits and an FR4 substitution
budget (0–3). No J indels or partial FR4 tails are accepted by this finite profile.
The locus-specific W/F anchor and G119/G121 motif positions remain literal, even
when substitutions elsewhere are permitted. Stop-containing loops/tails refuse.

Identical FR4 protein references are grouped with every original allele ID.
Different allowed reference tails at one source interval remain explicit J-match
alternatives with source-indexed substitutions. Different downstream J starts
remain separate candidate intervals; the algorithm does not select a closest J
sequence or one preferred domain. Every retained candidate receives conditional
IMGT CDR3 labels from the existing published-rule allocator and sequential FR4
labels from the actual query residues. V correspondence gaps/unassigned residues
remain in the linked V evidence; they do not acquire invented labels. Repeated
hashing of the full immutable source is avoided during loop allocation.

Search counts are scoped to retained endpoints with an invariant C104 anchor.
Ambiguous sources withhold that anchor and are reported as blocked. Tied internal
V positions remain unprojected, but their fixed terminal anchor permits conditional
CDR3 pairing; each candidate retains its V projection issue. V endpoints without a
qualifying complete J window remain listed. The output independently reports V
retention truncation and pair retention truncation. A zero pair-retention cap still
counts all qualifying intervals in the retained-anchor scope. A zero V cap searches no
V/J pairs and retains the V truncation flag, rather than claiming global absence.
The algorithm does not enumerate suboptimal V paths or infer omitted endpoints.

At most 64 candidate payloads and two million complete-FR4 scan windows are
allowed; callers can choose smaller limits. Exceeding work bounds or cancellation
returns an error, never a partial successful report. Native engine
`antibody-vj-candidates-7` binds the exact source, current V/reference/endpoint and
CDR3-rule engines, options and limits. Report reconstruction checks all candidates,
coordinates, loop labels, FR4 residues, J alternatives, counts and truncation flags.

Fixtures use authored joins of attributed CC0 reference prefixes/tails, not
naturally observed biological rearrangements. They cover heavy/kappa/lambda
profiles, tandem constructs, identical-tail allele groups, competing J sites,
substitutions, scope/stop/partial-tail refusal, bounded/counts-only retention,
source tampering and cancellation. They validate conditional reconstruction,
not biological detector accuracy. Independent biological calibration, complete
scheme/region assignment and application integration remain required.


## Invariant anchors and external assessment

A required, non-insertable final V model state represents C104 and emits only C.
At a fixed source endpoint every state path therefore assigns the same source
residue to this terminal reference position, even if internal paths tie. The
current mapper validates this topology and retains the C104 match among
`invariant_correspondences`, independently of its full projection. Tied V paths still receive no invented unique V-position
map. Conditional V/J pairing can use the invariant anchor while retaining
`v_projection_issue`; its `representative_v_start` explicitly describes the stored
representative rather than proving a unique domain start.

The development assessment panel contains 30 deposited whole protein chains from
13 included RCSB entries, with 12 antibody-chain and 18 non-antibody identities fixed before
algorithm inspection. It excludes four explicitly recorded short/ambiguous
entities. Antibody controls include real human/humanized Fabs and intact IgG;
non-antibody controls include TCR, MHC, CD4/CD8, beta-2 microglobulin and other
proteins. Only archival sequence/molecule facts are retained; third-party numbering
annotations are not copied. This is a chain-identity assessment, not independent
residue-level numbering truth or population-wide calibration.

The initial run found four antibody chains without candidates because internal
V ties unnecessarily blocked the fixed C104 anchor. The current anchor evidence
separates that ambiguity from conditional loop reconstruction. Native regression
fixtures retain the V tie and check the independently sourced sequence case,
source anchor binding and reconstructed CDR3. Broader biological calibration and
complete scheme/region validation remain required.

[Panel attribution, source manifest and reproduction](../crates/antibody-numbering/data/rcsb-assessment/ATTRIBUTION.md).


The assessed options retain V weights 5/8/−6, affine gaps −12/−2, minimum V score
300 and CDR3 lengths 2–60. Only the declared FR4 substitution allowance varies.
Observed with candidate engine 2 / V-mapping engine 4 on this fixed panel:

| Allowed FR4 substitutions | Antibody chains with a matching chain-class candidate | Non-antibody chains with candidates |
| --- | --- | --- |
| 0 | 10 of 12 | 0 of 18 |
| 1 | 12 of 12 | 0 of 18 |
| 3 | 12 of 12 | 0 of 18 |

The exact-tail profile misses both 1HZH chains; their observed FR4 sequences differ
from the reference tails. No V or pair retention cap is reached in these runs.
The current query-loop batch passes all 14 selected native cases and focused
optional-schema WASM checks,
including source-bound invariant-anchor and observed-sequence regressions. These
results do not validate lambda detection, nonhuman coverage, arbitrary mutation
loads or residue-level numbering. The panel is small, deliberately selected and
contains related sequences; it is not a population performance estimate.


## Invariants over every optimal path

The endpoint kernel now stores all tied predecessor states in the dynamic-
programming graph. A bounded backward traversal visits the optimal-state union;
a model position is invariant only when every optimal path matches it to the same
source index and no optimal path deletes it. The deterministic representative and
its tie flag remain available separately. This computes exact intersections of
path correspondences, not a chosen path with an ambiguity label removed.

Invariant summaries are withheld for residue-ambiguous sources: the graph of an
upper score bound alone cannot prove correspondence over every possible residue
assignment. The independent `max_trace_states` budget limits graph states across
all retained endpoints and, in V mapping, across all three loci. At most two million
states may be visited. Budget exhaustion or cancellation returns an error; a
counts-only request needs no invariant trace work. The report retains exact work
counts and binds the budget into its context. Current endpoint/V/candidate engines
are 2/4/4; callers and fixtures use the new representation directly.

An independent complete-path oracle now checks both endpoint scores and match
intersections for 1,700 small input/profile configurations, including zero-cost
gaps, terminal insertions, deletions and multiple starts. Existing single-best
score/path checks remain unchanged. The 30-chain assessment retains its previously
reported outcomes under the same scoring and substitution options.

## CDR1/2 central-gap rule allocators

`imgt_loops::positions` implements the published V-domain display convention:
CDR1 occupies 27–38 with lengths 5–12; CDR2 occupies 56–65 with lengths 0–10.
Short loops keep the extra residue on the left when their length is odd, leaving
central gaps. It rejects unsupported lengths and invents no insertion labels.
This differs from rearranged CDR3 allocation and from moving/storing germline
positions for other analyses. [IMGT V-domain chart](https://www.imgt.org/IMGTScientificChart/Numbering/IMGTIGVLsuperfamily.html).

Native literal chart fixtures cover all supported lengths; both loop placements
also agree with all 354 provider-labeled V references. The rule engine is
`imgt-cdr12-central-gaps-1`, with an explicit provenance revision. Query reconstruction below applies these allocators only when the corresponding
framework anchors are independently established. Full framework numbering,
alternative schemes, broader biology validation and application tracks remain
unfinished.


## Source-bound query CDR1/2 reconstruction

`imgt_loops::number_anchored_loop` validates an explicit immutable protein source,
provided framework boundary indices and provenance, then reconstructs a conditional
CDR1 or CDR2 report. Anchor residues are excluded. These boundary positions do not
have fixed amino-acid identities, so coordinate validation does not independently
prove their biological interpretation. Stops at either boundary or inside the
loop refuse; unsupported lengths refuse. A zero-length CDR2 has an explicit empty
residue list and equal start/end, distinct from an unresolved loop. Source, kind,
anchors and published-rule revision bind report reconstruction.

Candidate engine 4 now carries CDR1 and CDR2 outcomes alongside CDR3/FR4. It uses
only reference positions 26/39 or 55/66 present in every optimal V path. Complete
boundary evidence yields source-bound loop labels in the published central-gap
layout; missing invariant boundaries or unsupported lengths yield typed unresolved
outcomes. The existing CDR3 candidate and its other evidence remain available.
No representative-path boundary is silently substituted. Shared internal
allocation reuses the already validated source revision instead of hashing the
whole molecule again for each candidate loop.

The assessment example includes both loop outcomes for every candidate. Native
fixtures check literal query coordinates/residues/labels, empty CDR2, boundary and
stop refusal, provenance/source binding, report tampering and an engineered long
loop whose unresolved status does not erase CDR3. Framework and alternate-window
assembly now supply the conditional tracks below. Broader independent biological validation and remaining accepted region
definitions remain required.


On the fixed external panel with one or three allowed FR4 substitutions, the
12 matching-chain candidates contain 23 reconstructed CDR1/2 outcomes and one
unresolved outcome: 1HZH entity2 CDR1 lacks an invariant position39 boundary.
That case retains its conditional CDR3 and explicit diagnostic. Candidate presence
and negative-control results remain unchanged. These conditional loop results do
not establish independent residue-level numbering accuracy across the panel.

## Conditional source-coordinate tracks

`domain_tracks::analyze` computes V/J candidate evidence once and derives one
track for every retained candidate. The report carries that exact evidence,
source revision, published-rule revision and analysis context. Numbering scheme
and region definition are separate required typed choices. Numbering choices are
`Imgt`, `Kabat1991` and `Chothia1997`; region definitions are `Imgt`,
`Kabat1991` and `ChothiaCanonical`. Any combination is explicit. Unsupported enum values are rejected.
These choices bind the request context without changing the underlying scientific
candidate IDs, scores or retained alternatives.

Framework assignments come only from reference correspondences shared by every
optimal V path. CDR1/2 storage labels are excluded: reconstructed loop rules supply
their display labels, and an unresolved loop receives no replacement labels.
Conditional CDR3 and matched J/FR4 complete the supported assignments. Each
assignment retains its framework-reference, conditional-loop or J-reference
origin. Under the IMGT definition, regions use the published boundaries
FR1 1–26, CDR1 27–38, FR2 39–55,
CDR2 56–65, FR3 66–104, CDR3 105–117 and FR4 118–128.
[IMGT V-domain chart](https://www.imgt.org/IMGTScientificChart/Numbering/IMGTIGVLsuperfamily.html).

Every source residue from the earliest supported framework correspondence
through the candidate FR4 end has an absolute source-coordinate row. Unassigned
rows remain explicit and counted. `invariant_position_one` is present only when
reference position 1 has an invariant match; its absence leaves the N-terminal
boundary unresolved. Earlier source residues are not asserted to lie outside the
domain, and the representative alignment start is never used as a substitute.
Empty CDR2 remains explicit in the attached candidate evidence. Decimal CDR3
labels remain exact and in source order, including decreasing 112 insertion
suffixes; there is no floating-point sorting or invented framework insertion.

Tracks are conditional reference/rule assignments, not a calibrated classifier or
independent biological numbering certification. Candidate truncation and unresolved
loop diagnostics remain in the same report. Source/options/report reconstruction,
source bounds, cancellation and existing candidate caps apply. Broader independent
numbering validation remains required; the current North profile is described below.


## Alternate frameworks and independent region definitions

Kabat1991/Chothia1997 tracks use invariant framework correspondences from
[Lefranc et al. (2003), Table 2](https://www.imgt.org/PDF/DCI/27_55-77_2003.pdf),
combined with the separately verified [published windows](NUMBERING_WINDOWS.md).
They do not convert conditional IMGT loop display labels by a numeric offset.
The first window requires invariant adjacent 23/24/25/26 and 39/40/41 flanks,
the middle window invariant 55/66, and the junction invariant Cys104 plus the
candidate's verified J anchor. Actual source interiors determine window lengths.
Missing invariant flanks, nonadjacent flanks, noncanonical anchors or unsupported
published length profiles retain typed diagnostics. Other established assignments
remain available. Exact labels stay unique and in source order, including heavy
82A/B/C framework insertions. Current complete J tails end at heavy113/light107.

A residue stores its optional numbering assignment and optional region separately.
For an IMGT definition, membership comes from established IMGT evidence even when
another numbering scheme cannot label that residue. Kabat membership requires a
separately derived Kabat map, regardless of the displayed numbering scheme.
Heavy Kabat CDRs are 31–35, 50–65 and 95–102; light CDRs are 24–34, 50–56 and
89–97, including established insertion labels at their numbered positions.
The corresponding framework ranges fill the intervening supported labels.
Number syntax and region lookup alone do not establish that an insertion is valid.
The [primary comparison charts](https://www.imgt.org/IMGTScientificChart/Numbering/CDR1-IMGTgaps.html)
distinguish CDR boundaries from full numbering windows.

Each track retains three definition-specific CDR outcomes. `Mapped {start,end}`
uses absolute zero-based half-open source coordinates; equal endpoints preserve
an explicitly empty IMGT CDR2. `Unresolved` never becomes a complete CDR sequence
by concatenating partially assigned residues. Kabat completeness requires verified
window context, both definition endpoints and uninterrupted membership throughout
the interval. Changing only the region definition can change physical CDR sequences
and colors while preserving every numbering assignment and scientific candidate.
Chothia numbering does not select a CDR definition implicitly. The independently
selected `ChothiaCanonical` definition below uses its own verified Chothia map.
Current finite window coverage and human-reference scope remain explicit.

## Canonical-chart Chothia regions

`ChothiaCanonical` explicitly selects the canonical-loop brackets in the primary
comparison charts, using the later Chothia1997 numbering profile.
The [primary CDR1 correspondence chart](https://www.imgt.org/IMGTScientificChart/Numbering/CDR1-IMGTgaps.html)
brackets heavy and kappa canonical loops at Chothia26–32, but the 1997 lambda
examples start at25. Its earlier lambda examples start at26. The corrected Hil
example also supplies the six-residue IMGT first-loop profile now included in
the current Chothia lambda window catalog. These are distinct rule facts, not
interchangeable labels for a single generic numeric range.

The [primary CDR2 chart](https://www.imgt.org/IMGTScientificChart/Numbering/CDR2-IMGTgaps.html)
places the canonical heavy loop after plain52 through55: existing 52-letter
insertions are inside the loop while plain52 is outside. Kappa/lambda loops span
50–52 in that chart. The [CDR3 chart](https://www.imgt.org/IMGTScientificChart/Numbering/CDR3-IMGTgaps.html)
brackets the illustrated canonical heavy loop at96–101 and light loops at91–96.
The implementation uses exact boundary predicates, explicit locus/profile identity
and source-bound complete/unresolved intervals. For heavy CDR2, completeness
requires plain52 immediately before the first selected CDR residue and an
established55 endpoint, together with a supported window and no interior holes.
This preserves included52A and excluded plain52 even when another numbering
scheme is displayed. Other canonical loops require both established definition
endpoints and the corresponding supported window. Region lookup alone is not
proof of numbering or insertion validity. The intervening rows use the selected
framework definition, including heavy102/light97 after canonical CDR3.

Literal region-boundary fixtures distinguish all three loci, including the lambda
25 start, and full-domain fixtures check complete CDR source sequences under each
independent numbering choice. Unsupported Chothia windows can leave known IMGT
labels with unresolved canonical membership; the remaining loops stay available.

## North 2011 structural regions

`North2011` selects the structural boundaries in
[North, Lehmann and Dunbrack (2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3065967/),
using its original [Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/instance/3065967/bin/nihms-249534-f0004.jpg)
and [Figure 11](https://pmc.ncbi.nlm.nih.gov/articles/instance/3065967/bin/nihms-249534-f0014.jpg).
The [primary IMGT framework correspondence](https://www.imgt.org/PDF/DCI/27_55-77_2003.pdf)
(Table 2, pp. 61–62) supplies the bridge below. Figure 11 uses AHo coordinates;
its small comparison rows are not used as a numeric conversion table. The
[research record](audits/north-primary-definition.json) retains evidence hashes
and this derivation's limits.

| North scope | Established IMGT labels, inclusive | Required source flanks, excluded |
| --- | --- | --- |
| Heavy/light CDR1 | 24–40 | 23 and 41 |
| Heavy CDR2 | 55–66 | 54 and 67 |
| Kappa/lambda CDR2 | 55–69 | 54 and 70 |
| Heavy/light CDR3 | 105–117 | 104 and 118 |

Light CDR2 includes the additional N-terminal residue: the usual eight-residue
North interval starts one residue before the seven-residue Kabat interval.
These are region definitions, independent of the displayed numbering scheme.
The implementation does not infer AHo labels or reuse historical loop-gap rules.

The runtime `north::Projection` owner derives source intervals from invariant V
framework correspondences and the established J/FR4 anchor. It fills complete
loops and intervening framework regions without assigning missing number labels.
An unsupported interior numbering window therefore need not obscure a known
North region. Missing or ambiguous flanks leave the corresponding interval
unresolved; source-order conflicts, stops and interrupted coordinates fail.
The paper's usual sequence motifs are not treated as universal hard filters.
Cancellation, the 2,000-residue source cap and the six-issue report limit remain.
This stays conditional on the existing human-reference evidence and does not
establish independent biological calibration.

Source, options, limits, selected numbering and region definition, rule hashes,
actual regions and intervals are freshly reconstructed during validation. Current
track engine is 5, alternate rules 3, alignment engine 4 and worker schema 124.
Older internal versions are rejected; candidate 31, draft 20, native workspace
plan 29 and scientific verifier 35 are unchanged because they do not encode the
expanded region-definition enum. Protein/alignment inspectors, source/row
captures, MCP discovery and immutable report artifacts use the same selection.

Native/WASM checks and **48 focused cases pass**, including **10 new cases**
(three projection-kernel, five independent native and two core transport cases)
and an expanded actual SDK scenario. The
[integration record](audits/north-integration.json) separates execution from
discovery: all 2,509 previous names remain, and expanded selection exposes 2,540
cases in 38 harnesses, including 21 existing cases newly selected for this check.
Exact-source cross-platform CI remains required. Fixtures cover literal
heavy/kappa/lambda slices, the extra light-loop residue, all three numbering
choices, long unnumbered interiors, decimal insertions, missing/forged flanks,
stale selections/versions and source/report tampering. GUI/platform acceptance
and broader natural residue-level validation remain open.

## Worker, Biology inspector and MCP

The current track engine is `antibody-domain-tracks-9`. Its request context binds
source, corpus, explicit numbering/region selection, scoring/loop/FR4 options,
work/retention limits and current engines
and rules without running alignment. `validate_binding` checks current context and
structural track/evidence consistency for trusted local worker replies: source
coordinates, labels, regions, assignment origins, repeated overlapping source
letters, candidate identity and retained-count flags. It does not establish DP
scores or authenticate source letters. Imported or independently supplied reports
still require `validate_for` against an independently resolved actual source.
There is no decoder for the superseded internal track context.

Worker schema 121 carries job 195/result 185 with required selection and ordinary
message bounds. The Biology
inspector runs analysis in a cancellable worker, offers explicit analysis settings,
retained-candidate selection, loop diagnostics, paged residue rows, exact source
selection and full JSON download. Document ID, event, revision, workspace epoch
and options/limits/selection pin every request and navigation action. Equal-content foreign
documents cannot retarget output. Source/settings changes invalidate old results.

Native MCP offers `list_antibody_profiles` and `analyze_antibody` against immutable
protein documents, explicit options, limits and selection. At most 20 candidate summaries are
returned inline; a full report artifact preserves all retained evidence. These
read-only tools do not install documents or materials. The inspector and MCP expose
the conditional exact-corpus/locus reference scope directly. Independent biological validation
and whole-product acceptance remain open.


## Protein sequence overlay

The Biology inspector can publish its selected retained candidate to the protein
sequence viewer. The overlay is ephemeral, with no document annotations or saved
scientific authority. Document ID, event, revision, workspace epoch and source
length guard publication and rendering independently. Equal sequence content in
another document cannot acquire the overlay. Source/settings changes invalidate
results; clearing the inspector checkbox hides the overlay. Closing the inspector
can leave an exact-source overlay visible for viewing.

CDR1/2/3 use separate background colors behind the stored protein letters.
Rows with unresolved numbering or region membership receive a grey underline;
sparse number labels show `?` for unresolved numbering rather
than a guessed position. Number labels use the otherwise unused complement line,
keep source order and fit without overlap. Decimal insertion labels remain exact;
hovering any residue shows its full label, region and reference/rule origin.
Selecting residues also exposes the exact first-residue assignment in the viewer
readout. Unpainted source before the supported interval is not asserted to lie
outside the biological domain. The complete inspector table/report remains the
place to inspect every assignment.

Only visible source rows are painted. Scrolling does not hash molecules, rebuild
reference models, rerun alignment or install annotations. This source-coordinate
overlay shares the selected numbering and region definition with its inspector.
Independent residue-level validation remains open.


## Exact imported alignment-row projection

`alignment_antibody` analyzes one explicitly pinned protein alignment revision and
stable row ID. It derives the ordinary ungapped row molecule with existing native
extraction/provenance rules, runs the current antibody track analysis and retains
an increasing map from ungapped residue indices to stored alignment columns. At
most 2,000 residue indices are stored, even when long gaps span many columns.
DNA/RNA, unknown/all-gap rows and oversized ungapped proteins are refused. Equal
sequence content in a different row does not retarget a report. Reordering/editing
alignment rows changes the exact alignment revision and invalidates old pins.

`validate_binding` checks current context, column/resource bounds, strict map
ordering and native report consistency. It does not authenticate the actual gap
map: a source-free increasing map can still point at the wrong actual columns.
`validate_source` resolves the actual immutable alignment/row and checks the map
and native request/source context without running DP; `validate_for` additionally
reconstructs the native scientific analysis. UI replies use actual-source map
validation, and independently supplied scientific evidence needs full reconstruction.

Worker 124 carries job 196/result 186 with required selection under unchanged
ordinary message limits. The alignment report engine is `alignment-antibody-8`. The
protein alignment inspector supplies explicit settings, cancellable row analysis,
retained-candidate selection, CDR colors, unresolved underlines, exact focused-cell
numbering/evidence readouts and full report download. Changing rows, alignment,
workspace or settings invalidates output; changing only the focused column does
not. Only visible cells are painted, with a bounded binary search into the retained
map; no alignment/hash/reference analysis runs during scrolling.

Native MCP `analyze_alignment_antibody` resolves immutable alignment evidence and
stable row ID, requires explicit options/limits/selection and provides at most 20 inline
candidate summaries plus a full report artifact. It installs no document or other
scientific state. Neither UI nor MCP modifies imported rows, annotations or source
bytes, guesses labels for gaps or treats imported column annotations as computed
confidence. Broader independent biology validation and whole-product acceptance
remain open.

## Exact C57BL/6J lambda reference scope

The explicit reference menu and existing MCP profile discovery now include `MouseC57Bl6J`: OGRDB:G00012 IGLV release1 (C57BL/6J) with OGRDB:G00055 IGLJ release1 (provider all strains). This admits three observed canonical V prefixes and six canonical J reference tails; one provider-functional J lacking FGxG remains in the source/omission ledger. It does not extend the existing C57BL/6 heavy scope to arbitrary mouse light chains. Data are CC0; captured sources, hashes and the independent all-allele oracle are in the [corpus notice](../crates/antibody-numbering/data/ogrdb-mouse-c57bl6j-lambda-v1/NOTICE.md).

The raw J frame2 is retained as opaque metadata with a recorded convention ambiguity. The exact source declares the Phe anchor at nucleotide8. Our explicitly authored conditional rule numbers only complete codons from118 through at most128; terminal partial bases remain unnumbered. Five retained alleles have ten complete codons plus one trailing base; PG3G has eleven codons (D conditionally128) plus two trailing bases. No provider-authored J numbering is claimed.

Matches with different actual FR4 ends are separate candidate alternatives, with allele ties retained within each length. Neither a shortest-tail choice nor a species-winning score substitutes for the explicit scope. Existing shared profile/scan/retention limits apply; truncation stays visible. Native report diagnostics, expandable UI evidence and MCP summaries preserve the source policy and omitted-J reason. No classifier calibration or experimental activity is implied. Combined verification remains pending; no graphical acceptance claim.
