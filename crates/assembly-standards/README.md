# collagene-assembly-standards

Independent MIT Rust grammar and part-format checker. Dependencies are limited
to the shared molecule model, enzyme catalog, serde and BLAKE3; there is no core,
browser, network, filesystem or external scientific-tool dependency.

The current schema 4 checker adds anchored sequence, related-context bounds and
explicit member-orientation predicates to the existing axis/item/context model.
The preceding schema 3 EMMA/native/UI integration has recorded native and WASM
evidence below. The schema 4 producer-path and YTK integration remains uncompiled. Public DTOs retain optional `json-schema` support and externally
represented enums suitable for Postcard.

One supported built-in is **BioBrick RFC10 part-sequence format (2007)**,
sections 1–3 of Tom Knight's 3 May 2007 draft. It checks the exact non-coding and
coding prefixes, suffix, mandatory coding-start pattern, five required internal
site absences including NotI, and separately marked recommendations. It does
not claim full vector, host, sequencing-primer or registry compliance.
[Profile data and source/rights notice](data/rfc10-2007/NOTICE.md).

```rust
use collagene_assembly_standards::profile::{Profile, RFC10_ID};
use collagene_enzyme_catalog::Catalog;
let catalog = Catalog::builtin()?;
let profile = Profile::builtin(RFC10_ID, &catalog)?;
let hints = profile.legal_successors("declared-parts", &[])?;
assert!(!hints.may_finish);
assert_eq!(hints.allowed_slots.len(), 2);
# Ok::<(), Box<dyn std::error::Error>>(())
```

`Profile` owns its validated data definition and exact catalog edition/content
pin. Each enzyme ID must have the same recognition and strand-cut geometry as
the pinned catalog. Sources, profile revision, slot names, order, cardinality,
declared overhangs, additions and scoped phase predicates are data. Custom grammars
are explicitly `Custom`; changing built-in facts while retaining its reserved ID
is rejected. A user-provided source URI, asserted name or hash is not authority.

`input::Input` supplies a required phase ID, a bounded source-axis roster and
explicit oriented item/body intervals. Each source sequence is retained once;
equal DNA does not merge distinct axes. Contexts bind real topology, selected
intervals and exact module membership. Slot bodies remain selected linear spans;
only a full actual circular context enables a one-turn wrapped motif scan.

`rules::Rule` owns Absent/ExactlyAt/Count occurrence policies, signed landmarks,
directed spacing and layout/partition checks. AllSlotBodies applies independently
to each item; counts never pool across operands. Exact reservations require
one-to-one occurrence matching; ambiguity and incomplete searches cannot establish
conformance. Required native prior-product metadata is explicitly unassessed by
this local library; no imported report or witness is accepted in its Input.

The immutable assessment binds profile/catalogue/phase, every actual axis digest,
item/context coordinate descriptor and limits. `Assessment::validate_for` reruns
local format assessment, not native reconstruction or physical verification.

Legal-successor hints establish one-step declared grammar consistency only.
RFC10 specifies no promoter/CDS/terminator functional order, so this profile
allows its two declared part classes in either order and permits repetition.
It does not predict ligation, biochemical activity, reading-frame preservation,
function or expression. The existing core remains responsible for actual
physical assembly, intended-target checking and protocol execution.

Default bounds are 64 parts, one million aggregate DNA bases, eight million
residue comparisons, 1,024 retained findings and 512 KiB report JSON. Hard bounds
are 128 parts, two million bases, 64 million comparisons, 4,096 findings and
one MiB report. Profile JSON is limited to 128 KiB before decoding. Typed native
definitions receive the same bounded preflight before hashing/installation.

A second built-in is **iGEM RFC1000 Level-0 documented bodies and declared fusion
sites**, reviewed 2026-11-28. It checks BsaI/SapI absence, the documented CDS ATG
start/overlap fact, and contiguous subpaths of four role/fusion pairs. Additions
are intentionally empty: input is the documented body, not a formatted vector.
It does not certify a complete transcription unit or higher assembly levels.
[Exact source, orientation, scope and rights notice](data/rfc1000-l0-2026/NOTICE.md).
`profile::BUILTIN_IDS` lists installed IDs; `RFC1000_L0_ID` selects this profile.

A third built-in, `profile::MOCLO_2011_L0_ID`, covers **original MoClo 2011 Level-0
module paths**: promoter/UTR/cytosolic-CDS/terminator, or the separate
signal-peptide/coding-module branch. It checks complete declared four/five-role
paths with BsaI/BpiI body-site absence and advisory Esp3I screening for later
hierarchy. It inserts no fusion-overlap bases and makes no frame, vector or
functional claim. [Primary-source and rights notice](data/moclo-l0-2011/NOTICE.md).

Other MoClo module/level variants, broader EMMA hierarchy, broader SEVA/gadget families and higher RFC1000
levels remain unsupported. They require separate exact source/data-rights and
scoped grammar curation; lookup refuses unreviewed built-in IDs.

## PhytoBrick2015 contiguous-span body syntax

`profile::PHYTOBRICK_2015_ID` installs all65 forward boundary-pair variants from
Patron2015 Figures2–3, including AGCC/AGGT alternatives at one boundary. There
are210 identical-label successor edges and768 complete interval partitions.
Each slot ID is `span-<left>-<right>` with lowercase reference-strand fusion
labels, for example `span-ggag-aatg`, `span-aatg-gctt` and `span-gctt-cgct`.
These three composites are pictured in the primary figure. Whole-span and other
contiguous composites use the same format, not a separate assembly engine.

The selected complete syntax starts GGAG and ends CGCT; successors retain actual
branch compatibility. The five-prime UTR class preserves the schematic B1/table
A4 naming inconsistency as documentary labels of the same class. Bodies are
explicit whole oriented sequences; additions/body coding rules are empty. BsaI
absence is required and BpiI/BbsI plus BsmBI readiness is advisory. This checks
neither physical assembly nor backbone, translation or whole-toolkit compliance.

`grammar::MAX_SLOTS` is128 to admit this65-variant profile while retaining a
finite inventory. The current slot decoder/native guard and successor roster
share that ceiling; endpoint lists remain32, transitions256, and existing
prefix, source, profile/report-byte and comparison budgets are unchanged.

See `data/phytobrick-2015/NOTICE.md` for source/rights scope. Code and independent
factual encoding are MIT; source citations do not relicense publisher assets.
The profile uses the existing native grammar and source-bound review workflow.

## YTK 2015 named BsaI part interfaces

`profile::YTK_2015_ID` selects the 16 explicitly named source-part classes,
including 3a/3b, 4a/4b, 8a/8b and 234/678. The 19 transitions admit 15 cut-linear
paths from type 1 through type 8, 8b or 678. Other arbitrary composites and circular
closure are outside this scope. Forward 4a/4b labels are ATCC→TGGC→GCTG;
CGAC is an opposite-strand label, not an extra forward boundary.

Bodies are the full oriented selected sequence; additions and coding rules are
empty. BsaI body avoidance is required. The profile does not blanket-forbid
intentional connector BsmBI or scaffold NotI. The contextual phases below add
phase-specific domestication, numbered connectors and positional scaffold rules.
They reuse the same checker and coordinate owners; function remains unassessed.
See `data/ytk-2015/NOTICE.md` for exact primary-source and rights limits.


## Phase definition and resource admission

Part-interface profiles explicitly name their existing scope `declared-parts`;
contextual profiles expose their separately named phases.
There is no implicit default phase or old-schema decoder. Profile schema 4 and
assessment engine 4 use the same catalogue/source facts; old definitions are
unsupported. The five existing profiles retain their factual scope and severity.
The EMMA family below has explicitly scoped source and hierarchy facts; broader
unadmitted hierarchy remains unsupported. SEVA phases retain their own pinned scope.

Grammar order is explicitly Linear or Circular. Circular syntax requires a real
full-circle layout context; shared labels alone do not create a circle. Layout
CompletePartition covers actual whole item intervals exactly once, with no gaps
or overlap. Body exclusions cannot hide vector scaffold. Recognition-site spans
are not subjected to module-body disjointness; overlapping enzyme motifs remain
separate recognition observations.

Phases, contexts, rules, reservations, dependencies and DTO rosters have bounded
admission before retention. Existing profile/report/base/comparison/finding caps
remain; multiple phases do not multiply inventory bounds. Context data is source
geometry only, not biological transcription direction, marker/origin function,
kinetics, enzyme activity or current material authority.


A slot's `interface: Option<FusionInterface>` is required-nullable. Declared fusion
interfaces own the actual left/right labels and enzyme IDs; structural modules
can explicitly use null without fabricated Type IIS facts. Grammar compares
junction labels only when both adjacent interfaces are declared. Null does not
assert chemical compatibility or invent missing interface evidence. All five
existing part-interface profiles retain their actual Some values unchanged.


## Exact SEVA default reference contexts

`profile::SEVA_DEFAULT_CONTEXTS_ID` has two exact-receiver phases:
`jx560321-2-default-context` and `jx560322-1-default-context`.
These inspect the complete circular format of those exact default, nongadgeted
reference contexts. Six structural module intervals cover the circle exactly once;
there are no invented fusion interfaces or enzymes. Each item includes its real
leading recognition block and excludes it from its separately declared body.

`Predicate::ExactSequence` streams selected calls into a source-backed BLAKE3
identity after admitting actual byte work; it does not allocate full hit strings.
Length mismatch is concrete, while ambiguous input calls stay Indeterminate.
Exact whole-context and body identities bind real reference versions. The
reserved-site rules permit the default cargo MCS and two NotI sites; they never
apply a blanket contributed-body domestication rule to the entire vector.

This does not establish biological function, physical stock, host range,
expression, marker/replication performance, gadgets or all SEVA variants. No rep
CDS is required for the admitted R6K reference. See
`data/seva-default-contexts/NOTICE.md` and the separate scientific fixture
SOURCE_NOTICE for rights/provenance.

The same SEVA profile also provides
`jx560321-2-fixed-backbone-variable-cargo` and
`jx560322-1-fixed-backbone-variable-cargo`. These structural cloning phases accept
novel nonempty cargo while preserving the five exact noncargo whole items, full
circle/partition/order and globally unique principal boundaries at actual module
starts. They do not require the deposited whole-vector or default-cargo identity.
Intentional cargo cloning sites can remain; no blanket twenty-site absence,
transcription/function, downstream utility compatibility, gadget or submission
endorsement is asserted. Exact receiver phases remain separately selectable.

[Application controls and retained-plan phase review](../../docs/ASSEMBLY_STANDARDS.md).


## EMMA 2017 contextual phase family

Eleven pinned Definitions cover all 27 original entry-position alternatives, actual
entry/receiver source structure, the deposited B-E bridge, whole circular
ordinary/hierarchy-ready products, and the source-backed two-cassette Level-II
GGAC/ATCC/TCCG path. Definitions separate coherent phase owners while preserving
the existing per-definition byte, slot, edge, rule and prior caps. No flat body
catalogue is substituted for context or actual native prerequisites.

`SequenceAt` validates short functional interface literals at checked positions
without declaring their uniqueness. `ContextBounds` ties selected released
cassette intervals exactly to recognition/cut-defined endpoints on another
actual context of the same axis. `MemberOrientation` explicitly constrains
geometric direction relative to that context; ordinary layout remains neutral
about module orientation and says nothing about transcription.

Current source facts establish L=CGTC and Q=GCTC. A prior research note's apparent
L conflict was our transcription error. Deposited B-E (#100644) agrees with the
XLS disputed row's actual ATGG/TCCG ends; B-F is not installed. Four BsaI connector
deposits and the p4 receiver support two-cassette hierarchy, not an invented DNA
label for schematic junction 2 or arbitrary hierarchy closure.

Receiver/product distinctions preserve intentional restriction sites. Level-I
assembly removes its BsmBI sites. Hierarchy-ready products retain exactly the
two release BsaI sites. Level-II replacement in the original p4 part-entry
receiver removes its BsaI sites while retaining its outer BsmBI pair. Every
whole circular product must partition the actual axis; arbitrary selected
substrings cannot inherit a prior cassette claim. Local assessments keep native
prerequisites Indeterminate until the scientific core supplies genuine same-job
or retained-source witnesses. Exact named stock identity, physical chemistry,
expression and experimental success are unclaimed.

The current integration has passing native/WASM checks and 266 distinct effective
focused cases, including genuine native two-stage selection and provenance
negatives. The full one-copy fragment pool includes waste; independently declared
source/fragment/orientation paths select fresh native candidate keys rather than
assuming candidate zero. [Execution evidence](../../docs/audits/emma-context-current-integration.json).
These scoped checks do not constitute final graphical or experimental acceptance.

## YTK 2015 contextual source and multigene hierarchy

The `ytk-2015-context-sources-*`, `ytk-2015-part-entry-receiver`,
`ytk-2015-cassette-*`, `ytk-2015-prime-multigene-receiver` and
`ytk-2015-multigene-product` definitions encode source-backed circular source,
receiver, cassette and supplied-connector multigene phases. The named-interface
profile remains a simple local body/interface view; the new family adds whole
context geometry and explicit native prerequisite declarations through the same
assessment owner.

The supplied connector labels are S CTGA, 1 CCAA, 2 GATG, 3 GTTC, 4 GGTA,
5 AAGT and E AGCA. All 36 source-backed left/right constructions are represented,
with the original 15 named coding/maintenance paths. Numerical increasing
connector order is a recommendation, not a requirement. Source contexts reserve
the actual BsaI/BsmBI/NotI scaffold sites; unknown calls and capped work remain
indeterminate. Selected output contexts are the entire actual cut-bounded arcs,
not caller-chosen internal substrings.

Receivers intentionally retaining BsaI are not site-free cycling products. An
explicit native digest/ligation preparation models the documented final-ligation
construction without weakening Golden Gate's stable-product guard. Next-stage
prerequisites require genuine same-execution private producer witnesses. Local
assessment and decoded reports do not establish native producer authority.

Scope is conditional sequence/layout advice through the supplied six-cassette
connector family. It does not establish named stock identity, transcription,
expression, resistance, replication, integration, barcode assay specificity or
experimental success. Shared count/byte/work caps independently apply to nested
replay; resource refusal must stay explicit. Original source assets/collections
are not redistributed or relicensed as MIT.

## Explicit manufacture-path references

A current prior requirement has a required nonempty list of up to four exact
`ProducerRef` choices, each naming its profile, phase and output context. A local
reference uses `ThisDefinition`; an installed self-profile alias is refused. All
allowed edges are checked for current identity, context and acyclic closure, even
when the eventual user selects another path. The native declaration chooses one
explicit index in the pinned list and still needs its genuine same-execution
body projection. No witness is relabeled, and equal format or DNA is not authority.

The current schema rejects the old singleton fields and old internal versions.
A Definition permits at most 64 prior requirements and 128 KiB. Its installed
closure permits at most 48 Definitions and an actual aggregate of 3 MiB compact
Definition bytes; standalone DNA/work/output limits remain unchanged. This admits
the measured prepared YTK family while keeping cumulative metadata allocation and
identity hashing bounded.

Each YTK connector-pair lifecycle includes direct parts, prepared receiver and
`cassette-from-receiver` paths. The latter requires the actual receiver's complete
complementary BsaI backbone context, and the final multigene phase explicitly
permits either exact manufacture path. Intentional connector BioBrick restriction
words are checked as short source facts; this does not establish full RFC10
compliance or biological function. Source/data/native integration checks for this
new current shape remain pending.
