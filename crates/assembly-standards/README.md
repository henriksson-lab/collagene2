# collagene-assembly-standards

Independent MIT Rust grammar and part-format checker. Dependencies are limited
to the shared molecule model, enzyme catalog, serde and BLAKE3; there is no core,
browser, network, filesystem or external scientific-tool dependency.

This crate is registered with source-bound core, worker, web and MCP paths.
Existing RFC10 integration and connected native/WASM checks have passed; the
new RFC1000 profile also passes six fixtures and the combined native/WASM batch. Public DTOs
have an optional `json-schema` feature and externally represented enums suitable
for Postcard; the authored tests include binary roundtrips.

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
let hints = profile.legal_successors(&[])?;
assert!(!hints.may_finish);
assert_eq!(hints.allowed_slots.len(), 2);
# Ok::<(), Box<dyn std::error::Error>>(())
```

`Profile` owns its validated data definition and exact catalog edition/content
pin. Each enzyme ID must have the same recognition and strand-cut geometry as
the pinned catalog. Sources, profile revision, slot names, order, cardinality,
declared overhangs, additions and extra avoided sites are data. Custom grammars
are explicitly `Custom`; changing built-in facts while retaining its reserved ID
is rejected. A user-provided source URI, asserted name or hash is not authority.

`Part` supplies an oriented formatted DNA string and an explicit half-open body
interval. Expected sites in the format additions are excluded from the internal
body scan. Forward/reverse IUPAC comparisons distinguish certain violations from
possible sites; advisory motifs do not invalidate conformance. Resource limits
bound source count/bases, comparisons, findings and serialized output. Partial
checks cannot establish conformance. The immutable assessment binds profile,
catalog, source sequence hashes, order, body intervals and limits; scientific use
of a retained producer report requires `Assessment::validate_for` fresh replay.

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
Six new source fixtures are authored; parent integration checks are pending.

Other MoClo module/level variants, YTK, EMMA, SEVA and higher RFC1000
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
intentional connector BsmBI or scaffold NotI. Full hierarchical domestication,
numbered connectors, positional scaffold sites and vector/function compliance
remain unfinished. The existing checker and coordinate owners are reused.
See `data/ytk-2015/NOTICE.md` for exact primary-source and rights limits.
