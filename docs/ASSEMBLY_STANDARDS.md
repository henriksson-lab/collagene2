# Assembly-format phase review

Format advice checks the exact phase you declare. It stays separate from native
molecular reconstruction, the independent target comparison and biological
function. A scoped format pass is not full-toolkit compliance or experimental
verification.

Native/WASM compilation, 266 distinct effective focused cases and the default
237-tool memory-only MCP stdio check pass.
[Execution evidence](audits/emma-context-current-integration.json)
records the exact scope. Graphical acceptance has not been performed.

## Inspect an existing source

Open **Assembly standard format**, choose an installed profile and then an
explicit phase. There is no default phase.

Add parts in the intended order. Each part names a discovered slot, source start,
length, orientation and body boundaries. Starts are zero-based and body ends are
exclusive; body offsets index the oriented selected interval. The active source
is retained once even when several parts reference it. Names do not establish
module identity and body boundaries are never inferred or stripped automatically.

For a contextual phase, expand **Contexts**, choose its exact context class and
list member part IDs. Explicitly choose the interval and orientation, or declare
the entire actual source. A complete circular layout requires an actual circular
axis and a complete-turn context; a checkbox cannot turn linear DNA into a circle.
Site matches crossing the stored origin are mapped by the native coordinate owner.

Run the inspection. Findings and successor hints are limited to the selected
phase, declared inputs and reported search bounds. An incomplete scan cannot
establish site absence or conformance. Changing the source event, revision or
settings invalidates displayed findings and coordinate navigation.

## Retain advice with an assembly design

In the assembly wizard, expand **Assembly format phases (advisory)**. Select a
profile/phase and bind a review to the current captured sources. You may add
multiple phase reviews, include or exclude items, or add several items on the
same source. Excluded items retain their source bindings so later changes still
require explicit rebinding. Rebinding clears that review's old boundaries.

| Coordinate choice | What the body offsets mean |
|---|---|
| Original reference | The explicit original source interval, with its chosen orientation |
| Prepared top/bottom | The actual stored 5′→3′ strand after the declared preparation, including primer additions and end processing |
| Final assembled product | The actual final native product, bound by the canonical compiler |

Prepared and final views contain compiler-resolved locators; the UI does not guess
step numbers, lengths or physical state from a viewer molecule. Each view names
its complete actual input-root roster. A paired-oligo preparation includes both
top and bottom input/event bindings. A final view includes those extra operands
as well as the other source inputs. Even an equal-DNA replacement with a different
bottom event invalidates an old binding.

Declare contexts on one selected view and provide exact member IDs. Context and
item interval orientations are independent choices. Choosing another axis,
interval or orientation clears body offsets; changing source or preparation
settings requires rebinding. Review the method against the intended reference
through the normal native workflow. Named-design recovery retains declarations,
not cached scientific authority. Saved protocols retain fresh phase findings and
realized coordinates alongside the unchanged molecular plan.

## Prior phases and saved products

A phase may require an earlier producer context. The wizard's prior controls
explicitly name a requirement, consumer item and producer. Choose another declared
review or **Selected saved source**. For the latter, first select an actual saved
source in its part controls, then choose **Saved source before preparation**.
Its exact event and native source prefix are captured; an original reference or
an unselected history record cannot qualify as a retained producer.

A declaration alone cannot satisfy that requirement. The same fresh native
execution must supply the exact producer occurrence and supported source/body
projection. Saved products are replayed through their actual native origins.
Imported JSON, hashes, equal DNA, dependency labels and recorded pass statements
cannot supply private proof. Missing, unsupported or capped evidence stays
unresolved. These checks do not establish isolation, stock availability, enzyme
activity or biological success.

The full report retains both local format assessment and native prior findings.
`PhaseReview.outcome` combines them; the local assessment may retain its original
unassessed-prior finding even after a native proof satisfies that requirement.
Neither outcome changes the overall cloning verification status.

## Scoped SEVA choices

The profile `seva-default-reference-contexts-jx560321-2-jx560322-1` offers four
explicit phases:

| Phase ID | Checked scope |
|---|---|
| `jx560321-2-default-context` | Exact nongadgeted pSEVA111 JX560321.2 default receiver |
| `jx560322-1-default-context` | Exact nongadgeted pSEVA121 JX560322.1 default receiver |
| `jx560321-2-fixed-backbone-variable-cargo` | The pinned R6K backbone with explicitly declared nonempty variable cargo |
| `jx560322-1-fixed-backbone-variable-cargo` | The pinned RK2 backbone with explicitly declared nonempty variable cargo |

Six structural module intervals cover the complete circle. They have no invented
fusion interface. Real leading boundary bases stay in the selected item, outside
its separately declared body. Exact receiver phases bind the deposited whole
context and body identities; variable-cargo phases bind the five noncargo whole
items without requiring the deposited cargo or whole-vector identity.

Reserved principal boundaries, layout and fixed sequence identities are checked
in their stated scopes. Intentional default MCS/NotI sites are permitted. These
phases do not apply a blanket twenty-site domestication policy to a whole vector,
and do not certify gadgets, transcription direction, marker/origin function,
curator endorsement or SEVA Golden Standard. Deposit versions and profile/data
pins remain distinct. [Source and rights notice](../crates/assembly-standards/data/seva-default-contexts/NOTICE.md).

## MCP and bounds

Use `list_assembly_standards` with an explicit `Page { start, count }` query to
discover profile identities, phases and scope. Fetch one complete definition with
`Profile { profile_id, profile_identity }`; the exact identity pin is required. `check_assembly_standard` accepts explicit immutable-document axes plus
item/context descriptors; it makes no edits. `propose_plan` requires nullable
`standard`, and `verify_plan.standard_review.reviews` preserves each native phase
outcome, local findings, prior evidence, limits and pins. Full JSON artifacts
retain complete evidence. [Exact MCP fields](MCP.md).

Hard aggregate declaration limits are 96 reviews, 128 views, 256 items, 192
contexts and 96 priors. Each phase admits at most 128 items, 16 contexts and 64
prior bindings. The exact native profile table holds at most 32 definitions, each
stored once. Local assessments retain two million admitted axis bases, 64 million
shared format/projection work units and 4,096 local findings as hard bounds. Declarations are bounded to 128 KiB; local
assessment JSON to 1 MiB, source-bound reports to 2 MiB and native declared review
envelopes to 2 MiB + 256 KiB. Private native proof retention shares a 192-witness /
1 MiB descriptor budget across nested replay. Caps remain explicit; phases do
not multiply whole-job allowances. These are resource limits, not calibrated
accuracy or experimental-success estimates.

## Scoped EMMA choices

Eleven definitions cover original entry-position alternatives, source and receiver
structure, ordinary products, hierarchy-ready cassettes and the documented
two-cassette assembly. Choose the appropriate lifecycle phase explicitly.
Selected release contexts must match actual cut-defined endpoints; a convenient
substring cannot acquire a whole-cassette prerequisite claim. Present consumer
modules require native prior proofs; absent optional alternatives do not.
[Exact scientific scope and provenance](audits/emma-context-admission-current.md).

## Larger source collections

The ordinary wizard supports 32 source rows and 64 generic input operands,
including paired oligos. Select a row in the ordered source table to open its
existing editor. **Arrange and add sources** offers movement and reviewed bulk
assignment. Bulk assignment fills untouched default rows, then appends; existing
sources, preparation settings and inactive primer intent are preserved. Review
exact source events and destination rows before applying. Moving or assigning
sources resets junction declarations, which must then be reviewed again.

## Explicit YTK producer paths

The contextual YTK family separates source modules, cassette receivers, direct
cassette manufacture, cassette manufacture from a prepared receiver, and the
multigene receiver/product. A prepared receiver requires its own genuine backbone
prerequisite. These are structural assertions over explicitly selected material;
they do not establish biological function, deposited-stock identity or successful
experimental manufacture. Source and rights notices accompany the definitions.

For each prerequisite, choose the allowed **producer path** as well as the actual
producer review or selected saved source. The path fixes the exact pinned profile,
phase and output context. Verification checks that one chosen path; it does not
search alternatives for whichever proof happens to pass. Changing the definition
or source requires explicit rebinding. Missing native proof stays unresolved.
