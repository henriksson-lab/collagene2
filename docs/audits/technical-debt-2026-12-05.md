# Technical debt and focused redesign review — 5 December 2026

Source: `5ab77fb` (`v0.0.3`). Three parallel reviewers inspected architecture,
scientific workflows, and UI/storage state; the integration reviewer examined
findings and desktop/release handling. This is a source review, not runtime
reproduction or a new product acceptance claim. No builds, compiler checks,
scientific tests, browser/CDP, screenshots or application HTTP checks ran.
The layout inventory passes: **1,927 Rust files / 355 directories**, no violations
or 3,000-line warnings. Unrelated working-tree files were left untouched.

The preceding [4 December audit](feature-debt-current.md) remains historical
finding/fix evidence. The findings below describe the current implementation;
they do not reopen its entire completed queue. Production login rate limiting
and fair admission remain excluded. Other existing product exclusions and the
BAM/BAI deferral remain in force.

## Implementation follow-up

The user accepted these findings and authorized the current batch on 5 December.
D1–D13 are implemented. The scoped native/WASM checks and requested screenshot
scenarios are recorded in [the integration record](institutional-viewer-integration.json).
The implementation also includes the subsequently requested institutional login
profiles, administration/account menu and document-action placement. The server
manual uses public HTTPS port443. The user subsequently authorized the
selected-region translation and commercial ladder extensions; these now join
the same integration batch in the current plan.

This section records implementation status, not new runtime validation of the
original audit. [The current plan](../PROJECT_PLAN.md) owns the queue. No old
internal encoding adapters were introduced; scoped searches found strict version
rejection and current-format fixtures, which remain necessary.

## Priorities

| ID | Priority | Finding | Kind of work |
| --- | --- | --- | --- |
| D1 | P1 | Assembly backbone roles lose identity across appended stages | Correctness fix; small change to operation-bound settings |
| D2 | P1 | Cancelled workflow analysis can cross a workspace restore | Async lifecycle fix |
| D3 | P2 | Desktop batch import repeats a whole private workspace per record | Focused archive/capture ownership redesign |
| D4 | P2 | Alternative-product output still mixes causal and laboratory stage identities | Small presentation correctness fix |
| D5 | P2 | Desktop startup failures are invisible after double-click launch | Native startup error presentation |
| D13 | P2 | Sync recovery lists internal IDs without actionable document navigation | Focused recovery-view redesign |
| D6 | P2 | Hashing and protocol export repeatedly serialize/copy/replay large data | Bounded streaming and shared in-process evaluation |
| D7 | P2 | Borrowed workflow reads still subscribe to all transient state | Narrow reactive ownership/projection change; measure cost |
| D8 | P3 | English assessment labels control scientific eligibility | Typed state cleanup |
| D9 | P3 | Native export implementations/dependencies remain in the WASM compile graph | Target-boundary cleanup |
| D10 | P3 | Wire resource profiles depend on detached numeric ordinal tables | Schema/admission maintenance cleanup |
| D11 | P3 | Release coordination is manual and branch/tag pushes duplicate builds | Small CI/release automation |
| D12 | P3 | The project plan mixes current work with thousands of lines of historical checkpoints | Documentation ownership cleanup |

P1 means address before extending the affected workflow. P2 means practical
correctness, reliability or bounded performance work; this review does not
establish timings or an exploitable denial of service. P3 means maintenance or
release usability work, not a demonstrated scientific failure.

## D1 — Bind assembly roles to their operation

**High confidence, source-traced.** [Stage preparation](../../crates/core/src/planning/workflow/method_stage.rs#L186)
creates a fresh component namespace but copies the parent's lab settings.
[Append](../../crates/core/src/planning/workflow/method_stage.rs#L300) copies draft
settings back wholesale, while operation sources are remapped separately.
[Backbone selection](../../crates/core/src/output/lab_protocol/assembly.rs#L15)
applies the one workflow-wide `overlap_backbone` component ID to every overlap
assembly. Its exact builder mapping only applies to an enabled final builder;
appending disables that builder.

A stage-local `component-1` can therefore resolve to a different original
component, produce the wrong molar role, or prevent protocol export. This does
not establish that reconstructed DNA is wrong: the identified error is reaction
role/quantity correspondence. One global choice also cannot describe different
backbones in two different assembly steps.

Keep polymerase/reagent defaults global as requested, but bind backbone role to
the actual assembly operation/fragment. Remap it alongside existing source
bindings when appending. Use the existing DesignPlan, not another protocol model.
Check a two-stage assembly with reused IDs, changed source order and distinct
backbones; retain explicit handling of tied longest fragments.

## D2 — Analysis completion needs epoch and run identity

**High confidence in a permitted source interleaving; not runtime reproduced.**
[Restore](../../crates/web/src/workflow/view.rs#L302) replaces entries and resets
`tickets` to zero while the application Controller remains alive. The
[completion guard](../../crates/web/src/workflow/view.rs#L935) checks Controller
lifetime, connection, ticket and fingerprint, but neither workspace epoch nor
actual active-run identity. [Editor cleanup](../../crates/web/src/workflow/view.rs#L1225)
increments the entry found by ID, including an entry just restored into that ID.

For example, an old first calculation has ticket 1. Restore the same authored
workflow; its replacement starts at ticket 0, and old-editor cleanup can advance
it to 1. The old completion now matches ID/ticket/fingerprint/connection. Browser
[cancellation polls the alive flag every 40 ms](../../crates/web/src/platform/analysis.rs#L308),
and result delivery checks the AbortSignal rather than the alive flag directly.
A result can arrive before that poll and populate the new epoch; a late failure
can instead clear new running state or display an old error. The automatically
scheduled check can skip an entry already given an assessment.

Capture the workspace epoch and an exact run token, then require both before
**any** completion mutation. Make editor cleanup conditional on its own epoch/run
rather than merely document ID. Preserve fingerprint, connection and native
result validation. A deterministic completion-order test is useful; no browser
suite is necessary for the state invariant.

## D3 — Private batch capture duplicates complete snapshots

**High confidence, source-traced.** [Desktop batch capture](../../crates/web/src/library/library_documents.rs#L220)
changes `active_document`, clones the entire imported Workspace and calls
`CapturePrivate` once for every selected record. It then applies the 64 MiB total
limit to the sum of those full archives. The changed active document also makes
otherwise identical archive hashes differ.

A compact source with many records can therefore be rejected because repeated
snapshots exceed the limit, and admitted imports retain repeated full snapshots.
A 1 MiB full archive repeated 100 times illustrates the bound problem; those
sizes are an example, not a benchmark. The current complete-private-source policy
is deliberate and must not be weakened into accidental publication.

Prefer one canonical private batch archive with selected-document references if
that fits the existing repository representation; otherwise derive minimal
private closures retaining required original sources/history. Choose the smaller
change after inspecting archive ownership. Keep exact originals, atomic tree
imports, local bindings, quotas and public source-roster checks. Do not solve it
by raising limits or stripping source data.

## D4 — Finish laboratory identity in alternative output

**High confidence.** [TOPO alternative headings](../../crates/core/src/output/workflow_protocol.rs#L180)
still use causal `index + 1`; a TOPO operation can expand into PCR, A-tailing and
cloning laboratory stages. A heading can consequently name its PCR stage rather
than its product-producing cloning stage. [Ligation alternative rows](../../crates/core/src/output/bench_protocol.rs#L280)
say only Intended/Alternative N; alternatives from multiple ligations lose their
stage identity. Golden Gate already carries the mapped stage.

Use the existing `laboratory_product_stage` mapping for TOPO headings and include
the mapped stage in every alternative row/group. Keep the intended path and
alternatives; no new numbering representation is needed.

## D5 — Make desktop startup errors visible

**High confidence.** [GUI startup](../../crates/desktop/src/main.rs#L395) opens
settings, storage, the repository and native services before creating the window.
Permission problems, invalid settings or unavailable storage can fail there.
[The GUI error branch](../../crates/desktop/src/main.rs#L491) only writes to stderr
and exits. After double-click launch, especially with the Windows GUI subsystem,
the user can see nothing happen and have no explanation.

Use a small native error dialog for GUI startup failure, with a concise reason
and an actionable storage/settings location where appropriate. Keep MCP stdout
reserved for its transport and keep CLI/MCP error handling separate. Avoid a new
logging framework or exposing source sequences/secrets.

## D6 — Remove repeated serialization and scientific replay

**High confidence in repeated work; runtime cost unmeasured.**
[Molecule revision](../../crates/model/src/lib.rs#L428) allocates a complete JSON
buffer. [Workflow fingerprint](../../crates/core/src/planning/workflow/mod.rs#L1206)
allocates full postcard bytes before checking its 8 MiB bound. These are used by
UI map/source/freshness paths; retained foreign originals can dwarf the visible
sequence. Stream the **same serialization bytes** into BLAKE3, using a bounded
postcard flavor. Preserve revision identities and CAS semantics rather than
introducing another hash representation.

Separately, [export](../../crates/core/src/output/workflow_protocol.rs#L210)
resolves the whole workflow, and CheckedProtocol independently verifies it again.
[Each PCR stage](../../crates/core/src/output/lab_protocol/pcr.rs#L189) clones the
workflow into primer analysis; [intermediate-template analysis](../../crates/core/src/planning/workflow/primer_analysis.rs#L154)
replays the corresponding producer prefix again. Sequential PCR chains repeat
progressively longer prefixes, including during automatic protocol preview.

Let one fresh in-process export evaluation own its checked products/materials and
supply borrowed templates to primer analysis. Keep independent target validation;
never treat serialized reports or historical verification as trusted execution.
These are two small implementation batches, not justification for a new cache
framework. Use exact hash fixtures and a representative multi-stage workload to
check correctness/work reduction before claiming faster rendering or export.

## D7 — Separate authored dependencies from transient status

**High confidence in reactive dependency behavior; visible cost unmeasured.**
[One `RwSignal<Vec<Entry>>`](../../crates/web/src/workflow/view.rs#L78) owns workflow
data plus running/error/assessment/focus state. [Borrowed `Handle::with`](../../crates/web/src/workflow/view.rs#L678)
still subscribes to that whole signal; [analysis-start status changes](../../crates/web/src/workflow/view.rs#L917)
notify its readers. Active-only mounting and fewer full clones are useful fixes,
but expensive builder/map readers can still rerun on transient or other-entry
changes.

Use equality-filtered memos for expensive projections first, or give the existing
Entry distinct authored and transient state signals if needed. Retain the same
Controller, durable drafts, collection lanes and revision guards. Measure real
work before a larger reactive rewrite. A new GUI design is not required.

## D8 — Scientific status should be typed

**High-confidence maintenance risk, not a demonstrated wrong current result.**
[Core assessment](../../crates/core/src/planning/workflow/mod.rs#L969) constructs
English labels; [export](../../crates/core/src/output/workflow_protocol.rs#L216),
[readiness](../../crates/web/src/workflow/readiness.rs#L128), protocol capture and
stage append repeat string comparisons such as Matches builder/Sequence matches/
Product calculated. An innocent wording change can alter eligibility.

Use a small status enum and methods for readiness/export eligibility; derive
display labels from it. Update current schema and all callers directly, explicitly
rejecting superseded encodings. Do not retain both string and enum authority.

## D9 — Finish the native export boundary

**High confidence in compilation coupling; no final WASM-size attribution.**
[Core dependencies](../../crates/core/Cargo.toml#L34) unconditionally include
pdf-writer, ttf-parser, resvg and png, while [PDF/raster modules](../../crates/core/src/output/mod.rs#L7)
remain portable modules. Some entry points are correctly native-gated; execution
implementations and heavy dependencies are not consistently separated.

Retain portable request/options/result DTOs and lightweight receipts. Gate native
execution implementations and target dependencies. Start within the existing
crate; a new crate is optional only for a clear owner boundary. Measure linked
symbols before promising smaller downloads. The 87 MiB artifact alone cannot
identify which dependency contributes bytes.

## D10 — Declare tags and resource profiles together

**High-confidence maintenance risk; no current wrong classification established.**
[Request budget selectors](../../crates/core/src/protocol/envelope.rs#L8) and
[reply selectors](../../crates/core/src/protocol/response.rs#L17) are long numeric
ordinal lists detached from the enum declaration. Reordering/inserting variants
can change which messages receive workspace-sized admission.

Declare wire tags and resource profiles together and derive both the predecode
lookup and typed selection. Keep the existing binary transport and explicit
version rejection. Exhaustive correspondence checks help; no new transport
framework is needed.

## D11 — Own release coordination in CI

**High confidence, source and recent delivery evidence.**
[Checks](../../.github/workflows/check.yml#L2) and
[desktop builds](../../.github/workflows/desktop.yml#L5) run separately for branch
and tag pushes, with ref-specific concurrency. Pushing main plus its tag starts
identical work twice. Packages are [retained seven days](../../.github/workflows/desktop-packages.yml#L242),
but the repository has no checked-in step coordinating both successful workflows,
exact-commit asset verification and GitHub release publication. The last releases
used reviewed temporary scripts and manually cancelled duplicate branch runs.

Keep ordinary branch CI, but make tag delivery reuse exact-commit successful
artifacts or use one release coordinator. Put the existing source/checksum/manifest
verification and draft-then-publish sequence in the repository. Never publish from
a previous commit or from partial platform success. Do not infer signing/notarization
requirements: current unsigned downloads are explicitly documented. Development
builds are a deliberate iteration choice; optimized release builds are a separate
future delivery decision, not a reason to run more builds in this audit.

## D12 — Make the plan current and short

**High confidence.** PROJECT_PLAN is **7,301 lines**. Its opening queue says the
previous batch is closed but still presents its rows as First/Next; later dated
sections retain headings such as [Current parallel integration batch](../PROJECT_PLAN.md#L6341)
with historical unverified status. A top-level disclaimer cannot make that easy
to maintain or reliably distinguish pending features from earlier checkpoints.

Keep one short current queue, current scope and architecture decisions. Move dated
execution histories to their existing audit/integration records and link them;
delete repeated superseded instructions. Reconcile statuses against code during
that edit instead of mechanically moving whole sections or inventing a second
plan. The small queue update accompanying this review is not the full cleanup.

## D13 — Recovery should name the document and expose the action

**High confidence from user-facing source, not a GUI inspection.**
[Retained local branches and pending pushes](../../crates/web/src/library/remote_library_view.rs#L688)
show document/revision/event or job IDs and internal attempted/queued/rejected
states. Retained branches tell the user to find the corresponding history
elsewhere rather than offering an open action. With several plasmids, that is
insufficient context to decide what to recover.

Show the document name, remote and useful date/status, with direct open/review/
retry actions where permitted. Keep raw identities in optional diagnostics,
retaining native receipt, CAS and cancellation rules. This is a focused recovery
surface change, not a new synchronization model or a general GUI redesign.

## Suggested implementation order

1. Fix D1/D2/D4 together with their owner/caller/serialization fixtures; desktop
   startup presentation D5 and actionable recovery D13 can proceed independently.
2. Address D3 in the import/repository owner while D6 is handled by the scientific
   export/hash owners. Batch shared schema changes before compiling.
3. Apply D8 with those schema changes where practical; evaluate D7 on a real
   workflow before broadening it. D9/D10 are targeted follow-ups.
4. Consolidate release coordination and documentation after the current product
   fixes. No general graph/UI rewrite, SQL-backend replacement, compatibility
   layer or new service framework is justified by these findings alone.

This review proposes work; it does not mark fixes implemented or authorize another
release. The user's product inspection remains the primary GUI acceptance step.
