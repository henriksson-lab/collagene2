# Feature gaps and technical debt — 4 December 2026

Source checkpoint: `b527617`. Three parallel source reviews covered cloning features,
workflow/UI architecture, and native security/data integrity. This report is evidence
for the [current project queue](../PROJECT_PLAN.md#current-audit-queue-5-december-2026),
not a second implementation plan. The original finding evidence below describes that source checkpoint. A1 and
A3–A12 now have source fixes in the shared integration batch; native compilation and 190 focused cases pass.
Matching frontend compilation, staging and scoped preview HTTP checks pass. A2 is excluded by the user. Source changes retain the existing plan,
workflow, material and storage owners.

The review used source inspection, existing implementation records and direct parsing
of the generated DpnI example HTML. No compiler, scientific test suite, browser, CDP,
application HTTP or live-provider checks ran. The source layout gate passed: **1,917
Rust files / 353 directories**, zero violations and zero 3,000-line warnings.

## Implementation follow-up

| Finding | Current implementation |
| --- | --- |
| A1 | Bounded serialized captures, derived-resolution coordination and awaited library collection. |
| A2 | Excluded by the user. |
| A3 | Sequential lab stages and consistent source/alternative references; internal causal indices preserved. |
| A4 | Explicit backbone selection or visible unique-longest inference; tied choices require a role. |
| A5 | Common In-Fusion, TOPO preparation/kit, physical Gateway BP/LR/MultiSite LR, single-fragment Gibson/HiFi and broader admitted Golden Gate recipes. |
| A6 | Nine guarded current-tab WebMCP tools and native immutable-workspace workflow read/edit/resolve/export with native schema discovery. |
| A7 | Persisted shared chemistry and chemistry-bound annealing overrides, reused in metrics/export. |
| A8 | Active-only surfaces with bounded Entry-owned conditions/spacer/scale drafts and lifecycle cancellation. |
| A9 | Borrowed render selectors and exact incremental per-entry/session admission. |
| A10 | Measured compact/RNA and folder profiles; atomic hosted/offline imports, mapped identities/references and joint source-publication checks. |
| A11 | Standalone oligo annealing removed from wizard choices; native operations retained. |
| A12 | Capture invariants moved to WorkspaceSession; cohesive test grouping with explicit registration/inventory checks. |
| A13 | Current queues/versions/counts refreshed. |

An additional publication issue found during implementation is guarded in capture,
host and repository owners: a selected document cannot accidentally transmit other
records in an indivisible foreign original. Reviewed complete source batches are
validated jointly; private originals stay byte-exact and read access grants no
publication approval. Current validation status is recorded in
[implementation status](../IMPLEMENTATION_STATUS.md).

## Findings

### A1 — Rapid component collection collides with concurrent updates

**Priority: P1, common workflow reliability.** Two sends to the same workflow can
snapshot the same fingerprint. The first commits; the second is rejected with
“Workflow changed while collecting source.” Automatic resolution can also replace
the workflow while capture is pending. This is a safe conflict rejection, not silent
sequence corruption, but interferes with rapid library assembly.

Evidence: [capture snapshot and asynchronous work](../../crates/web/src/workflow/view.rs#L320),
[commit guard](../../crates/web/src/workflow/view.rs#L400),
[derived result installation](../../crates/web/src/workflow/view.rs#L749).

Keep collection admission/serialization in the existing Controller: a bounded
per-workflow capture lane, with source captures frozen at the gesture. Coordinate
it with automatic resolution; distinguish authored changes from derived updates.
Preserve workspace/connection/source guards and cancellation. Do not remove the CAS.

### A2 — Production sign-in admission can be monopolized

**Excluded from the current fix batch by the user (4 December 2026).**
Production sign-in hardening is retained here as an audit observation, outside
the authorized implementation scope. Two global account
permits are acquired before request-body reading and held through expensive password
verification and response delivery. Config, Session, Login and SSO completion share
the pool. Slow unauthenticated requests or repeated password attempts can monopolize
it; password verification has no attempt-rate/backoff policy.

Evidence: [account admission](../../crates/server/src/account_http.rs#L113),
[shared permit pool](../../crates/server/src/lib.rs#L248),
[password verification](../../crates/accounts/src/store.rs#L126).

Separate lightweight session/config polling from expensive login admission. Add
bounded attempt throttling and login-specific work admission. Preserve the existing
body timeout. Test slow/concurrent requests and legitimate sign-in availability. This is
a production hardening gap; authorized development no-auth is not a finding.

### A3 — Laboratory stage numbers and source references use causal indices

**Priority: P2, protocol correctness.** The current DpnI example prints
`1. PCR`, `1. DpnI`, `2. PCR`, `2. DpnI`, `3. Gibson`. Staged digests can similarly
produce several laboratory stages for one scientific operation. Reagent/source
labels also print causal step numbers, so changing only headings would make those
references misleading.

Evidence: [HTML headings](../../crates/core/src/output/bench_protocol.rs#L474),
[PDF headings](../../crates/core/src/output/pdf/bench.rs#L51),
[source labels](../../crates/core/src/output/lab_protocol.rs#L245).

Give displayed laboratory stages a consistent sequential numbering and map every
visible source reference to that numbering. Keep internal `step_index` for causal
association; no second persisted scientific plan is needed.

### A4 — Overlap mixture ratios silently treat the first component as backbone

**Priority: P2, practical recipe correctness.** For two-/three-fragment overlap
assemblies, the first fragment gets backbone weighting and subsequent fragments
get insert weighting. Component order is freely chosen; rotating an equivalent
circular arrangement can change suggested amounts without changing the construct.
This concerns the laboratory recipe, not failure of sequence reconstruction.

Evidence: [amount weights](../../crates/core/src/output/lab_protocol/assembly.rs#L55),
[overlap settings](../../crates/core/src/planning/workflow/overlap.rs#L20).

Use a meaningful backbone role or a transparent, reviewed inference. If the role is
ambiguous, expose the small relevant choice or use a genuinely supported role-neutral
recipe. Do not infer the role from circular display order.

### A5 — Selectable methods have incomplete practical recipe coverage

**Priority: P1 feature completion.** In-Fusion, TOPO and Gateway can produce designs,
but their laboratory export still lacks admitted kit setup. A placeholder asking for
setup is not fillable through the current workflow settings. Single-fragment
Gibson/HiFi recircularization is generated but also lacks a recipe; the overlap
recipe currently admits only two–six fragments. Known BbsI/SapI Golden Gate and
larger-reaction limits also remain documented.

Evidence: [In-Fusion and fragment-count admission](../../crates/core/src/output/lab_protocol/assembly.rs#L15),
[unsupported-operation recipe fallback](../../crates/core/src/output/lab_protocol.rs#L453),
[single-fragment generation](../../crates/core/src/planning/workflow/overlap.rs#L131).

Finish common pinned kit recipes within the current native recipe owner, starting
with common selectable methods and single-fragment recircularization. Preserve
actual finishing/rescue chemistry. Missing recipes are an acknowledged unfinished
capability, not a reason to invent generic instructions or add a new executor.

### A6 — Current Workflow tabs are disconnected from AI tools

**Priority: P1 feature completion.** WebMCP reads the separate assembly draft;
current Workflow tabs and their builder state are not its source. Native MCP also
lacks integration with this Workflow-document owner. Existing scientific/assembly
AI tools work, but do not let an AI operate the user's current workflow tab.

Evidence: [WebMCP registration](../../crates/web/src/ai/web_mcp.rs#L130),
[assembly-draft context](../../crates/web/src/app/mod.rs#L692).

Connect read/update/resolve/export actions to the existing Workflow representation
and native jobs, with exact workflow/workspace revision guards. Define the live
browser-tab versus saved native/library document boundary explicitly. A graph
editor is not a prerequisite.

### A7 — Workflow primer chemistry is fixed despite existing richer kernels

**Priority: P2 feature integration.** Builder metrics and PCR recipe calculations
both use default thermodynamic conditions. The standalone primer panel already
has an adjustable conditions editor and mixed-ion calculations. Those choices do
not carry into the workflow or its PDF.

Evidence: [workflow request defaults](../../crates/web/src/workflow/primers/view.rs#L405),
[protocol defaults](../../crates/core/src/output/lab_protocol/pcr.rs#L172),
[existing conditions editor](../../crates/web/src/primers/primers.rs#L428).

Reuse one persisted workflow conditions setting for analysis and export; include
condition identity in annealing-override freshness. Extend existing owners, not a
second thermodynamics implementation. The core already has mixed-ion correction,
bounded energy-based structures and constrained placement; older plan wording
must not cause those to be implemented again.

### A8 — Hidden workflow editors still retain views and start analysis

**Priority: P2 responsiveness.** Every workflow's full view remains mounted, with
only `hidden` controlling visibility. Main resolution checks the active tab, but
component restriction and primer effects do not. Restoring many workflows can
start native jobs for invisible editors and retain all maps/controls.

Evidence: [all-entry rendering](../../crates/web/src/workflow/view.rs#L845),
[visibility](../../crates/web/src/workflow/view.rs#L1074),
[restriction effect](../../crates/web/src/workflow/enzyme_view.rs#L400),
[primer effect](../../crates/web/src/workflow/primers/view.rs#L414).

Keep durable Entries in Controller; mount the active working surface or explicitly
gate native analysis by active visibility. Preserve draft values, cancellation and
revision guards when switching tabs.

### A9 — Input/render paths clone and admit whole sessions synchronously

**Priority: P2 responsiveness.** Primer edits reach session-wide admission, which
clones/encodes all workflow documents and snapshots the full workspace. Presentation
getters also clone entire workflows, including String-backed DNA and annotations.
This proves work scales with unrelated retained documents; this audit did not
measure typing latency or frame rate.

Evidence: [whole-workflow getter](../../crates/web/src/workflow/view.rs#L527),
[admission](../../crates/web/src/workflow/view.rs#L537),
[workspace snapshot](../../crates/web/src/app/mod.rs#L1065),
[primer edit path](../../crates/web/src/workflow/primers/view.rs#L236).

Use borrowed/narrow selectors and local edit admission with maintained aggregate
resource accounting. Keep full validation at persistence/publication boundaries.
Measure the changed hot path with representative libraries during a normal batch;
do not start a broad optimization project from bundle size alone.

### A10 — External migration remains profile-limited

**Priority: P2 agreed feature coverage.** SnapGene rejects compressed primary
sequence/RNA packets and unadmitted cookie revisions. Geneious ZIP import admits
only the measured single-member container, not general folder/project dependencies.
Migration publishes histories into one workspace and retains source paths as
provenance; this is not foreign folder-hierarchy migration.

Evidence: [SnapGene revisions](../../crates/core/src/formats/snapgene/mod.rs#L409),
[primary packets](../../crates/core/src/formats/snapgene/mod.rs#L448),
[Geneious container](../../crates/core/src/formats/geneious/container.rs#L47),
[migration publication](../../crates/core/src/formats/migration/application.rs#L138).

Use authentic versioned paired fixtures to extend these existing adapters and
folder/dependency mapping. Preserve original bytes, distinct document occurrences
and fidelity notices. Existing compressed history support does not imply compressed
primary-sequence support. Keep the [format matrix](../FORMAT_DELIVERY_MATRIX.md)
profile-specific.

### A11 — Small requested wizard cleanup remains

**Priority: P3.** Standalone oligo annealing remains in the wizard despite the
user's request to remove it there. Keep the native operation for larger protocols.
Evidence: [method choice](../../crates/web/src/workflow/method_view.rs#L119).

### A12 — App ownership and directory headroom need attention at the next edit

**Priority: P3, before further growth.** App is 2,891 lines; whole-document capture
construction repeats selected-document capture invariants. Move these invariants
and immutable source binding into the existing workspace/document owner, leaving
App as wiring. Do not split App into arbitrary files to satisfy a metric.

Evidence: [whole capture](../../crates/web/src/app/mod.rs#L204),
[selected capture](../../crates/web/src/app/mod.rs#L2111).

Two directories already have the allowed maximum of 20 direct Rust files:
`crates/core/tests/formats/sequences` and `crates/mcp/tests/analysis`.
Group cohesive registered test domains before adding siblings, preserving Cargo
discovery and the test inventory. Web workspace has 18 direct files. There is no
present size/count violation.

### A13 — Current planning/status documents drifted from source

**Priority: P2 planning accuracy; addressed by this documentation batch.** Current
format headers still named workflow 8/session 3/worker 166, despite actual
11/6/169. Some “current” catalogue summaries still said 41 identities/47 forms;
the builtin edition is `2026-12-04.1`, 250 identities/287 formulations. The
restriction/primer queues also mixed delivered kernels with open integration work.

This batch refreshes the current queue, format/count summaries and refactor
priorities. Dated implementation records remain historical evidence, not separate
unfinished plans. Catalogue counts alone do not prove complete current NEB coverage
or complete per-formulation condition data.

## Boundaries and optional follow-ups

Workflow-local DNA concentrations would let the existing mixture calculations
produce numeric pipetting volumes; that is reaction setup, not inventory. It is
lower priority than correct roles/recipes. Missing literal Primer3/MSA ports,
mobile, OpenGel, ELN/inventory/freezers/barcodes/stocks, instruments, scheduling,
organizational reporting and deferred BAM/BAI are not newly discovered gaps.

The inspected paths did not establish a new XSS, cross-user access or digest-source
integrity defect. This bounded source review is not an exhaustive security proof.
The 85.36 MB WASM artifact and long local compilation are known delivery costs;
the dominant symbol/dependency causes were not measured here. No broad crate or
transport redesign is justified by this audit alone.
