# Follow-up technical-debt review — 7 December 2026

Source reviewed: `85fab6c` (product code `e02d116`). Three parallel read-only
audits examined remaining scientific, storage/AI and frontend integration paths
after the preceding R1–R9 batch. Findings were consolidated and their callers
checked. No code changes, compiler runs, browser checks or application HTTP
checks were performed for this review. Background CI monitoring is independent.

This is a targeted review, not a claim that every source path was audited.
The [project plan](../PROJECT_PLAN.md) owns the current implementation status. Previously completed
fixes remain completed; the findings below address additional paths or aggregate
contracts. Existing product exclusions remain, including production login rate
limiting/fair admission and the BAM/BAI deferral.

| ID | Priority | Finding | Cohesive fix |
| --- | --- | --- | --- |
| S1 | P2 | Selected desktop MCP sources have inconsistent original-container access | Separate selected scientific access from permission to export indivisible originals |
| S2 | P2 | Sequence-import futures can access disposed UI owners | Reuse owner/workspace/connection tickets and cancellable native requests |
| S3 | P2 | Imports can accumulate excessive sources or commit an unsavable workspace | Admit deduplicated bytes incrementally and validate the full staged frame before installation |
| S4 | P2 | Lab tree import counts binary originals as numeric JSON | Reuse raw-byte plus bounded-metadata accounting |
| S5 | P2 | Token refresh holds an owner-wide lock across network I/O | Separate account rotation ownership from short profile read/commit sections |
| S6 | P2 | TOPO protocol appendices replay already-evaluated preparation | Supply the fresh evaluation's exact prefix material to appendix construction |

S1 is a selected-source capability/privacy issue. S2–S5 affect lifecycle,
resource admission or availability. S6 is a concrete remaining reconstruction
reuse/refactoring opportunity; no false biological result was established there.

## S1 — Make desktop MCP selection scope consistent

[The workspace branch](../../crates/desktop-mcp/src/lib.rs#L127) uses the
public-publication `document_closure` gate for a selected private saved plasmid.
A plasmid whose indivisible Collagene original contains other project records
therefore fails local MCP preload with `Error::Closure`.

Conversely, [the native-document branch](../../crates/desktop-mcp/src/lib.rs#L150)
preloads its complete version-2 source package. The MCP
[native export path](../../crates/mcp/src/tools/sequence/mod.rs#L681) can export
that retained original project, including records that were not selected.
This conflicts with the [documented selected-source scope](../DESKTOP_MCP.md#L34),
which promises that unrelated private documents do not enter the session. The
finding concerns selected desktop MCP preload, not ordinary browser chat's
scientific-only typed molecule preload.

Define one policy for selected molecule/history access and separate access to
indivisible original files. The existing typed scientific molecule preload can
avoid granting original blobs; history/material access needs an equivalent
carefully bounded scientific scope. Alternatively, require the full original
record roster before granting blob export. Do not merely switch the workspace
branch to a private closure: that would also grant the unselected raw records.

Verify both NativeDocument and WorkspaceArchive selections with an unselected
record sentinel. Selected scientific inspection should work, original export
must obey its explicit grant, and genuine selected material ancestry must remain
available without inventing verification authority.

## S2 — Own sequence import across every await

[Ordinary upload](../../crates/web/src/io/controller.rs#L120) and
[paste/review import](../../crates/web/src/io/import_dialogs.rs#L412) spawn file or
native-parsing futures that later access signals through `get_untracked()` and
`set()` without an owner-alive guard. Epoch checks protect replacement of a live
workspace, but logout/account replacement can dispose the complete App owner.
Delayed completion can then access disposed signals and panic the WASM app;
native work is not cancelled when that owner goes away.

Reuse the existing workflow-import lifetime pattern: capture owner lifetime,
workspace epoch, connection and request identity before the first await. Use the
cancellable native helper, and guard success, error and cleanup paths. A rejected
or disposed completion must not install documents or present messages in the
replacement session. Preserve intentionally concurrent imports within the same
live owner. This is a shared import lifecycle fix, not a new import framework.

Verify logout, identity/connection changes and workspace replacement during file
read and native parsing, including late failures.

## S3 — Admit the complete staged import before retaining or committing it

[WorkspaceSession::add_import](../../crates/web/src/workspace/session.rs#L504)
checks attachment bytes against 128 MiB separately, then calls `add_documents`,
whose admission checks current document heads against 64 MiB/count limits.
Neither check validates the combined proposed workspace, including retained
revisions, history and attachments, before signals are installed. For example,
a valid frame containing about 30 MiB of normalized models and 90 MiB of source
files can accept a further 10 MiB padded-XML original with tiny DNA. Both separate
limits pass, while the combined frame exceeds the 128 MiB archive limit and
cannot be saved. The sources-empty fast path also lacks aggregate admission.

There is an earlier accumulation problem in
[the multi-file upload loop](../../crates/web/src/io/controller.rs#L425).
`source::merge()` bounds each incoming source collection and the aggregate file
count, but not the aggregate target bytes. The loop checks only molecule bytes
and count. Many distinct, individually valid originals with large comments and
small DNA can accumulate gigabytes in the browser before the final report is
rejected. Browser memory can be exhausted before that final admission runs.

Use one bounded staged-import owner. Charge deduplicated original bytes and
metadata incrementally before retaining each result; then validate the full
proposed frame using the existing workspace admission contract before installing
documents and attachments atomically. Keep import, UI and archive limits
explicit. Do not replace them with a higher limit or check only current heads.

Verify early rejection of a multi-file byte overflow, rejection of a combined
workspace overflow, unchanged prior signals after rejection, and no double
charge for an already retained source hash.

## S4 — Count retained binary sources as binary bytes in lab tree admission

[tree_sources](../../crates/library-host/src/lib.rs#L337) measures
`(frame.molecules, frame.sources)` using `bounded_json::size`. Original byte
vectors expand into numeric JSON arrays, although the actual payload is binary.
A native document with tiny DNA and roughly 16 MiB of ASCII XML commentary fits
the 32 MiB document and 64 MiB tree-import bounds but can fail admission solely
because that JSON accounting expands beyond 64 MiB.

Use raw source-byte counts plus bounded model/metadata accounting, as
[ImportReport::retained_bytes](../../crates/core/src/formats/sequence/mod.rs#L196)
already does. Reuse an authoritative retained-source accounting owner instead
of maintaining another interpretation. Preserve the aggregate caps, closure
review and atomic mutation behavior. Verify a legal source beyond the numeric
JSON inflation threshold, plus genuine aggregate overflow rejection.

## S5 — Keep unrelated AI operations independent of token refresh

[Credentials::connection](../../crates/chat-host/src/personal.rs#L43) holds the
owner-wide async gate and profile file lock across `account.refresh().await`.
The network timeout is 20 seconds. Both
[Personal::host](../../crates/chat-host/src/personal.rs#L203) and
[read-only personal settings](../../crates/chat-host/src/personal.rs#L302)
require the same gate.

If full model discovery is renewing an unreachable expired ChatGPT account, a
concurrent local-model chat or simple settings read waits on that unrelated
network operation. Several account renewals can compound the delay. The current
unused-expired-account regression is sequential, so it does not cover this path.

Keep atomic read-only profile snapshots independent of renewal. Separate
per-account refresh/rotation ownership from short owner-profile commit sections,
preserving cross-process refresh-token serialization and lost-update protection.
Recheck sign-out/removal and account identity before committing refreshed tokens;
a delayed refresh must not resurrect a removed registration or overwrite newer
configuration. Add a concurrent discovery/local-chat/settings regression.

## S6 — Reuse preparation material in TOPO protocol appendices

[Protocol export](../../crates/core/src/output/workflow_protocol.rs#L210) obtains
a fresh native evaluation, but its appendix call invokes
[inspect_topo_preparation](../../crates/core/src/planning/workflow/topo.rs#L88),
which builds another
[PrefixReplay](../../crates/core/src/planning/workflow/topo.rs#L146). For a
PCR→TOPO workflow, this re-executes the already evaluated PCR prefix through
[native_sources](../../crates/core/src/planning/workflow/native_sources.rs#L422).

Alternative TOPO orientations require distinct calculations. The common
preparatory prefix does not. Pass the current evaluation's exact source
references/material slots to appendix construction, preserving source and
selection pins. Do not reuse deserialized or historical reports as current
material authority. The new single-evaluation case covers manual PCR; add a
PCR→TOPO case that measures preparation replay separately from required
alternative-orientation calculations.

## Organization and implementation order

Layout inventory: 2,024 Rust files in 374 directories, zero violations. App's
existing 4,575-line ownership warning remains tracked; this review does not add
another generic file-splitting task or propose a broad GUI rewrite.

Prioritize S1's source-capability boundary, then S2/S3 as one coordinated import
lifecycle/admission batch. S4 can share the source-accounting owner developed
for S3. S5 and S6 can be implemented independently in parallel. Keep current
formats and update callers directly; no compatibility scaffolding is needed.
Run one focused native/WASM integration batch after coherent edits; CI remains
background work and user product review remains primary GUI acceptance.


## Implementation record

All six findings are implemented in one coordinated batch:

- **S1:** selected desktop documents and archives use one typed scientific
  admission path. Exact events and native reconstruction ancestry remain;
  separate original containers are not granted. Indivisible embedded foreign
  originals require the complete selected record roster. Native file import
  remains a distinct explicit grant. Browser chat batches its selected molecules
  before applying the same embedded-original policy.
- **S2:** ordinary upload, paste, FASTQ and reviewed imports share an App-owned
  lifetime/workspace/connection ticket. Requests are cancelled on invalidation;
  late success, failure and cleanup paths guard disposed storage. The existing
  six workflow-import ownership tests moved intact to this shared owner.
- **S3:** multi-file results charge unique retained originals before insertion.
  The full proposed workspace, including retained history, candidates and
  attachments, must pass current archive admission before any live signal is
  changed. Source-free imports take the same path.
- **S4:** lab tree imports reuse raw source bytes plus bounded model/metadata
  accounting. Tests cover a valid original above the numeric-JSON inflation
  threshold and genuine aggregate overflow without a catalog mutation.
- **S5:** per-account in-process and OS locks serialize token rotation, while
  owner-wide profile locks cover only read/commit. Native renewal survives caller
  cancellation; delayed tokens merge into current settings without reviving a
  signed-out, removed or replaced registration. Concurrent settings/local-chat,
  profile edits, account replacement and independent-owner regressions are added.
- **S6:** TOPO protocol appendices borrow preparation material from the fresh
  evaluation. The regression checks one PCR-prefix evaluation across HTML/PDF
  construction and rejects material belonging to a different plan.

No wire, database or saved-format versions change. No compatibility scaffolding
is introduced. Source-layout inventory: 2,028 Rust files in 375 directories,
zero violations; App is 4,576 lines. Its one-line import-composition binding
belongs to the current App owner; larger App decomposition remains separately
tracked rather than distributing its methods merely to meet a size metric.

## Verification and delivery

Source `b3be8ac` contains all six fixes and the corrected complete-record
Benchling fixture. Native test-harness compilation, the final focused harness
build, WASM compilation and the preview backend build passed. Only repository
formatting and that test fixture changed after the first native build; passing
cases were not repeated.

| Focused group | Passed |
| --- | ---: |
| Chat host, including refresh concurrency | 56 |
| Shared import tickets and full-frame admission | 9 |
| Desktop MCP selected-source scope and ancestry | 5 |
| Lab boundary and aggregate tree import admission | 13 |
| Library sharing | 9 |
| MCP unit tests | 22 |
| TOPO protocol construction and evaluation reuse | 7 |
| Original source-package formats | 4 |
| **Total** | **125** |

The first desktop MCP run passed four cases; its complete-source fixture failed
because absent annotation lists correctly identify a partial Benchling response.
The fixture now explicitly supplies empty lists and asserts zero unmapped fields;
its focused rerun passed. The source-admission policy was not relaxed.

Targeted Rust 2024 formatting, whitespace checks and the repository layout audit
pass. The queued local Tauri shell check was stopped before compilation: no shell
code changed, and platform CI covers the desktop application. Existing compiler
warnings remain; no browser, CDP or screenshot checks were performed.

[Check CI](https://github.com/henriksson-lab/collagene2/actions/runs/47910877351)
and [desktop/platform CI](https://github.com/henriksson-lab/collagene2/actions/runs/47910877270)
continue in the background. The verified backend is frozen; preview delivery
waits for the exact source commit's frontend artifact, validates its digest and
assets, and preserves development no-auth, current configuration and databases.
It refuses stale source/configuration and rolls back if startup fails. CI or
preview delivery being queued is not a claim that either has completed.
