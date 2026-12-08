# Fifth technical-debt review — 8 December 2026

Three parallel read-only reviews covered scientific execution/protocol output,
frontend state/persistence, and services/AI/storage. Reviewed repository source
`5b8609f`, runtime `58ea459`. The parent traced the important callers and
consolidated the findings below. This is a targeted review, not an exhaustive
security or correctness claim.

R1–R9, S1–S6, F1–F6 and G1–G7 remain completed batches. Several findings concern
separate callers or consequences of the current ownership boundaries; the text
identifies those distinctions rather than reopening removed implementations.
The [project plan](../PROJECT_PLAN.md) owns the current queue.

No product changes, browser, screenshot or application HTTP checks were performed
for this review. A separately arriving macOS CI failure received a test-fixture
correction, described at the end. The previous guarded delivery completed:
port 8082 runs `58ea459`, chat protocol 10, development no-auth, with the existing
reliable database schema 2 preserved.

| ID | Priority | Finding |
| --- | --- | --- |
| H1 | P2 | Primer analysis/protocol naming confuses repeated contributions from one source vector |
| H2 | P2 | Rejected draft edits can remain displayed while actions consume older admitted data |
| H3 | P2 | Cancelled SAML verification releases its existing processing admission early |
| H4 | P2 | Terminal chat response allocations outlive their admission; large encoding runs inline |
| H5 | P3 | Autosave fingerprints every workflow on transient focus/progress changes |
| H6 | P3 | Each draft keystroke reconstructs and validates the complete workspace |
| H7 | P3 | Primer analysis repeatedly admits and hashes the same immutable workflow |
| H8 | P3 | TOPO protocol export repeats the exact selected native projection |
| H9 | P3 | Async AI settings/profile paths perform synchronous private-file I/O and fsync |
| H10 | P3 | An identity macro hides densely formatted lineage declarations from rustfmt |

## H1 — Preserve PCR component occurrence independently of template identity

`core/src/planning/construct.rs:654` gives later contributions from the same vector
a `parent_input`. `core/src/planning/workflow/native_sources.rs:186–203` correctly
normalizes their templates to the shared original input. But
`workflow/primer_analysis.rs:170–195` selects a component by that root input ID
and forces binding at its `start/end`. The actual child occurrence is lost.
`output/lab_protocol/pcr.rs:153–173,200–209` also uses that root component for
naming and analysis.

A valid assembly containing A:100–300, B:100–300 and A:600–800 therefore analyzes
the third PCR against A:100–300. It can withhold an otherwise valid PCR program;
repeated DNA can instead produce incorrect annealing-domain/Tm inference. Its
PCR title can name the wrong source interval.

**Fix:** carry the actual PCR/component occurrence and intended boundaries through
analysis and naming while retaining the original shared template identity.
Preserve full-oligo pairing inference. Do not infer identity from primer names,
choose the first component with the same template, or duplicate source snapshots
to avoid the aliasing. Update current DTOs/callers and versions if necessary.

**Verify:** two distinct contributions from one vector plus a second vector;
correct independent primer analyses, interval titles and complete HTML/PDF PCR
instructions. Include repeated sequence and stale-occurrence bindings.

## H2 — Keep visible form values consistent with accepted draft state

`web/src/workspace/drafts.rs:152–159` discards `replace` errors after publishing
the global error message. Inputs such as `primers/primer_pair_editor.rs:139–141`
have already changed their DOM value. Rejection changes neither the draft signal
nor the accepted asset, so the control can continue displaying rejected primer
DNA while Apply uses the older admitted oligo. Clearing an assembly name is
another ordinary rejection trigger (`assembly_workspace.rs:881`; draft name
validation in `assembly/draft/model/mod.rs:286,411`). Copy actions at
`primer_pair_editor.rs:122–136` also announce success unconditionally.

G3's atomic model/asset admission is correct; this finding concerns the form's
visible value and subsequent actions after rejection.

**Fix:** return admission results to form actions. Restore rejected controls to
the accepted value, or explicitly retain an invalid editing buffer and prevent
application until it is accepted. Handle incomplete text deliberately. Run
success transitions only after acceptance. Merely notifying the unchanged draft
signal is insufficient where a memo suppresses equal values. Do not restore raw
signal write traits or relax workspace bounds.

**Verify:** rejected text/select/copy edits preserve both model and asset, keep
the displayed value honest, and cannot apply hidden older values or claim success.

## H3 — Retain SAML processing admission until native verification ends

`server/src/account_http.rs:621` acquires an existing two-slot account permit,
then awaits `BrowserProvider::complete`. The SAML branch at
`server/src/identity.rs:37–45` starts a blocking parser/signature verifier without
transferring that permit. Cancelling the callback drops the handler's permit
while verification continues. The permit only enters a later blocking closure
for account commit at `account_http.rs:637`.

**Fix:** keep the existing owned admission alive through actual SAML verification
and account commit, including after caller cancellation. Async-only cancellation
can still release capacity when its work has actually ended. This restores an
existing resource bound; production login fairness/rate limiting remains out of
scope.

**Verify:** pause native verification, cancel its HTTP owner, and prove that its
slot stays occupied until verification exits; preserve callback/link/state checks.

## H4 — Own large terminal chat frames through their backing allocations

`server/src/chat/stream.rs:69` puts the chat permit inside the answer future.
Completion clears that future at line 37, releasing admission before terminal
encoding at line 49. A workflow proposal can contain 8 MiB
(`chat-protocol/src/proposal.rs:4`). Slow clients can retain successive completed
response allocations while new chats acquire the released slots. Encoding also
allocates/copies the large frame synchronously on the async worker
(`chat-protocol/src/lib.rs:404–409`).

Other server responses already retain admission in their backing `Bytes` owner,
including after the body yields its frame (`server/src/lib.rs:862`).

**Fix:** encode large terminal responses off async workers under retained
admission and attach that existing lease to the emitted backing bytes until their
last reference drops. Reuse the current response ownership pattern, keeping
cancellation, authorization and terminal-frame validation intact. No new login
admission policy is proposed.

**Verify:** hold a terminal data frame after dropping its body; its capacity must
remain occupied until the final frame reference is released. Check cancellation
while encoding and revocation before delivery.

## H5 — Subscribe autosave to authored workflow changes

`web/src/library/persistence/controller.rs:450–456` calls `records()`, which tracks
and clones `workflows.entries.get()` at line 151. Each entry reaches
`library_documents.rs:533–541` and `Workflow::fingerprint()`
(`core/src/planning/workflow/mod.rs:1361–1364`), traversing its complete postcard
representation. `web/src/workflow/view.rs:735–740` changes only focus but
invalidates that same signal. Progress/error updates have the same dependency.

G7 removed the attachment mirror. This distinct autosave path still performs
whole-workflow traversal on transient presentation changes.

**Fix:** subscribe to a whole-session authored-data projection using the existing
`data_generation` concept. Include insert/remove/restore and generated workflow
replacement. Read full entries untracked only when that projection changes;
preserve actual persistence lifecycle and document selection semantics.

**Verify:** focus/running/error updates invoke no workflow fingerprinting;
authored changes, insertion/removal and restored/generated workflows still save.

## H6 — Avoid complete workspace work for each text edit

Primer input calls `State::replace` (`workspace/drafts.rs:143–144`), which requests
App's full snapshot (`app/mod.rs:1116–1131`). This clones retained models/assets
(`workspace/session.rs:399–410`; `core/src/documents/history.rs:545–550`), serializes
the workflow session, and calls complete admission. Admission then validates
unchanged revisions and hashes every attachment
(`workspace/admission.rs:167–171`; `core/src/documents/workspace.rs:272–282,415–417`).

A single primer-name character therefore scans unrelated retained DNA, original
files and history on the browser thread. This is confirmed work placement and
complexity, not a measured latency claim.

**Fix:** retain an admitted immutable frame/footprint in the existing workspace
admission owner and validate the actual draft-asset delta. Invalidate the receipt
on relevant workspace mutations. Preserve full validation for imported/restored
or changed scientific data, exact source bindings, aggregate byte accounting and
G3's atomic publication. Avoid a second general persistence/cache framework.

**Verify:** unchanged scientific revisions/assets are not rehashed during text
edits; changed sources invalidate the receipt, and near-capacity rejection remains
atomic for the current full-frame bound.

## H7 — Share one native primer-analysis frame within its phase

`workflow/primer_analysis.rs:90–98` computes the request revision; `analyze` computes
it again at line 206; `Report::validate_for` computes it a third time at line 405.
Each revision validates workflow structure, preflights the complete bounded
payload and hashes it (`124–162`). Protocol generation repeats these passes per
PCR through `output/lab_protocol/pcr.rs:200`.

**Fix:** retain one admitted immutable analysis frame/fingerprint within native
execution and share an admitted workflow frame across native protocol-stage
analyses. Keep externally received reports independently validated. Coordinate
this with H1's explicit occurrence binding; do not cache by an incomplete key or
skip independent target checks.

**Verify:** count admissions/hashes for a single request and a multi-PCR protocol;
preserve numerical results and stale-report/changed-source refusal while removing
repeated complete-workflow passes.

## H8 — Consume the already projected intended TOPO product

`workflow/topo.rs:142–158` proves which orientation request is the selected one,
then projects that exact request/selection at `160–164` and discards its native
product. `output/workflow_protocol.rs:117–120,135–144` projects the intended row
again from the same immutable source frame, request, component and reference
seed. Each reaches `cloning/topo/mod.rs:1642–1643`, preparing and executing the
physical graph again.

S6 already fixed prefix replay. This finding is a duplicate selected-product
projection, not the necessary evaluation of different orientations.

**Fix:** retain the fresh selected `Product` in `InspectedPreparation` and consume
it only for the exact intended appendix row. Keep distinct alternatives freshly
calculated and maintain exact source/options/strand/selection bindings. No generic
cache or serialized graph authority is needed.

**Verify:** one selected graph execution during protocol generation, with unchanged
alternative orientations and stale-selection rejection.

## H9 — Move complete private-settings transactions off async workers

Shared settings save directly in `server/src/chat.rs:101`; preference reads/writes
and initial instruction reads do likewise at `274–286,352`. Personal profile paths
call synchronous storage from async methods (`chat-host/src/personal.rs:122,318`).
The private store writes files and calls file/directory `sync_all()`
(`chat-host/src/store.rs:213–218`). Slow storage blocks the runtime thread and an
async timeout cannot preempt that synchronous poll.

**Fix:** offload complete owned read/edit/commit sections, preserving the existing
profile/config locking and actual admission through completion. Keep saved
configuration and published runtime configuration consistent under cancellation;
do not just await a write and then separately publish state. Keep synchronous
storage usable by its synchronous owners; no new cache/framework is required.

**Verify:** a controlled paused storage operation does not block unrelated async
work, retains its ownership after cancellation, and cannot leave saved and runtime
configuration inconsistent.

## H10 — Remove a useless wrapper and restore readable source declarations

`core/src/material/lineage.rs:20` defines an identity macro:
`($($i:item)*) => { $($i)* }`. It adds no derives, validation or other behavior.
Its body wraps explicit DTO declarations such as `RunRecord` at line 50, placing
many independent fields on one source line. Rustfmt treats the invocation body
as tokens, so formatting the file leaves this dense source intact.

**Fix:** remove this identity wrapper and format the ordinary declarations.
Retain useful macros that generate derives or real shared logic. Other touched
macro bodies should remain readable without expanding useful macros. This is a
source-readability issue, not a request to count compiler expansion or split
owners to game file limits.

**Verify:** targeted formatting, unchanged declared fields/attributes and current
serialization behavior, then the ordinary repository layout inventory. No new
format/version or compatibility layer is warranted.

## Cohesive implementation order

Prioritize H1–H4. Scientific occurrence binding and receipt reuse (H1/H7), form
rejection and admission performance (H2/H6), autosave invalidation (H5), SAML lease
ownership (H3), terminal chat ownership (H4), TOPO product reuse (H8), and private
settings transactions (H9) have identifiable owners suitable for parallel edits.
Assign overlapping owners to the same worker; finish a coherent batch before
native/WASM verification. H10 is a small parent-owned readability cleanup.

Layout inventory: 2,036 Rust files in 375 directories, zero violations. App's
existing 4,543-line warning remains tracked; the reviewers did not identify a
justified new file-splitting project. Production login fairness/rate limiting,
BAM/BAI and other existing scope exclusions remain unchanged.

## Independent CI follow-up

For `58ea459`, Ubuntu, Windows and web checks passed. macOS failed one model-server
fixture: `personal.rs:1071` read returned `WouldBlock` (OS code 35), then model
discovery failed at line 1261. The 62-test host run finished in 1.97 seconds;
this was not expiration of its configured five-second socket read timeout.
Evidence: `/big/temp/collagene2-fifth-ci-macos.log`, job `147092549225`.

The fixture's listener is nonblocking, and its accepted socket was never explicitly
put into blocking mode. The correction sets the accepted socket to blocking before
its existing read/write timeouts. Request/body bounds, deadlines, scientific
assertions and the nonblocking accept/shutdown loop are unchanged. Obsolete
Windows-only phase markers are removed; the failure-preserving teardown remains.
This identifies a concrete portability defect; it does not prove that the earlier
unreproduced Windows abort had the same cause.

The correction is test-only. Native harness compilation and both existing
shared-provider regressions passed with the established shared Cargo selection
(two passed, zero failed). Evidence: `/big/temp/collagene2-fifth-ci-fixture-native.log`
and `/big/temp/collagene2-fifth-ci-fixture-test.log`. Audit workers ran no builds or
tests. No preview rebuild is required; platform CI reruns in the background.

## Implementation batch

H1–H10 are implemented in a coordinated batch (`0e1e470` plus the focused
compiler corrections). Native and WASM verification are in progress. Parallel
workers did not run independent builds.

- **H1/H7:** explicit current PCR interval/occurrence bindings survive shared
  input normalization, bottom-strand templates and appended stages. Native product
  uniqueness and geometry are verified independently. Primer analysis reuses one
  immutable admitted workflow frame and preserves its complete 16 MiB analysis
  JSON bound with an exact small-argument delta. External reports still validate
  independently.
- **H2/H5/H6:** fallible controls restore actual accepted DOM values after refusal;
  copy/page/action follow-ups run only after acceptance. Bounded unfinished names
  remain editable. One existing admission owner retains an immutable validated
  frame, exact footprint and pinned source checks, invalidated synchronously by
  relevant persisted changes. Only the changed draft asset is hashed/replaced.
  Autosave uses equal-valued domain-context/authored projections and immutable
  workflow record snapshots, so transient changes and excluded draft context do
  not fingerprint unchanged workflow DNA.
- **H3/H4:** existing admission leases follow SAML blocking verification and
  terminal chat encoding through actual completion after cancellation. Chat leases
  belong to the emitted backing bytes, including clones/slices after body drop;
  authorization is checked again after encoding.
- **H8:** the intended TOPO appendix row consumes its exact fresh selected
  product. Distinct alternatives remain independently calculated.
- **H9:** private store access runs complete owned operations off async workers.
  Profile/file guards remain alive through actual reads/commits; files unlock
  before the in-process edit gate. Shared configuration saves and runtime
  publication share one native operation, with a current administrator check.
  Credential rotation remains account-scoped and sign-out owns local commit plus
  remote revocation across cancellation.
- **H10:** removed only the identity lineage DTO wrapper and formatted the
  ordinary declarations. Useful derive/logic macros remain.

Current affected versions are worker 174, candidate 49, workspace plan 47,
scientific engine `science-57`, workflow 14, workflow session 9 and library-service
wire 6. Standalone native documents remain 2; file-service context 3, chat wire 10,
source gateway 4 and publication closure 7 do not change shape. Unsupported old
internal versions are rejected without decoders, adapters or migrations.

The initial WASM check collected three distinct issues: an Option/Result catalog
conversion, ambiguous error inference in asset admission, and one remaining
nested setup callback. Those are corrected as a batch; the native and corrected
WASM checks continue in the background. No browser/application HTTP checks were
used for implementation acceptance. Final verification/delivery evidence follows.

## Final verification

All H1–H10 implementations are complete in runtime `30a6bc1`. Coordinated native
harness compilation, the final WASM check and the production backend build passed.
**281 focused cases passed**: 278 scientific/protocol/editor/service regressions
across 25 harness groups, plus three receipt-boundary tests run in parallel.
No cases were ignored and no focused group failed. The complete result record is
`/big/temp/collagene2-fifth-fixes-20261208-verification.json`.

Coverage includes repeated-source PCR interval/Tm/protocol identity, bottom-strand
coordinates and independently ambiguous native products; complete primer-analysis
JSON bounds; stale stage/source refusal; selected TOPO projection reuse; exact
workspace footprint and atomic rejection; unchanged-Memo display restoration;
SAML and terminal-frame leases through cancellation; and private-profile/shared
configuration ownership through native I/O completion.

Windows CI exposed two test-only issues outside the selected groups: a workflow
header assertion still expected 13 instead of current 14, and simultaneous
receipt fixtures shared PID/timestamp directory names on a coarse clock. Commit
`56583bf` updates that assertion and adds a process-local atomic directory suffix.
The three receipt tests passed locally; full platform CI is rerunning in the
background. This does not change scientific behavior or weaken assertions/bounds.
The production prefix of the core file is byte-identical; its test suffix permits
only the exact assertion correction, and the complete receipt fixture is pinned
by its reviewed Git blob in the guarded delivery. The actual verified runtime,
backend and frontend artifact remain identified as `30a6bc1`, never relabelled.

Final layout inventory: 2,037 Rust files, 375 directories, zero violations; the
existing 4,557-line App warning is reviewed as dependency/callback wiring only.
Formatting targeted changed Rust files. No browser/screenshot acceptance checks
were performed. Matching preview delivery runs under the existing listener,
immutable-asset, configuration, schema-2, development no-auth and rollback guards.

### Preview delivery

Guarded delivery completed: port 8082 runs `30a6bc1`, PID 1336062, chat protocol 10,
worker 174 and `0.0.5/science-57`. All 14 immutable frontend assets (90,319,534
uncompressed bytes) came from its exact matching CI artifact and passed digest
and native-payload checks. Backend SHA-256 is
`2f7ac9a23976b6876bbb8594c44e00deee790381815bc5afc76a17bb50cbeadb`.
The existing configuration/storage identity, development no-auth and database
schema 2 were preserved; no database reset or migration occurred. The guarded
postdeployment settings smoke passed. Receipt:
`/big/temp/collagene2-chat-preview-delivery.json`.

Fixture-only `56583bf` CI remains in the background:
[platform checks](https://github.com/henriksson-lab/collagene2/actions/runs/48022346080)
and [desktop builds](https://github.com/henriksson-lab/collagene2/actions/runs/48022346143).
No new release/tag was requested for this maintenance batch.
