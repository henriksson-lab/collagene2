# Fourth technical-debt review — 8 December 2026

Reviewed `c4a20e4` (runtime source `f3b2e0f`). Three parallel read-only reviews
covered scientific execution/output, services and frontend ownership. The parent
checked callers and consolidated findings. R1–R9, S1–S6 and F1–F6 remain the
completed implementation batches; the remaining draft paths below were outside
F1's explicit controller mutations.

The audit itself added no builds, tests, browser or application HTTP checks.
Separately, arriving CI failures from the preceding batch were investigated and
the repository publication fixture corrected against the current pooled-source
contract. That follow-up is recorded below. The preview has successfully updated
to `f3b2e0f`, with development authentication disabled and database files preserved.

The [project plan](../PROJECT_PLAN.md) owns the current queue. This is a targeted
source review, not a claim that every path has been audited.

| ID | Priority | Finding | Cohesive fix |
| --- | --- | --- | --- |
| G1 | P2 | Final model-answer failure discards a completed native cloning proposal | Preserve the bounded native result independently of its text wrapper |
| G2 | P2 | Migration Choose/Reassess can access disposed reactive storage | Capture heap lifetime before scheduling and guard every completion |
| G3 | P2 | Assembly/primer draft effects bypass aggregate workspace admission | Stage typed draft and persisted asset together before publication |
| G4 | P3 | Source parsing occupies async executor workers | Put native parsing/provenance work behind an owned processing boundary |
| G5 | P3 | Creating a workflow product evaluates it again during finalization | Share a fresh exact-bound evaluation with run/product finalization |
| G6 | P3 | Protocol gel tables rerun verified digests | Retain bounded same-pass band data in the native evaluation |
| G7 | P3 | Transient workflow UI updates serialize unchanged saved workflows | Remove redundant mirroring or track authored session changes only |

## G1 — Preserve a completed native proposal when model finalization fails

[Session::execute](../../crates/chat-host/src/session.rs#L195) retains a successful
`plan_construct` workflow in its private proposal slot. Only
[completed text handling](../../crates/chat-host/src/conversation.rs#L424) consumes
that slot into an application response. The reserved
[answer-only finalizer](../../crates/chat-host/src/conversation.rs#L450) returns an
error on timeout, provider failure, empty/truncated text or another tool call.
Host then returns failure and the session/proposal is dropped.

A native design can therefore finish near the analysis limit but never reach
the GUI because the final natural-language wrapper fails. Existing finalizer
rejection tests do not first create a successful proposal. This is distinct from
normal successful proposal delivery and reserving the final request itself.

**Fix:** preserve the bounded canonical proposal through a deterministic partial
result when only its model text wrapper fails. Keep native assessment/status and
source pins exact; do not fabricate model or scientific claims. Explicit user
cancellation, authorization loss and retired provider configuration must still
discard the turn as appropriate.

**Verification:** successful native planning followed by each finalizer failure
still delivers the exact workflow with an honest status. Failed planning,
cancelled turns and invalidated providers must not deliver stale proposals.

## G2 — Fix migration-dialog lifetime guards before any reactive access

[Choose's deferred scope check](../../crates/web/src/io/migration/mod.rs#L168)
reads `generation` before its alive guard, and the guard itself reads a
`StoredValue`. Both the
[Choose completion](../../crates/web/src/io/migration/mod.rs#L262) and
[Reassess completion](../../crates/web/src/io/migration/mod.rs#L330) access that
reactive storage after awaiting native/file work. Closing the migration modal
disposes it; native cancellation can still produce a late completion/error.

Cleanup sets the heap `Rc` false, but accessing its disposed `StoredValue` to
read that flag can already panic. Apply captures the heap flag before scheduling
and demonstrates the correct existing pattern. The ordinary import and Find
owners fixed earlier are separate paths.

**Fix:** capture the heap lifetime/cancellation guard before scheduling Choose
and Reassess, and check it before every signal/StoredValue read or write. Preserve
generation, workspace and native-session checks, including late failures.

**Verification:** delayed file reads and native success/failure after modal
disposal touch no reactive storage; a superseded review cannot clear or replace
the newer operation's state.

## G3 — Admit draft state and its persisted asset atomically

[Draft observers](../../crates/web/src/workspace/drafts.rs#L43) encode assembly and
primer drafts and write their attachments directly. They do not use the shared
workspace mutation admission owner. Editable draft state is already published by
[assembly capture](../../crates/web/src/assembly/draft/assembly_workspace.rs#L284)
and [source-order editing](../../crates/web/src/assembly/draft/source_order/view.rs#L65)
before the observer persists it; App's capture callback does not perform an
aggregate admission check.

The draft-specific 32 MiB/8 MiB limits do not establish the 128 MiB workspace
bound. For example, a valid near-127 MiB frame containing a 7 MiB active sequence
can accept that sequence into an individually valid captured-source draft. Its
serialized draft then pushes the full workspace beyond its save/export bound.
The previous F1 batch updated explicit controller mutations; these reactive
draft persistence effects remain a concrete bypass.

**Fix:** make the draft owner stage the proposed typed draft and corresponding
asset through the existing full-frame admission boundary before changing either.
Rejecting only the observer's attachment write would leave newer editable state
paired with stale persisted data. Coordinate this with G7's redundant mirrors;
avoid introducing another general persistence framework.

**Verification:** a near-capacity capture/edit leaves both draft and asset
unchanged when rejected; accepted changes round-trip together, and removing or
clearing a draft releases its actual asset contribution.

## G4 — Move source parsing off async runtime workers

After fetching bytes,
[SourceClient::import_url_selected](../../crates/sources/src/native.rs#L417)
calls synchronous native parsing/provenance annotation directly. Addgene selection
uses the same path. The
[Benchling client](../../crates/sources/src/benchling.rs#L194) likewise calls its
parser directly after reading the response. The source gateway starts its backend
with an [async runtime task](../../crates/source-gateway/src/service.rs#L637), so
the parsing runs on that executor's workers.

Concurrent valid large inputs can occupy small runtimes' workers and delay
unrelated requests and cancellation/deadline polling. Existing byte bounds,
deadline/revocation checks and late-result rejection are present. This finding
concerns CPU placement and ownership, not a new login-fairness policy or an
unbounded-parser claim. Server response encoding already offloads its work.

**Fix:** use an owned native processing boundary for parsing and canonical
provenance validation. Retain the existing processing admission until the actual
non-preemptible parse finishes, even when its caller stops awaiting. Preserve
post-processing timeout, cancellation and credential-revocation checks.

**Verification:** a controlled parsing phase leaves an unrelated heartbeat
responsive on a small runtime. Cancellation must not release processing admission
while parsing continues, and late/revoked results remain rejected.

## G5 — Reuse the fresh evaluation when recording a workflow product

[Workflow product creation](../../crates/core/src/material/workflow_outputs.rs#L212)
calls `workflow::resolve`, which discards the evaluation returned internally by
`resolve_for_protocol`. Later
[output finalization](../../crates/core/src/material/workflow_outputs.rs#L278)
reaches [lineage::record_run](../../crates/core/src/material/lineage.rs#L507), which
verifies the entire plan again. The GUI's Create product path uses this owner.

This is safe repeated work, separate from the already fixed protocol-export and
TOPO-appendix paths. Canonical builder workflows normally already establish the
same final plan name and independent target during `request_context`; reuse can
therefore be direct in that common path. Builder-free reconstruction changes its
declared target from empty to the calculated product and needs explicit handling.

**Fix:** retain the fresh native evaluation into finalization when its exact
immutable plan/target frame matches. Keep standalone run capture independently
verifying external declarations. Preserve the builder's independent desired
target; do not merely relabel a mismatched report for the builder-free case.

**Verification:** builder-backed product creation performs one native evaluation
with unchanged run/product identities. Changed plan/target bindings are refused;
idempotency and stale-output refusal remain intact.

## G6 — Use same-pass digest data for protocol gel tables

[BenchProtocol construction](../../crates/core/src/output/bench_protocol.rs#L200)
always adds expected gel bands. The
[gel renderer](../../crates/core/src/output/lab_protocol/gel.rs#L64) repeats ordinary,
catalog and checked digests to obtain fragment lengths, after the fresh evaluator
has already computed those complete pools and retained only the selected product.
Staged digest already consumes its retained report instead.

Besides repeated science during HTML/PDF construction, this renderer spends a
separate aggregate 100-million cleavage budget. Presentation admission can
therefore differ from the verifier's ordinary plan-local digest accounting.

**Fix:** retain bounded fragment-length/selected-index data in the ephemeral
native evaluation and consume it through `CheckedProtocol`. Do not retain full
unused sequence pools or treat serialized band data as current authority.

**Verification:** protocol construction adds no digest scan and preserves band
lengths, intended-product identity, equal-size ambiguity and stale-plan rejection.

## G7 — Stop serializing unchanged workflows for transient UI updates

App passes a derived whole-session snapshot to the
[draft observer](../../crates/web/src/workspace/drafts.rs#L17).
[Controller::snapshot](../../crates/web/src/workflow/view.rs#L330) tracks the entire
entries signal and clones each workflow. The observer encodes and hashes that
session before checking whether its asset already exists. Focus, running/ticket
and error changes can consequently serialize up to 32 MiB of unchanged workflows.
The active editor's authored-data projection does not protect this observer.

The complete capture owner already installs the current workflow session into
its snapshot. The reactive attachment mirror may therefore be redundant.

**Fix:** check remaining attachment-only consumers and delete mirroring if the
complete snapshot owner suffices. Otherwise track whole-session authored changes
and read its data untracked, separately preserving persisted tab/destination
changes. Prefer this ownership reduction to another cache.

**Verification:** focus/progress/error updates cause no session encoding; authored
edits and persisted tab/destination changes still reach saved snapshots.

## Organization and implementation order

Inventory: 2,032 Rust files in 375 directories, zero layout violations. App's
existing 4,546-line warning remains tracked rather than counted as a new finding.
No generic file-splitting or broad GUI rewrite is proposed.

Prioritize G1–G3. Draft admission/mirroring (G3/G7), migration lifetime (G2),
AI completion (G1), source processing (G4), and native output reuse (G5/G6) have
distinct owners suitable for parallel work. Coordinate G5/G6 on the existing
fresh evaluation and output owners; retain one protocol representation. Complete
coherent edits before one focused native/WASM verification batch. Existing scope
exclusions, including production login fairness/rate limiting and BAM/BAI, remain.

## Independent CI follow-up

Desktop packaging and web CI passed for `f3b2e0f`; the guarded preview update
completed with reliable schema 2 unchanged. The broad scientific matrix found a
repository fixture still discarding the newly pooled source files and expecting
a source-only workflow to contain raw foreign records. The fixture now checks:

- Scientific-only workflows publish their references without granting originals.
- Workflow source contexts reject an attached indivisible raw container.
- A native document retaining that container is refused publication for its
  unselected/source-only records, without mutation of its private bytes.

The updated fixture compiled and its focused regression passed. No product
behavior or test criterion was weakened. Windows also aborted one chat-host test
without a Rust assertion report; the distinct platform-specific diagnostic is
being investigated separately. The log identifies exactly one unfinished chat-host
case. Exit `0xc0000409` alone does not establish a buffer overwrite or stack
exhaustion. The model-server fixture could mask an original assertion/timeout by
panicking again from its unconditional thread-join unwrap during unwinding.

Fixture teardown now preserves worker failures on normal exit while avoiding a
second panic during an existing failure. Bounded Windows-only case/phase markers
bypass libtest output capture so a repeated fail-fast can be localized. Both
affected shared-provider regressions and the repository publication regression
passed locally after the cached rebuild. Windows root-cause confirmation remains
pending its CI rerun; these diagnostics are not claimed as a confirmed runtime
fix. No stack increase, timeout relaxation or ignored test was introduced. Final
CI follow-up status is recorded in the plan.

## Implementation batch

All seven findings are implemented together. Native/WASM compilation and all
203 focused regression cases passed against the completed, formatted source
batch; no individual parallel patch triggered its own build.

- **G1:** a typed native-proposal response preserves completed native work when
  the final model summary fails. Provider generation and authorization checks
  still revoke delivery; cancellation drops the turn. Browser/server/desktop
  callers share this response, and chat messages advance to version 10 with
  explicit rejection of version 9. Desktop's enclosing timeout matches the
  server's existing allowance around the unchanged native inference budget.
- **G2/G3/G7:** migration lifetime guards are captured before scheduling. A typed
  draft owner stages the complete workspace and corresponding asset before
  publishing either; complete workflow snapshots replace redundant mirroring.
- **G4:** native source processing moves to blocking workers while retaining
  its actual admission lease through completion, including after cancellation.
- **G5:** builder-backed product capture consumes its exact native evaluation.
  External capture still verifies independently. Builder-free reconstruction
  binds its calculated product in a separate target-bound request; its first
  report is never relabelled as evidence for that new request.
- **G6:** the native evaluation retains bounded scalar digest bands and selected
  product bindings. Protocol rendering consumes these observations without
  another cleavage pass or retaining the unused DNA pool. Limits are 10,000
  bands per step and 100,000 per evaluation; these observations are ephemeral,
  not serialized verification authority.

Final verification and delivery status are recorded below.

The preceding Windows rerun (job `147056222183`, run `47941588919`) succeeded:
58 chat-host tests passed, zero failed, in 2.80 seconds. Both shared-provider
regressions passed and all eight effective-provider/configuration-change cases
reached their completion markers. The original fail-fast abort did not reproduce;
its cause remains unconfirmed. No stack increase, relaxed timeout or ignored test
was needed. The completed log is
`/big/temp/collagene2-fourth-ci-windows-rerun.log`.

The coordinated native harness build passed. Its first focused run passed 200
cases and exposed three new fixture errors: two manually pinned assembly drafts
omitted preparation-row synchronization, and a checked-digest fixture used the
ordinary scan defaults with unknown source modifications. Fixtures now use the
same synchronized draft and explicit checked-digest preparation as production
callers. Production source binding, resource and methylation guards are unchanged.
The changed tests are rechecked after the remaining WASM diagnostics are collected;
unchanged passing cases are retained rather than repeated.

The first WASM pass found two remaining raw/fallible draft callers. They now
stage the primer or multisite draft and propagate admission errors before
advancing the action. The correction batch is `58ea459`; it also removes unused
preparation imports and includes the fixture corrections. The backend runtime
source is unchanged from the successful `98e0271` build: later changes are confined
to the WASM frontend and excluded native unit-test fixtures. Its frozen build
metadata records both identities. No second backend build is required.

The corrected WASM check passed for `58ea459`. The final native harness rebuild
uses the same package/features/targets as the initial build; its focused rerun is
limited to the three corrected draft tests and the checked-digest test. Earlier
passing cases are not rerun without a code change affecting them.

## Final verification

Runtime source: `58ea459`. All **203 unique focused cases** passed. The first
native/WASM passes collected failures together; the correction batch then passed
native harness compilation and WASM checking, rerunning only the three affected
draft cases and one checked-digest case. Unchanged passing cases were retained.
The focused groups cover AI host/wire, workspace admission, migration disposal,
workflow capture/reconstruction, gel/protocol output, digest-band bounds, native
sources, source gateway cancellation/admission, MCP and server chat.

The native backend build passed at `98e0271`. Subsequent changes are WASM-only
frontend callers and excluded unit-test fixtures; no backend runtime source
changed. The frozen manifest records that built identity and effective source
`58ea459`. Layout passes for 2,036 Rust files in 375 directories, zero violations;
App's existing 4,543-line ownership warning remains tracked. Its edits only update
owner bindings/callers and remove effects; no new responsibility was added.
No browser or screenshot checks were run.

Evidence: `/big/temp/collagene2-fourth-fixes-20261208-verification.json`, with the
initial and correction build/test logs under the same prefix. The full CI matrix
and guarded matching preview delivery continue in the background. Development
no-auth and existing databases/configuration are preserved; the previous preview
remains active until the verified matching bundle is ready.
