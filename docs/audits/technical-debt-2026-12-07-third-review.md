# Third technical-debt review — 7 December 2026

Reviewed `399f999` (product code `b3be8ac`). Three parallel read-only reviews
covered scientific workflows, services/storage and frontend lifecycle/state.
The parent checked the reported callers and consolidated overlapping findings.
Completed R1–R9 and S1–S6 remain complete; these are additional paths or owners.

No product code, compiler runs, tests, browser checks or application HTTP checks
were added for this audit. Existing CI and preview delivery continue separately.
This is a targeted source review, not an exhaustive correctness guarantee.
The [project plan](../PROJECT_PLAN.md) owns the current implementation queue.

| ID | Priority | Finding | Fix boundary |
| --- | --- | --- | --- |
| F1 | P2 | Edits and specialized imports can bypass complete workspace admission | One staged full-workspace admission owner for persisted mutations |
| F2 | P2 | Shared AI configuration changes do not invalidate active providers | Shared and personal generation pins throughout effective hosts/providers |
| F3 | P2 | Find completions can access disposed UI signals | Component-owned cancellable search lifetime |
| F4 | P2 | Workflow fingerprinting repeatedly executes captured-digest science | Cheap structural/hash operations and explicit native capture admission |
| F5 | P3 | Benchling/Geneious originals are still duplicated per record | Extend the existing shared original-source package owner |
| F6 | P3 | Method-stage preparation replays unrelated parent steps | Replay only through the greatest requested intermediate |

P2 items concern data integrity, lifetime/configuration correctness, or repeated
scientific execution on common paths. F5/F6 are concrete import-capacity and
execution-cost debt. No false biological result was established by this review.

## F1 — Admit every proposed persisted workspace before publishing live state

[WorkspaceSession::commit_document](../../crates/web/src/workspace/session.rs#L589)
stages the current document's history, but its aggregate check counts only
current sequence heads. It installs the new history without admitting the full
resulting workspace, including other retained histories, candidates, workflows
and attachments. Per-document history limits do not establish that aggregate
bound. Autosave captures the workspace later in
[the persistence controller](../../crates/web/src/library/persistence/controller.rs#L526);
it does not make the preceding live mutation atomic with admission.

A valid frame of three 9 MiB sequences and three 31 MiB retained assets is
already covered by the completed import-admission regression. Renaming one
sequence adds another retained 9 MiB model: current heads remain about 27 MiB
and that document's history about 18 MiB, but the complete frame exceeds the
128 MiB receipt limit. The edit can therefore succeed in memory before a later
save/capture rejects it. Ordinary keyboard, annotation and biology edits reach
this method.

There are related bypasses in specialized retained-data writes.
[Oligo import](../../crates/web/src/io/controller.rs#L714) validates a partial
`WorkspaceSession::snapshot` and sequence-only document count. It omits the live
workflow session and bindings that
[App's complete snapshot](../../crates/web/src/app/mod.rs#L1117) adds.
[Alignment retention](../../crates/web/src/io/controller.rs#L640) uses the same
partial snapshot approach. For example, 990 sequences plus nine live workflows
can accept two selected oligos despite the ordinary import path's combined
1,000-document bound. Workflow assets also contribute to the full-frame byte cap.

**Fix:** move the existing staged-admission invariant into the workspace owner
and use the complete live snapshot for document edits and specialized retained
data/import mutations. Validate proposed histories, assets and combined document
counts before publishing any signals. Update callers directly; do not add one
more partial snapshot or a parallel interpretation of the limits. Ordinary
sequence import's S2/S3 fixes must remain intact.

**Verification:** reuse a near-capacity valid workspace to reject an edit without
changing its head/history; reject an oligo addition that exceeds the combined
sequence/workflow count; reject retained-asset overflow that a partial snapshot
would miss. Keep normal edits and source deduplication working.

## F2 — Invalidate active AI providers when shared settings change

[Server configuration writes](../../crates/server/src/chat.rs#L101) save settings
and call [Host::replace_config](../../crates/chat-host/src/lib.rs#L102). That
increments the configuration's local revision, but an already selected provider
does not retain that shared revision as its validity pin. Base hosts start with
no validity pin; [effective personal hosts](../../crates/chat-host/src/personal.rs#L373)
attach only the personal generation.
[Provider request checks](../../crates/chat-host/src/provider/mod.rs#L313) therefore
miss changes to the shared configuration. Reauthorization of a server stream
checks membership, not that provider configuration.

If an administrator disables, removes or retargets a shared provider while
another user's multi-round chat is executing a native tool, its next model
request can still send additional context to the retired endpoint using the
old key. The next newly created host notices the configuration change; the
already active provider does not.

**Fix:** propagate shared configuration generation alongside personal generation
through base/effective hosts and provider selection/request checks. Actual
mutations must retire affected active requests; read-only settings navigation
must remain non-cancelling. Preserve S5's independent credential rotation and
short profile commits.

**Verification:** gate a multi-round model response, replace shared configuration,
then release it and assert that no subsequent request reaches the retired
endpoint. Cover base hosts and cached personal effective hosts, and retain the
read-only-settings regression. Requests already sent cannot be recalled.

## F3 — Own Find's asynchronous work through component disposal

[SearchTools](../../crates/web/src/viewer/sequence/search_view.rs#L94) starts an
unowned `spawn_local` request using `analysis::analyze`, reads the molecule inside
the future, and calls `generation.get_untracked()` and other signal getters
after the await. It has no cleanup/alive flag or cancellation owner.

[AccountSession](../../crates/web/src/accounts/session.rs#L277) keys App mounts by
generation. Account replacement can dispose Find's signals while its native
request is pending. Either a late success or an error then reaches disposed
storage before the current generation/revision checks can reject it, potentially
panicking the WASM application. Disposal before the future's first poll also
affects its initial molecule getter. This is the ordinary Find path, separate
from the now-owned upload/paste/review import paths.

**Fix:** use the established lightweight cancellable-analysis lifetime pattern
in the search component. Capture the request's molecule and scope before
scheduling; check heap-owned lifetime/cancellation state before accessing any
signals, including error and cleanup paths. Retain source identity, workspace,
options and supersession checks.

**Verification:** delayed success and failure after disposal must neither read
signals nor publish results/messages; source/scope changes and a newer search
must discard/cancel the older request.

## F4 — Keep fingerprints cheap and native digest admission explicit

[Workflow::validate_structure](../../crates/core/src/planning/workflow/mod.rs#L1215)
calls `DigestCapture::validate_native` on native targets. That method calls
[Recipe::inspect](../../crates/core/src/planning/workflow/enzyme_selection.rs#L35),
which reaches [native source reconstruction and digest inspection](../../crates/core/src/material/derivation/digest.rs#L80).
Consequently [Workflow::fingerprint](../../crates/core/src/planning/workflow/mod.rs#L1327)
executes scientific reconstruction rather than just structural admission/hash
calculation.

Concrete duplicates occur in
[native request validation](../../crates/core/src/protocol/request.rs#L257), which
calls both structural validation and fingerprinting, and again in
[workflow resolution](../../crates/core/src/planning/workflow/mod.rs#L1618), before
its phase-local native source cache is created. Native response validation adds
more structural checks. A workflow captured from virtual digest can repeatedly
reconstruct the same source and digest it during one operation. This path is
outside the already completed TOPO appendix/prefix reuse fixes.

**Fix:** separate cheap shape/exact-source binding checks and fingerprinting from
explicit native capture admission. Validate the selected fragment's geometry and
context through the current ephemeral native source/admission owner, reusing
that result within its operation. Enumerate native save/import/resolve/output
entry points so no trust boundary loses validation. Do not treat a serialized
hash or saved report as native verification authority; independently execute the
emitted cloning plan as before.

**Verification:** fingerprinting performs no native scan; tampered capture
geometry/context still fails native admission. Inspection/reconstruction counters
should show shared admission work during resolve/export, while final plan
verification remains independent.

## F5 — Pool the other multi-record foreign originals

[Benchling admission](../../crates/core/src/formats/benchling/mod.rs#L149) charges
base64 size multiplied by record count, then
[clones the full encoded original into each molecule](../../crates/core/src/formats/benchling/mod.rs#L227).
[Geneious](../../crates/core/src/formats/geneious/mod.rs#L83) follows the same
pattern. Original Collagene packages were pooled by R8; these two importers were
not changed by that fix.

For example, the existing roughly 0.5 MiB, 100-record Benchling regression
requires tens of MiB just for repeated base64 data, so it is rejected despite
one original plus normalized models fitting the 32 MiB import budget. Benchling
responses retain their own 2 MiB input cap; pooling does not raise format limits. Existing preflight prevents excessive
allocation: the finding is duplicated retention and restricted import capacity,
not an unbounded allocation bug. Embedded indivisible originals also complicate
selected-record scientific access, as the completed S1 policy correctly refuses
to disclose their unselected sibling records.

**Fix:** extend the current original-source package owner to retain these
containers once, with explicit format-specific record identities. Update import,
original recovery, persistence, publication and MCP callers directly. Preserve
whole-container disclosure rules, exact original bytes and source identity;
apply an explicit current-format/version policy without fallback decoders or
compatibility metadata branches.

**Verification:** multiple records retain one original blob, recover it exactly,
and fit admission according to actual retained bytes. Selected scientific access
must not grant the raw container's unselected records; complete-container
publication must continue to require its reviewed scope.

## F6 — Replay only the parent material a new stage requests

[Method-stage execution](../../crates/core/src/planning/workflow/method_stage.rs#L168)
eagerly creates `PrefixReplay` through every parent step before inspecting the
task. Input-only `Task::Prepare` uses `parent_sources.input` and never consumes
that replay. Selecting an early intermediate also reconstructs unrelated later
operations. The [stage editor](../../crates/web/src/workflow/stage_editor.rs#L156)
uses this path.

**Fix:** derive replay end from the greatest producing step referenced by the
preparation sources or draft bindings; stop immediately after that step and use
zero for input-only sources. Reuse the current `PrefixReplay` owner. Preserve
the complete independent verification of the final appended stage.

**Verification:** input-only preparation executes no parent operations; selecting
an earlier intermediate omits later steps while preserving the exact sequence
and strand material supplied to the stage.

## Organization and implementation order

Inventory: 2,028 Rust files in 375 directories, zero layout violations. App's
existing 4,576-line ownership warning remains; it is not counted as a new finding.
The largest other file is 2,718 lines. Web biology/workflow directories each have
19 direct Rust files; introduce cohesive domain subdirectories before approaching
the 20-file ceiling, rather than adding generic chunks or forwarding modules.

Prioritize F1/F2/F3's admission, configuration and lifetime boundaries. The native
F4/F6 work shares workflow owners and can be one scientific batch. F5 can proceed
in parallel with those areas, coordinating shared source/persistence contracts
with the workspace owner. Use one integration batch after coherent edits; do not
run a build per worker. Existing exclusions, including production login fairness/
rate limiting and BAM/BAI work, remain in force.


## Implementation record

All six findings are implemented. The current implementation uses:

- **F1:** a workspace-owned staged mutation and aggregate admission boundary.
  Partial snapshot callers now start from the complete live snapshot, preserving
  workflow/binding assets and validating document navigation/history as well as
  current heads. Specialized imports, retained assets, workflow edits and compound
  mutations use the same boundary. Obsolete controller parameters were removed.
- **F2:** one typed configuration validity owner. Base and cached personal hosts
  pin the shared generation; personal mutation pins remain independent. Actual
  changes retire future requests and stale in-flight responses. Read-only settings
  retain active requests, and credential rotation still completes its safe commit.
- **F3:** component-owned Find tasks with cancellation and heap lifetime guards.
  Requests capture molecule/scope before scheduling; success, failure and cleanup
  cannot access disposed signals. Real Leptos disposal/supersession regressions
  exercise the owner rather than only duplicating a flag predicate.
- **F4:** cheap structural fingerprints/receipts and explicit native capture
  admission in the existing phase-local NativeSources owner. Exact recipes share
  one inspection; every selected geometry is still checked. Native load/save,
  workspace, resolution, scientific editor and output boundaries retain admission;
  independent final plan verification remains.
- **F5:** one raw original per import report, with generic format/hash/record
  references for Collagene, XDNA, Geneious and Benchling. Foreign readers, file
  exports, native packages, publication and MCP use this owner directly. Geneious
  validates its container-wide inventory but retains it only in the original;
  per-record metadata no longer repeats or exposes other objects' inventories.
  Publication still examines the actual complete container and its unmapped
  objects. Scientific-only selections omit the blobs and cannot export them.
- **F6:** stage preparation/replay ends immediately after its greatest referenced
  producer, or at zero for input-only sources. Final appended-stage verification
  still evaluates the complete design independently.

The document payload remains current version 2 because its fields are unchanged;
there is no older-version branch. Original-source package version 2 and new generic
binding keys replace the retired per-format/embedded source representations.
Unsupported packages/bindings are rejected explicitly. Worker version 173, source
messages 4, file-service context 3, scientific engine `science-56` and publication
closure `library-document-closure-7` bind the changed semantics. Database files and
configuration are preserved without conversion or resets.

Targeted Rust 2024 formatting and layout checks pass. The current App warning is
reviewed as composition ownership: removing obsolete controller parameters shrinks
it rather than scattering its methods into size-driven fragments. Final inventory
and verification results will be recorded after the coordinated checks complete.

The first native compile found an incorrect test import path and an obsolete
Geneious inventory-amplification check left after removing per-record inventories.
Both were corrected together before the native recheck. No compatibility path was
added to satisfy a test.


## Verification and delivery

The production batch is `c3d1e67`. Final source `f3b2e0f` adds the lean native-only
reactive owner test dependency at its existing locked version, gates Find's
imports by target, and fixes a test string conversion. These changes do not
alter backend production sources or the active WASM code/dependencies. Passing
production builds were not repeated for those test-only corrections.

The native test-harness build, WASM check and backend build passed. All focused
native groups passed:

| Group | Passed | Ignored |
| --- | ---: | ---: |
| Chat host/configuration concurrency | 58 | 0 |
| Workspace mutation admission | 5 | 0 |
| Import tickets and upload admission | 7 | 0 |
| Find owner disposal/supersession | 2 | 0 |
| Selected desktop MCP scope | 5 | 0 |
| Lab boundary and tree import | 13 | 0 |
| Library sharing/original scope | 9 | 0 |
| MCP unit tests | 22 | 0 |
| MCP binary sequence exchange | 6 | 0 |
| External/native file formats | 219 | 1 |
| Workflow and capture admission | 30 | 0 |
| Method-stage preparation/replay | 8 | 0 |
| TOPO protocol/evaluation reuse | 7 | 0 |
| Native binary envelopes | 4 | 0 |
| Source gateway | 10 | 0 |
| **Total** | **405** | **1** |

The existing ignored Geneious case requires the optional external research corpus;
its synthetic/import/publication counterparts passed. No browser, CDP, screenshot
or application HTTP checks were added to acceptance. Preview startup uses its
existing guarded settings smoke check only after matching artifacts are available.

The native-only Find harness initially lacked its reactive owner dependency and
one test supplied `&str` where the current workflow constructor takes `String`.
Both diagnostic causes were fixed in one batch; no obsolete API alias or native
Leptos/DOM dependency was added. Existing scientific tests and the six original
import-ticket tests remain registered. The moved admission tests retain their
coverage, with five additional workspace/lifetime cases.

Final layout: 2,032 Rust files in 375 directories, zero violations. App is 4,546
lines, down from 4,576 at review; its existing ownership warning remains. Targeted
Rust 2024 formatting and whitespace checks pass. Existing compiler warnings remain.

[Check CI](https://github.com/henriksson-lab/collagene2/actions/runs/47925100005)
and [desktop/platform CI](https://github.com/henriksson-lab/collagene2/actions/runs/47925100065)
continue in the background. The verified backend is frozen with the production/
test-only source relationship recorded. Matching preview delivery validates the
exact final commit's frontend artifact digest/assets, checks actual listener and
configuration identity, preserves development no-auth and database files, and
rolls back on startup failure. Queued CI/delivery does not mean either completed.


### Platform CI follow-up — 8 December

Desktop packaging and web CI passed and the matching preview deployed. The broad
scientific matrix found a repository publication fixture that discarded pooled
source files and expected a source-only workflow to contain raw foreign records.
The fixture now uses current source packages, permits scientific-only workflow
publication, rejects raw containers in workflow contexts, and retains the private
native-document publication refusal. Its focused regression passes.

Windows additionally aborted one shared-provider test with `0xc0000409`; 57 of
58 chat-host cases completed. The code does not establish a memory overwrite or
stack exhaustion. Failure-preserving mock-server teardown and bounded Windows
phase diagnostics are queued without changing stack limits, timeouts or assertions.
Both affected shared-provider cases pass locally. The
[fourth review](technical-debt-2026-12-08-fourth-review.md) records the current
pending audit queue and distinguishes this independent CI follow-up.
