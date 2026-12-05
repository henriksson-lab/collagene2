# Current code organization plan

Current implementation work follows the [5 December review](technical-debt-2026-12-05.md)
and the [project queue](../PROJECT_PLAN.md#current-audit-queue-5-december-2026).
Prioritize operation-bound assembly roles and epoch/run-safe completion, then
archive ownership, repeated serialization/replay and narrow reactive dependencies.
These are focused owner changes, not a general refactor. The completed 4 December
batch and its justified owners are recorded below as implementation evidence.

## Rules and evidence

[AGENTS.md](../../AGENTS.md) records the requirements: at most **20 direct Rust
files per directory**, aiming below that ceiling; at most **5,000 lines per
file**; an ownership review at **3,000 lines** before further growth. Keep a
type and its meaningful implementations together. Prefer inherent methods for
operations that own or query its invariants. Split by genuine domain or
lifecycle boundaries, never arbitrary chunks or a desire to hit a line count.

The audit baseline gate covered **1,917 Rust files / 353 directories**. The current
fix batch has **1,927 Rust files / 355 directories**, zero violations and zero
3,000-line warnings. App now retains wiring while WorkspaceSession owns capture
bindings; cohesive SnapGene and comparison suites have directory headroom.

This review used source inspection and `scripts/check_rust_layout.py`. The
`rust_refactor` README was consulted; no semantic workspace scan, tool build,
automatic rewrite, compiler or browser run was launched. Large WASM size/build
cost alone does not establish a dependency or symbol-level cause.

## Completed audit fixes

| Priority | Concrete change | Required boundaries |
| --- | --- | --- |
| 1 | **Controller capture lifecycle (A1).** Bounded per-workflow capture admission; coordinate automatic resolve and authored revisions. | Preserve source/workspace/connection guards; do not weaken fingerprint CAS. |
| 2 | **Active workflow view lifecycle (A8).** Keep durable Entries but mount/gate active working surfaces and analyses. | Preserve drafts, cancellation and result freshness across tab switches. |
| 2 | **Narrow edit/render access (A9).** Replace repeated full-workflow getters and whole-session per-input admission with local ownership and aggregate accounting. | Keep scientific/resource validation at appropriate persistence/publication boundaries. Measure real hot paths before a broader refactor. |
| 3 | **Document capture owner (A12), before App grows further.** Keep immutable source binding and capture invariants with the existing workspace/document owner. | App retains wiring. No arbitrary file split, adapter or generic helper layer. |
| With next addition | **Near-cap test directories (A12).** Group cohesive format/analysis test domains before adding siblings. | Preserve Cargo registration and compare discovered test inventory. |

The rows above pass shared native/frontend compilation, 190 focused native cases
and scoped preview staging/HTTP checks. [Delivery evidence](audit-fixes-current-integration.json). Controller now serializes bounded capture, keeps exact incremental
session accounting and mounts only the active editor while retaining durable
drafts. Borrowed selectors replace routine whole-workflow render clones.
WorkspaceSession owns exact source capture. Test moves retain explicit Cargo
registration; executable inventories are compared during integration. Production
login rate limiting and fair admission are excluded by the user.

Existing small `TreeJob::encode`, contig identity and `BoundAssembly`/`EvidenceState`
method cleanups remain next-edit opportunities in their owning domains, not current
cloning priorities. They do not reopen deferred BAM/BAI work.

## Completed work and justified owners

The current connected delivery batch implements two more reviewed ownership changes
and passes native/WASM checks plus the 490-case focused integration: `CloneReview` now
owns folder-clone pagination, exact-parent review invalidation/admission and
acknowledgment; `ExportArtifact::prepare` owns export admission and byte capture.
All constructor callers are updated directly, with the PNG export worker owning
its map-view caller. Single remote dispatch, exact source/context/CAS checks,
separate acknowledgment/Retry, reservation-before-copy and durable completion
remain the governing invariants. No forwarding helper remains.

The refreshed audit's trace-channel duplication is fixed in the verified trace
delivery batch: `TraceChannels::all` is the sole borrowed A/C/G/T accessor; core display
and web rendering use it directly. The duplicate free function is deleted. No
wire change was needed for that receiver-only consolidation; the preceding
111-case connected trace integration and native/WASM checks cover the batch.


The [controller/scientific-owner batch](controller-ownership-2026-11-28.md) is
implemented in source: App callbacks now belong to existing protocol, restriction,
biology and comparison controllers; Preparation and TrackedDuplex own their
operations; renderer State owns the selected gesture/draw methods. App is 2,413
lines. Static comparison preserves the moved bodies, with the explicit request
supersession/complete PlanState invalidation fixes documented separately.
Native/WASM compiler checks and 107 focused cases pass; all 2,509 baseline case
names in 33 harnesses are preserved. Exact-source CI remains required. Do not
repeat these source moves or treat comparison/native tests as UI runtime acceptance.

Do not reopen proposal/evidence and prepared-pool extraction, Draft consolidation
and natural methods, intended-reference accessors, removed import facades,
combinatorial methods, TreeJob methods, worker domain routing, restoration owners,
MCP root/test registration or the model annotation projection/qualifier/INSDC
owner. The existing [implementation record](ownership-implementation-2026-11-28.md)
and [native editing contract](../NATIVE_ANNOTATION_EDITING.md) retain their
verification evidence. The citation batch now passes native/WASM checks and 427 focused cases, including
14 new fixtures; [discovery and execution](citation-integration.json) remain
separate evidence. Its complete edit-log owner is 733 lines and preserves the
current encoding. Its `82937c1` checkpoint passed scientific and desktop CI. A potential admission versus
projection performance cleanup needs evidence of repeated work before changing
this owner; do not create another citation representation.

Native dispatch is also complete: `NativeState` now owns catalog backup, sync
and source dispatch in the same desktop main file, with direct command callers
and no free-function forwarding entry points. The desktop compiler check passes.
Static operation-body comparison found only receiver/formatting changes. Catalog
guard lifetimes, independent operation lanes, nonce binding, cancellation and
durable receipts remain in those methods. Cross-platform scientific and desktop
CI passed at `82937c1`; current source changes retain their own CI gate.

Keep model Sequence, Location and Molecule definitions with their meaningful
implementations. Annotation editing, qualifiers and INSDC parsing have genuine
responsibility boundaries. Keep serializable Draft separate from Leptos review
lifecycles, CachedWorker with its cleanup, and the small browser worker adapter
over core AnalysisSession.

Keep domain-specific MCP handler impls beside request schemas and framework
registration while session/storage authority stays centralized. Retain Repository
transaction extensions, SyncHost publication/removal lifecycles, sharing's bounded
Graph and complete material/SBOL closure indexes, and desktop backup/activation
owners. TOPO graph execution, verifier Execution and private material replay/install
kernels warrant cohesive ownership. The review supports targeted changes rather
than a wholesale scientific or native rewrite.

## Verification and closure

Implement each coherent owner/caller/schema/fixture batch before compiling.
Delete superseded paths and update callers directly: no compatibility aliases,
reexports, delegators, fallback decoders or scaffolding. Temporary intermediate
breakage is acceptable. Preserve scientific correctness, data integrity, resource
bounds, revision/cancellation guards and atomic publication.

Run formatting, whitespace checks and `python3 scripts/check_rust_layout.py`.
For moved tests, compare executable discovery, not just source attributes. Run
necessary focused native and WASM checks for the finished batch in the background,
using the shared Cargo cache and consistent package/features. Parallel workers
must not compile their individual patches. Do not repeat unchanged passing cases
without a concrete reason. Do not let automatic release verification in the
refactor tool override this workflow; use read-only reports or reviewed edits
followed by the repository's checks.

No browser, screenshot or application HTTP checks until all in-scope code is
complete. Cross-platform CI and product acceptance remain separate delivery gates.
Passing this audit does not complete the product goal.
