# Technical-debt review — 6 December 2026

Source: `b40f6a5`. Three parallel agents reviewed scientific workflow/MCP ownership,
server/storage/chat history, and frontend/desktop async state. The integrating
reviewer checked the reported call paths. This was a bounded source review, not
runtime reproduction. No application changes, builds, tests, browser/CDP,
screenshots or application HTTP checks were performed.

The Rust layout inventory passes: **1,982 files / 364 directories**, no size/count
violations or 3,000-line warnings. T5 below concerns actual source readability
that this mechanical gate cannot establish. Unrelated user edits were untouched.

The [5 December findings](technical-debt-2026-12-05.md) remain completed. T4 is a
narrow residual of its D6 performance work; the other findings are new. Production
login rate limiting and fair admission remain outside scope. The findings below retain the original review evidence; implementation status
is recorded separately at the end of this document.

| ID | Priority | Finding | Direct scope |
|---|---|---|---|
| T1 | P1 | A new account inherits the previous account's mounted workspace | Account-owned application lifecycle |
| T2 | P2 | Synchronous history writes block Tokio request/stream workers | Bounded native recording owner |
| T3 | P2 | A failed terminal write can strand a history turn as running | Persistent terminal-state ownership |
| T4 | P2 | Workflow compilation and preparation choices replay the same retained source twice | Share the existing immutable source cache |
| T5 | P3 | Compressed inline application code hides responsibility and review burden | Extract cohesive domain views and format their source |

P1 is an account-isolation correctness issue. P2 concerns reliability or repeated
work, with no measured latency claim. P3 is demonstrated maintenance debt without
a demonstrated runtime failure. All five findings have high confidence in their
source evidence.

## T1 — Bind the workspace to its authenticated owner

[Logout](../../crates/web/src/accounts/session.rs#L48) clears the user/settings and
disconnects, but [the started flag](../../crates/web/src/accounts/session.rs#L100)
is only set true. [The same App stays mounted](../../crates/web/src/accounts/session.rs#L212),
merely inert while disconnected. [Login](../../crates/web/src/accounts/session.rs#L138)
accepts the next account and reconnects that application.

[Persistence scope activation](../../crates/web/src/library/persistence/controller.rs#L160)
resets tracking/bindings when the account changes, but retains and baselines the
existing documents and workflows. Consequently, account B signing in within
account A's existing tab can view A's loaded sequences/workflows, send them to AI,
and later edit/save them as B-owned records. Existing server authorization and
queue scope guards do not erase data already loaded into the browser.

Bind the mounted application to confirmed server/lab/actor identity. Explicit
logout should dispose actor-owned workspace state and pending chat/tool/UI work.
A transient expired session can preserve a frozen workspace for the same actor;
a different identity must get a fresh application owner. Preserve existing
operation/epoch guards and keep pending writes bound to their original actor.

Verify the account A → logout → account B transition, same-actor reconnect, and
late async completion after disposal with focused state tests. No general
workspace-recovery framework is required.

## T2 — Move history persistence off async polling

[Request admission](../../crates/server/src/chat.rs#L286) begins a turn and writes
the submitted conversation synchronously. [Inference trace callbacks](../../crates/server/src/chat/stream.rs#L73)
also write synchronously. Both reach [a blocking mutex and SQLite operations](../../crates/chat-history/src/storage.rs#L187),
with [a five-second busy timeout](../../crates/chat-history/src/storage.rs#L164).
JSON serialization, transaction commits, terminal writes and recording Drop can
therefore block Tokio workers. Disk/database contention can delay unrelated
requests, cancellation and timeout polling.

Use one bounded native recording owner off Tokio, preserving per-turn command
order, queued-byte bounds, and explicit terminal/flush ownership. Avoid an
unbounded blocking task per event. Recording failure must continue to preserve
chat-answer behavior while reporting incomplete history. The CLI's synchronous
maintenance commands can remain synchronous.

Verify bounded admission, ordered events, cancellation, and database contention
without blocking an async executor worker. Address T3 in the same owner batch.

## T3 — Do not mark terminal state persisted before commit

[Turn::finish](../../crates/chat-history/src/storage.rs#L71) sets `finished = true`
before its SQL update succeeds. If the update fails, another finish call returns
success without retrying, and [Drop](../../crates/chat-history/src/storage.rs#L46)
suppresses cleanup. [The append-error path](../../crates/chat-history/src/storage.rs#L64)
also marks finished before attempting an ignored terminal write.

A transient write failure can leave a completed/dropped turn marked running until
restart. [Pruning](../../crates/chat-history/src/storage.rs#L335) preserves its
story, and [compaction](../../crates/chat-history/src/storage.rs#L346) refuses to
proceed while any turn is running. Server-side warning alone does not repair it.

Separate refusing new events from successful terminal persistence. Retain the
pending terminal status until commit succeeds; use bounded retry/repair in T2's
recording owner. Dropping a handle must not discard a failed terminal update.
Inject a terminal-write failure and verify recovery without server restart,
including the append-error/incomplete path.

## T4 — Reuse one source cache for compilation and choices

[Workflow resolution](../../crates/core/src/planning/workflow/mod.rs#L1561) calls
`refresh_builder`, whose [generate method](../../crates/core/src/planning/workflow/mod.rs#L767)
creates a frozen `NativeSources` cache. It then [calculates preparation choices](../../crates/core/src/planning/workflow/mod.rs#L1588)
through [a second cache](../../crates/core/src/planning/workflow/mod.rs#L1359).
Each independently [replays a retained origin on first input access](../../crates/core/src/planning/workflow/native_sources.rs#L100).

Builder refresh adopts generated steps and prunes step-bound settings; the source
inputs/origins used by these two phases remain unchanged. A source needed by both
phases is therefore replayed twice within one resolution. The cost is unmeasured.

Use existing `generate_with_sources` and `calculate_with_sources` in one immutable
source phase, then adopt the generated steps. Preserve the independent verification
pass. In particular, workflow-only export's later verification uses a different
comparison target and is not established to be redundant by this finding.

Check shared-source replay count and unchanged choices/compilation output in a
focused case. Do not introduce a cross-request cache or another plan format.

## T5 — Restore readable application composition

[App](../../crates/web/src/app/mod.rs) is 2,985 source lines but 254,320 bytes.
Forty-eight lines exceed 500 characters. [Line 2534](../../crates/web/src/app/mod.rs#L2534)
alone contains 9,324 characters covering cloning settings, verification rendering,
physical evidence, product handling and quantities. Lines 2435 and 2827 each exceed
6,600 characters. These are source characters, not compiler-expanded macro output.

The line-count gate passes while ownership and conditional callback behavior
remain difficult to review. Before further growth, extract cohesive cloning-plan
results/evidence and history presentation into their domain components. Keep App
responsible for composition and shared wiring. Format source inside markup macros
readably where rustfmt does not do it automatically. Do not split into numbered
fragments, expand macros, or add old-path forwarding facades.

Run targeted formatting and the existing layout inventory after that coherent
edit batch. Preserve existing behavior; no GUI redesign is part of this cleanup.

## Implementation record

T1–T5 are implemented in the follow-up batch authorized by the user. Source-only
review claims above remain distinct from the checks below.

- T1: `accounts/lifecycle.rs` owns server/lab/actor mount identity, explicit logout
  disposal, frozen same-owner reconnect and authentication-attempt generations.
  The keyed application subtree triggers existing chat/controller cleanup.
- T2/T3: `chat-history/writer.rs` owns one native writer thread, ordered recording,
  a 32 MiB retained-payload budget, 256 ordinary command slots and eight admitted
  turns. Terminal commands have reserved capacity. Async flush and bounded
  shutdown preserve terminal retry ownership; JSON/SQLite work runs off Tokio.
  Synchronous storage sets terminal completion only after a successful commit.
- T4: builder compilation and preparation choices share the existing frozen
  native source cache before derived steps are adopted. The independent verifier
  and changed-target verification remain intact.
- T5: manual plan options/review, physical verification output, annotation
  inspection, document toolbar, cloning methods, analysis panels, import/export,
  history collections, retained-product dialogs and the dialog frame now live in
  their domain components. Source markup was formatted with leptosfmt and relevant
  Rust files with rustfmt. No compiler macro expansion was used for sizing.

The App source now has 4,525 readable lines, zero lines over 500 characters and
maximum line length 463 (including string literals), compared with 48 lines over
500 characters and a 9,324-character maximum before this batch. The remaining
3,000-line warning was reviewed explicitly: App retains shared controller/session
composition and callback wiring. Feature rendering stays with domain owners;
further growth must extract shared wiring instead of adding inline panels.
No size exemption or baseline was added.

Completed focused checks:

- 12 chat-history tests: bounds, event ordering, async responsiveness, failed
  event/terminal persistence, repair after request drop, pruning and compaction.
- Six native account lifecycle tests: explicit logout, same-owner expiry,
  different actor/server/lab, stale authentication completion and distinct actors.
- One retained-PCR/SmaI workflow case: two separate phase replays become one per
  complete resolution, with equivalent steps/choices and a verified 120 bp product.
- Five server chat tests: stream progress/cancellation and existing private
  settings/authentication behavior.
- Combined native test-harness build passed; 24 focused tests passed.
- Repository inventory: 1,995 Rust files / 365 directories, no violations and one
  reviewed App size warning.
- WASM frontend compilation and the native server build passed.

No browser/CDP/screenshots or application HTTP checks were run for this batch.
The user's product review remains GUI acceptance.
