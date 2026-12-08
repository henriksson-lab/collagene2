# Sixth technical-debt review — 8 December 2026

Three parallel read-only reviews covered scientific execution/protocol output,
frontend state/persistence, and services/AI/storage. Reviewed source `1aa592c`
(version 0.0.6). The parent traced the reported callers and consolidated three
concrete findings below. This targeted review is not an exhaustive correctness
or security claim. Previous completed batches, including H1–H10, remain complete;
these findings identify distinct recovery/error/admission paths.

No product changes, compilation, tests, browser, screenshot or application HTTP
checks were performed. The ordinary source-layout inventory ran: 2,037 Rust
files in 375 directories, zero violations. App's existing 4,557-line ownership
warning remains reviewed and tracked.

| ID | Priority | Finding |
| --- | --- | --- |
| I1 | P2 | A genuinely rejected autosave has no recovery action and remains permanently queued |
| I2 | P2 | A private-settings directory-sync error after rename separates saved state from live publication/invalidation |
| I3 | P2 | Server preference-file jobs release request admission before their actual native work |

## I1 — Recover rejected autosaves without overwriting a competing head

`web/src/library/persistence/transport.rs:189–215` correctly maps a genuine
SaveRevision conflict to `Reply::Rejected` when the current remote head differs
from the submitted payload. `persistence/queue.rs:671` persists `rejected=true`;
`queue.rs:513–530` excludes that row from later dispatch. Further edits only
replace its `desired` capture (`queue.rs:464–473`), without resolving the rejected
operation. `controller.rs:787–793` exposes Retry, but it only wakes the observer.
The persisted rejected row remains excluded after reload; `records()` also
removes its in-memory unacknowledged mirror rather than resolving the row.

**Trigger/consequence:** two editors save different changes from the same remote
base. After one conflicts, the same opened record cannot resume autosaving even
as it is edited further. The pending captures are retained, not proven lost,
but there is no concrete recovery action and they continue consuming the
shared 64-record/64-MiB queue capacity. Retry cannot repair a durable rejection.

**Direct fix:** add explicit rejection resolution to the existing queue and save
status. Preserve the newest desired capture, allow saving it as a separate
document or explicitly discarding the rejected row, and retire/replace the exact
row with compare-and-swap. Protect the competing remote head. Do not silently
clear the flag, replay the same rejected mutation, or rebase against an unreviewed
head. Keep transport uncertainty distinct from a durable rejection.

**Verify:** produce competing saves with different content, reject one, then
edit again and recover. The newest capture survives, the other editor's head is
unchanged, the rejected row retires, and subsequent autosaves resume. Repeat
recovery after reload and cover a concurrent queue-row change during resolution.

## I2 — Publish committed private settings even when durability confirmation fails

`chat-host/src/store.rs:217–226` renames the new file into place, then can return
an error opening/syncing its directory. At that point the new file is already
visible; removing the temporary filename cannot undo the rename. Shared server
configuration (`server/src/chat.rs:116–121`) and desktop configuration
(`desktop/src/chat.rs:195–196`) treat this as an uncommitted save and skip runtime
publication. Personal configuration (`chat-host/src/personal.rs:535–536`) likewise
skips `changed(owner)`, so already-issued effective hosts retain their old validity.

**Trigger/consequence:** an I/O error after successful rename while changing
credentials, disabling AI or removing connections leaves disk state changed while
live settings and previously issued personal hosts can retain the old settings.
The discrepancy lasts until another successful change or reload. H9 fixed caller
cancellation between save and publication; this is a distinct storage commit-phase
failure, with both operations still inside its owned native transaction.

**Direct fix:** distinguish failure before the rename commit from failed durability
confirmation after it. Publish/invalidate the configuration actually committed
under the same existing owner, including after a post-rename sync error, and
surface the durability failure explicitly. Update callers directly; no rollback
shim, compatibility branch or second settings implementation is needed.

**Verify:** inject failure before rename and after rename. Before commit, both
saved and runtime settings stay old. After commit, both reflect the new settings,
and old personal hosts are invalidated even if durability confirmation fails.
Preserve the cancellation, account-isolation and token-rotation checks.

## I3 — Retain bounded server admission through preference-file work

For small settings requests, `server/src/chat.rs:192–195` drops the four-slot
ingress permit immediately after decoding. UserPreferences and
SaveUserPreferences (`chat.rs:291–311`) subsequently call the private store via
`chat.rs:60–63,78–81`. `ConfigStore::access` submits `spawn_blocking` work
(`chat-host/src/store.rs:60–67`) without another processing permit on those
branches. Desktop preference transactions already capture their admission lease;
the server preference branches do not.

**Trigger/consequence:** during slow storage/fsync, repeated authenticated
preference reads or writes can submit more blocking jobs than the existing
ingress capacity. Cancelling HTTP callers leaves submitted work running or queued
without owning that capacity. This is native-work ownership and resource bounding,
not a proposal for production login fairness or rate limiting.

**Direct fix:** carry existing bounded request/processing admission into each
native preference transaction and retain it until actual completion, including
after the caller is cancelled. Apply ownership at the real submission boundary;
do not merely keep a handler-local guard until its await is dropped. Reuse the
current owners rather than introduce a general background-job framework.

**Verify:** pause native preference I/O, submit requests beyond available admission,
then cancel their HTTP owners. Submitted jobs remain bounded; capacity stays
occupied until native work ends, then becomes available. Preserve normal settings
reads/writes and current authorization/account boundaries.

## Scientific review result

No consequential new scientific defect was confirmed. The review traced explicit
PCR bindings through builder compilation, independent native geometry selection,
appended-stage remapping, primer analysis, editor projection and protocol output.
It also checked the selected TOPO product against independently computed
alternatives. H1/H7/H8 remain resolved on the inspected paths. A speculative
protocol-admission edge was excluded because no practical admitted payload or
incorrect scientific result was established.

## Implementation order and boundaries

I1 can be implemented independently in frontend persistence. I2 and I3 can share
a services/storage worker because both change the ownership of private I/O.
Finish coherent changes across owners, callers and focused regressions before
one coordinated verification batch. Do not add compatibility scaffolding or
reopen completed scientific fixes without new evidence. Production login rate
limiting/fairness and the existing product exclusions remain out of scope.

## Release status observed during review

The previously requested 0.0.6 release completed after hosted macOS runner retries.
Its exact-source Check and Desktop build workflows passed, and verified desktop
downloads were published at
[Collagene 0.0.6](https://github.com/henriksson-lab/collagene2/releases/tag/v0.0.6).
This audit did not change the release or preview deployment.
