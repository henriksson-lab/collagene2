# Second technical-debt review — 6 December 2026

Source: `995be3b`. Three parallel reviewers inspected scientific/MCP correctness,
server/storage/desktop persistence, and frontend async ownership. The integrating
reviewer checked the reported source paths. This is a bounded source audit;
no builds, tests, browser/CDP, screenshots or application HTTP checks ran.
Application code and unrelated user edits were untouched.

The preceding D1–D13 and T1–T5 findings remain completed. This review found three
new P2 issues, each with high-confidence source evidence. Their runtime triggers
have not been reproduced. The existing App size warning was already reviewed
and is not another finding. Inventory remains 1,995 Rust files / 365 directories,
zero hard-limit violations and one reviewed warning.

| ID | Priority | Finding | Direct fix |
|---|---|---|---|
| U1 | P2 | Find/MCP restriction search silently uses only twelve enzymes | Use the current complete recognition/geometry catalog |
| U2 | P2 | Pending workflow import can populate a replacement workspace | Bind import lifetime to workspace epoch and UI owner |
| U3 | P2 | Reliable receipt encoder and database/backup limits disagree | Declare one current receipt-size contract across owners |

P2 here means scientific search correctness or data/lifecycle reliability.
Production login rate limiting and fair admission remain excluded. No broad
framework, storage-backend replacement or additional protocol representation is
proposed. The current [project plan](../PROJECT_PLAN.md) owns the pending queue.

## U1 — Use the full catalog for restriction-site search

[Native search](../../crates/core/src/sequence/search.rs#L491) calls
`starter_enzymes()`, which contains twelve enzymes. It accepts explicit enzyme
filters only from that list. [Search reports](../../crates/core/src/sequence/search.rs#L384)
start with `complete = true` and remain complete when an enzyme outside that list
matches neither a name nor recognition string.

The [Find UI](../../crates/web/src/viewer/sequence/search_view.rs#L36) uses the
normal empty enzyme filter and offers [Restriction sites](../../crates/web/src/viewer/sequence/search_view.rs#L145).
Its [request](../../crates/web/src/viewer/sequence/search_view.rs#L95) and
[MCP search_document](../../crates/mcp/src/tools/sequence/mod.rs#L327) reach the same
native implementation.

For example, searching AscI in DNA containing `GGCGCGCC` returns no enzyme hits
and a complete report. Explicitly requesting AscI in the enzyme filter instead
returns unknown enzyme. AscI exists in the current catalog with paired cut
offsets 2/6. Thus users and the AI can receive a false negative despite the
application already having the relevant enzyme information.

Use the existing [full-source-pinned browsing catalog](../../crates/core/src/cloning/restriction/catalog.rs#L242)
for recognition and cut geometry. Preserve search work/hit bounds, circular and
strand handling, and explicit handling of unresolved mechanisms. Record the
catalog identity where needed for reproducible results. Recognition search must
not infer reaction success, methylation compatibility or physical material.
Do not replace unrelated closed chemistry profiles merely because they also
refer to starter enzymes.

A focused case should find AscI through both default and explicit filters and
retain correct strand/circular cut coordinates. Unsupported geometry should
produce an explicit bounded result rather than a misleading complete absence.

## U2 — Own workflow-file import across its awaits

[WorkflowActions](../../crates/web/src/workflow/view.rs#L1058) starts a file read,
then [awaits native LoadWorkflow](../../crates/web/src/workflow/view.rs#L1072).
It captures no workspace epoch, import request identity or controller alive flag.
The completion calls `controller.insert` directly, and late errors unconditionally
write the controller message signal.

[Insertion](../../crates/web/src/workflow/view.rs#L200) validates against the
current workspace, appends the entry and activates its tab.
[Workspace replacement](../../crates/web/src/app/mod.rs) keeps the same workflow
Controller and calls its [restore](../../crates/web/src/workflow/view.rs#L282),
which cancels entry analyses but does not own this file-import future. The
[plain native helper](../../crates/web/src/platform/analysis.rs#L241) has no UI-owner
or workspace binding; a same-connection workspace replacement does not invalidate
its request.

Start a workflow import, replace/restore the workspace while the file read or
native decode is pending, then let the import finish. An otherwise admissible
workflow can appear in the replacement workspace and change its active tab.
A completion during restoration also bypasses the intended busy-state boundary.
After account-owned UI disposal, the failure path can still write the disposed
message signal. This is a different async owner from the entry-analysis race
fixed in the earlier audit.

Capture controller lifetime, workspace epoch and import ticket before the first
await. Recheck before native dispatch, insertion and error presentation; use the
existing cancellable native helper. Suppress superseded completions. Preserve
current workflow validation and independent target semantics.

Check completion ordering for workspace replacement, owner disposal and
overlapping imports. Keep intentionally concurrent imports in the same live
workspace independent; invalidate completions whose original owner or workspace
has gone away. A focused state test can verify this invariant.

## U3 — Make reliable receipt bounds consistent

The [native encoder](../../crates/lab-library/src/mutations.rs#L10) permits a
2 MiB receipt, and native receipt lookup uses that same limit. However, the
[current SQL schema](../../crates/lab-library/src/mutations.rs#L1079) limits the
stored receipt to 131,072 bytes. [Backup verification](../../crates/lab-library/src/backup.rs#L375)
also treats receipts larger than 131,072 bytes as invalid.

Desktop [ImportTree admission](../../crates/desktop-host/src/library.rs#L33)
accepts up to 1,000 documents and routes through
[reliable native mutation](../../crates/desktop-host/src/library.rs#L177).
Hundreds of documents with long valid names can produce a receipt between
128 KiB and 2 MiB while satisfying the document/payload bounds. Encoding accepts
that receipt, then [the SQL insertion](../../crates/lab-library/src/mutations.rs#L557)
fails before the transaction commits and rolls back the import.
The desktop mapping presents the failure as generic unavailable. Its outer
result conversion allows 4 MiB, so reducing the desktop message budget does not
address this inconsistency.

Use one authoritative receipt bound in serialization, schema admission, lookup
and backup verification. Update the current schema/version explicitly instead of
retaining stale internal definitions or adding compatibility decoders/migrations.
Keep aggregate byte/count budgets and the existing transactional rollback.

Verify one multi-document receipt above 128 KiB but below the declared bound,
including mutation replay and backup verification, plus explicit rejection over
the actual bound. Use the same current schema in all cases.

## Implementation record

U1–U3 are implemented in the follow-up batch authorized by the user. The original
findings above remain source-review evidence; checks below concern the fixes.

- U1: native search uses the full pinned browsing catalog for canonical enzyme
  names/IDs and recognition geometry. Search engine identity is
  `sequence-search-4`; the wire shape is unchanged. Signed, circular, reverse,
  nick and multiple-break placements remain typed. Unresolved/example-only
  mechanisms return bounded incomplete recognition evidence with explicit
  warnings. Catalog lookup work is charged to the existing search budget.
  Reaction chemistry and methylation profiles are unchanged.
- U2: each workflow-file import owns an independent pin containing original
  workspace epoch, connection, controller lifetime and cancellation token. Guards
  cover file reading, native dispatch, insertion and error presentation. Scope
  changes/disposal cancel pending work; intentionally concurrent imports remain
  independent. The existing cancellable native helper is reused.
- U3: the existing 2 MiB constant governs serialization, generated SQL constraint,
  lookup and backup validation. Reliable metadata schema 2 is current; other
  versions are rejected without conversion. Aggregate budgets and transactional
  rollback remain intact. The base library header/version is unchanged.

The preview database was inspected read-only during this batch and had no
reliable extension. No existing database or configuration was changed by these
fixes. Deployment must recheck the current store before replacing a running
binary; an incompatible reliable store must be left intact.

Completed verification:

- WASM frontend compilation passed.
- Three new receipt-boundary tests passed: >128 KiB restart/replay/backup/restore,
  >2 MiB atomic rollback, and unsupported-version rejection without rewriting data.
- Nine existing reliable-operation tests and five existing backup tests passed.
- Combined native harness build passed.
- 76 analysis/search-namespace regression cases passed, including the five new
  full-catalog cases and current search/track protocol checks.
- Five workflow-import lifetime cases passed.
- Total: 98 native cases passed across these selected harnesses.
- Repository inventory: 1,998 Rust files / 366 directories, no violations and the
  one previously reviewed App warning.

No browser/CDP/screenshots or application HTTP checks were run for this batch.
The user's product review remains GUI acceptance.
