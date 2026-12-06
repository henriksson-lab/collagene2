# Saving documents and workflows

Sequence documents and cloning workflows save automatically as individual records.
In server mode they go to the connected lab database. In the desktop app they go
to the native local library and remain available offline. Open saved records from
the corresponding folder tree.

The status changes from **Saving…** to **Saved** only after a durable library
receipt. A failed save stays pending and offers **Retry**. A conflicting revision
requires review; the app does not silently overwrite a newer library revision.
New-record name collisions use an available numbered library label without
renaming the sequence or workflow content.

## Interrupted saves

Before sending a mutation, the browser or desktop WebView preserves its exact
prepared request in a separate IndexedDB pending-save queue. Retries reuse that
request's identity, including after reload, so a lost response cannot create a
duplicate import. New edits can wait behind an in-flight request without changing
its identity. The queue is bounded to 64 records and 64 MiB.

Pending requests are scoped to the server, lab and account. A fresh login cannot
publish another account's pending work. Each opened record also has a separate
instance identity, so a resumed request cannot become the saved binding of an
unrelated document with the same local ID. Rejected requests remain pending for review; an uncertain outcome must first be
resolved by retrying.

The queue contains unacknowledged record mutations, not a saved editor session.
Clearing browser/WebView data can remove pending work; it does not delete records
already committed to the library. It is not a database backup.

## Workspace files and backups

**Save workspace file** explicitly exports a portable `.cg2workspace` containing
the open workspace's documents, workflows, history and retained attachments.
Use it to transfer a complete working session or preserve workspace-only material
such as unfinished drafts and unassociated collections. A single-document export
has a narrower scope.

**Open workspace file** validates the archive and replaces the editor state only
after the source and dialog checks pass. It does not roll back saved database
records. The opened documents and workflows subsequently save as separate records;
this is not one database transaction covering the whole workspace.

There is no automatic whole-workspace restore or previous-workspace slot.
Scientific multi-output operations still stage and install a checked result in
the editor together, then save its affected records independently. Reopening
historical data does not restore current scientific verification.

Use [lab database backups](LAB_LIBRARY_BACKUP.md) or
[desktop catalog backups](DESKTOP_CATALOG_BACKUP.md) to protect committed records.
If the desktop catalog is paused for recovery, record saves are paused too;
export an explicit workspace file before closing an editor containing unsaved work.
