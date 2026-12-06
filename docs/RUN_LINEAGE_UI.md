# Retaining and replaying cloning runs in the web interface

After constructing an explicit candidate, open **Keep reconstructed products**. **Record cloning run** replays the plan in the Rust worker and retains every successful step as a separate document. A recorded run contains the plan, its exact source-event bindings, an independent target binding, product-event bindings, and the historical assessment. Recording does not replace the active independent target with a predicted product.

Each input role binds to a document ID, history event ID, and molecular revision. A single matching current document head is selected initially. When two current documents have identical molecular content, neither is chosen automatically: choose the intended document and event. The source controls show document and event IDs. They list up to 100 matching historical events and also accept an exact retained event ID. Inputs and products are paginated in groups of 25; pagination does not discard selections.

The target is the active document's exact head event and must match the candidate's target revision. It is a comparison binding, not automatically a causal parent. Product history parents come from the operation's declared source references. Source heads, undo/redo navigation and active target remain unchanged. Opening an individual product document is a separate user action.

## Inspect exact retained versions

Run details offers **Open target version**, **Open source version** and **Open
product version**. Each action carries the run ID, recorded role, exact
document/event/revision binding and opening workspace epoch. The host resolves
that role against the retained run again; equal DNA in another event or document
is not a substitute. Target/input/product role membership is checked separately
from content equality, including explicit input IDs and product step indexes.

The version opens in a read-only sequence/map viewer with coordinate selection
and annotation navigation. It reuses the existing virtual reference canvas rather
than constructing a fake design plan or running a new scientific assessment.
Opening or returning to the run changes no document head, active sequence,
history edge, Undo/Redo stack or recorded status. The head notice describes the
state when this frozen snapshot opened; exact IDs remain available in Details.

**Fork editable copy** is a separate explicit action. The host checks the live
epoch and displayed request, freshly resolves run membership, then uses the
existing `DocumentHistory::fork_event`. The new document records the exact selected
event as its parent; all original heads, assets and candidates remain retained.
Workspace/document budgets are checked before publishing the new document. Other
unfinished primer/assembly drafts are preserved. Forking copies no current
verification authority and does not promote imported physical descriptors to
fresh reconstruction evidence.

`web::run_event_model` contains the native-testable resolver/fork operation.
Borrowed model/count/byte preflight precedes hashing and run parsing; the snapshot
clones only the selected bounded molecule. The controller accepts supported plan
input IDs, including spaces/Unicode, without imposing document-ID syntax on them.
Native fixtures use real recorded PCR runs, later edit/revert events with equal
DNA, role/alias mismatches, missing records and fork parent/rollback checks.
Browser acceptance remains deferred; the existing browser scripts below were not
run for this connection.

## Recording and replay authority

Recording locks editor mutation while native reconstruction is pending. Before installation, the browser checks the complete source fingerprint, workspace epoch, dialog lifetime, worker response identity and restoration validity. A failed or stale reconstruction leaves the original editor state installed. Successful products and their associated history/evidence then enter the per-record save queue; only each library receipt establishes that record's durable save. Multi-product editor installation is not a whole-workspace database transaction. See [record saving](RECORD_SAVING.md).

The run details interface opens with **Recorded history · unverified on opening**. Historical status and engine strings are never current verification authority, including after archive import and browser reload. **Replay cloning run** checks the retained exact source events and reconstructs the plan using the current worker. The resulting evidence belongs to this session and is discarded when the workspace epoch changes. Responses after dialog unmount or source snapshot changes are ignored. **Download run replay JSON** checks the snapshot again and uses a streaming 8 MiB JSON limit. Replay reports compare the current engine, product identities and status with the recorded assessment. Source-event integrity and deterministic reconstruction do not establish physical reagent provenance.

Only explicitly recorded DesignPlan operations establish this ancestry. Existing previews and legacy actions without a retained plan are not retroactively assigned inferred cloning ancestry. Some may continue to offer evidence or a candidate that can subsequently be recorded; a preview alone is not a retained run.

Developer browser coverage is in `scripts/run_history_browser_qa.py`, using isolated local Chrome and synthetic sequences. The application itself calls no external scientific executable.
