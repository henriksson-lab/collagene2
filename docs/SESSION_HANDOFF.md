# Current implementation handoff — 1 December 2026

## Latest plan clarification — browser workers and small calculations

User clarified that browser workers were added to preserve responsiveness and
should not be removed categorically. Keep a small worker for rendering/layout,
browsing indexes or bounded local work when measurements show a benefit. Heavy
scientific jobs move to native background execution, outside server/native UI
threads. Tm and similarly small self-contained calculations can stay in WASM;
choose location by dependency size, runtime cost and interaction latency. Avoid
shipping heavy reference packs or introducing heavy dependencies for these helpers.
The current priority section, migration steps, execution table and target diagram
in docs/PROJECT_PLAN.md now reflect this distinction. Documentation-only edit;
no compiler, browser check, rebuild or deployment is needed for this clarification.

## Latest completed task — slow refresh and native execution investigation

The user reported slow/blank refresh, asked about binary sizes and requested an
investigation of moving work to native backends. Their chosen boundary is clear:
WASM owns speedy rendering/browsing and interaction; file parsers, file generation
and heavy scientific computation belong to the server or offline Tauri native host.
Small self-contained calculations such as Tm remain eligible for WASM.

Investigation is saved in docs/PROJECT_PLAN.md under Next priority — rendering-
focused WASM and native execution. Existing worker transport is browser-only even
in Tauri. PDF/image output already uses that browser worker; direct import/export
helpers also remain in the GUI. The existing native AnalysisSession can be reused
behind HTTP/IPC once lightweight protocol/domain types are separated from engine
owners. Moving endpoints alone is insufficient: remove actual frontend calls and
heavy dependency edges; retain local view caches and prefetch for responsive UI.
No native-execution migration has been implemented or goal created yet; the user's
request was to investigate. File parsers/migration and PDF/image/file exports are
first migration priorities. No external scientific programs; desktop stays offline.

Measured main WASM100690882 bytes, code74699183/data25632891; worker60570923.
Exact byte matching finds14132201 bytes of antibody reference JSON in each WASM,
plus enzyme catalog and ligation-source data. Font bytes occur in worker only.
Earlier Python gzip estimates differ from the deployed Rust encoder: actual live
transfers are25505864 bytes main and15213797 worker. Deployed backend before fix
was306288648 bytes (182919736 stripped copy); new backend306205616 bytes.

Immediate fix is deployed on8082 from PID758194: immutable static gzip with bounded
representation storage, proper Accept-Encoding/q=0, Vary, distinct ETags and HEAD;
HTML loading/failure indicator uses TrunkApplicationStarted. WASM/glue was reused
unchanged; no second frontend compilation for the bootstrap HTML edit. Same database,
members, origins, safe roots and unrelated services are preserved. Private rollback
executable/commands and old assets remain available; never read key contents.

Native build/test driver55177 is terminal0: four static/gzip cases and the existing
capability-marker case pass. A fresh diagnostic browser confirmed no startup
exception before the fix (2.88s local mount). After the fix, a cold profile at2 MiB/s
saw the loading indicator, mounted in16.54s, and removed the indicator, with no
exceptions or network failures. Browser work was limited to this completed-code
startup diagnosis; no screenshots or broad GUI acceptance checks.
State: /tmp/collagene2-fast-load-delivery.json.
Assets: /big/temp/collagene2-fast-load-20261201T181917Z-staged.
Evidence: docs/audits/browser-native-boundary.json.
Server sources, tests, Cargo.toml/lock and web/index.html changed. Scoped rustfmt,
layout audit (1829files/342dirs, zero violations/warnings) and diff check pass.
All work remains uncommitted; no push/release was requested.

## Completed delivery — compact GUI and Workflow builder

Port8082 now serves the completed GUI batch from native PID726994. Refresh
http://beagle:8082. Source includes one shared name/File/editor row; independent
Sequence and Map toggles (last visible view cannot be disabled); context-menu
Create; deduplicated workflow destinations; requested sequence-help removals;
compact component/combined feature maps and trash icons. Reverse mirrors
annotation coordinates and strand arrows. The raw Intended sequence section is gone.

The former intent is Workflow builder, including persisted enabled state/method.
Selecting PCR + HiFi writes native steps; builder edits regenerate them. Incomplete
builder drafts clear stale steps but retain the method. Native validation rejects
contradictory derived steps. Successful manual edits atomically disable the
builder while preserving its configuration; failed edits preserve both states.
Workflow-only/disabled-builder documents hide the builder and open Workflow.
Disable/re-enable controls and replacement-proposal code are removed. Internal
workflow encoding3 rejects other versions without adapters. See the current plan
in docs/design/CLONING_WORKFLOW_PROTOTYPE.md.

Final driver26833 is terminal0: all11 focused workflow cases pass, then actual
frontend compilation/staging passes. Native evidence:
/tmp/collagene2-workflow-builder-tests.json.
Assets: /big/temp/collagene2-shared-row-20261201T173948Z-staged.
Manifest: /big/temp/collagene2-shared-row-20261201T173948Z-manifest.json.
State: /tmp/collagene2-shared-row-delivery.json.
Static validation covers20 immutable assets,222117957 bytes, source hashes and
branding byte equality. Layout:1829 Rust files,342 directories, no violations or
size warnings. No browser, screenshot or HTTP application checks.
Permanent evidence: docs/audits/workflow-builder-ui-integration.json.

Native startup and the process-owned listening socket pass. Only --assets changed;
the database, members, MCP-safe root and unrelated services are preserved. Private
configuration stays /big/temp/collagene2-preview-08c94bf-private; do not read key
contents. shared-row-rollback-command.json and previous assets remain available.
All source changes are uncommitted; no new goal, release or push was requested.
The current feedback batch is complete; wait for user review.

## Follow-up — compact shared controls and context Create

Source removes duplicate new/current workflow destination actions: each existing
workflow appears once (current is marked), with one New cloning workflow… action.
Both toolbar and context menus use this structure. Create has moved completely
from the toolbar into the shared sequence/map context menu, containing Annotation,
PCR product and Assembly with the original callbacks. Hover/open/reset behavior
matches the other context submenus; source/selection guards remain unchanged.

Undo, Redo, Edit selection, Send selection to, Analyze, Find, the Sequence/Map
toggles and RE controls share one editor-view-bar. The redundant editor-toolbar
wrapper and its CSS are removed. Controls may wrap if viewport width requires it.
The plasmid name and File dropdown now occupy the same shared row as well; the
separate document-header wrapper and obsolete CSS are removed. Long names truncate
with a full-name tooltip; imported-source metadata remains with the name.

Focused final-batch WASM check log:
/big/temp/collagene2-create-toolbar-check.log (session10985, terminal0; passed).
This check covers Create/context and the shared control row. The subsequent
plasmid-name/File relocation and sequence-view cleanup are small presentation edits;
scope-formatting, layout audit and diff checks pass. No additional compiler run
was started for these edits. Removed the requested restriction hover/source-scan
notes, Editing help, the routine Visible tracks complete message, and the general
Reload sequence tracks control. Successful loading leaves no empty status row.
The failure-only retry action and actual calculation warnings remain.
Layout:1828 Rust files,342 directories, no violations/warnings. No browser/HTTP
checks. The deployed PID415420 predates this follow-up; the user has now requested
seeing the shared row, so delivery is running as described above.

## Completed user-feedback task — menus and supplied branding

Source is complete. Clipboard actions are in the shared selection right-click
menu, Find owns its query/options/results inside the dropdown, and the folder
toggle sits at the top left of the shared tabs. The old rail is removed and
hiding Documents reclaims its full width. Selection/source guards remain.
Menu children stay mounted while hidden so async clipboard actions survive closure.

The supplied Henlab PNG is copied unchanged above the README title. A compact
C SVG appears beside the tabs and as favicon; PNG/ICO/ICNS exports update desktop
icons. See docs/BRANDING.md. Four existing clipboard-model cases pass; current
source passes the focused WASM check. Rust layout:1828 files,342 directories,
zero violations/warnings. No browser, screenshot or HTTP application checks.
Evidence: docs/audits/menu-branding-ui-integration.json.

Actual preview build session42805 is terminal0. Static staging validates20 assets,
222152768 bytes, including all five branding files with source-byte equality.
State: /tmp/collagene2-menu-branding-delivery.json.
Assets: /big/temp/collagene2-menu-branding-20261201T130928Z-staged.
8082 now serves this build from native PID415420; startup and its process-owned
listening socket pass. Only --assets changed. Private configuration, database,
MCP root and unrelated services remain intact; rollback metadata and old assets
are retained. No browser/HTTP application checks were run.

This feedback task is complete. Refresh http://beagle:8082. All changes remain
uncommitted; no new goal, release or Git push was requested.

## Completed user-feedback task — compact workflow UI

The user approved removing redundant GUI controls after reviewing the deployed
prototype. Current source unifies sequence/workflow tabs and Documents navigation,
puts the logo beside the tabs and creation/import actions under one + menu,
removes the old top bar, duplicate Open/Paste/Workspace controls and plasmid
statistics row, and moves messages to the status bar. Component-added messages
are suppressed. Placed components disappear from the collection display; removing
an intended placement returns the component there. Literal spacer DNA is editable
in intent and introduced through native PCR tails by the existing narrow generator.

One shared workspace::document_tabs_model::Tabs owns open/active state for both
kinds. DocumentItem/DocumentKind distinguish sequences from workflows without
fake DNA metadata. The former workflow-only tab strip/active/open state is removed.
Workflow checks run automatically with a500ms debounce, edit-based invalidation,
cancellable native-worker jobs and stale-reply guards. The effect tracks a
revision/focus memo; all other entry reads inside it are untracked to avoid loops.
Results are in the shared footer. There is no manual check button.

Workflow file encoding is now2 (typed component/spacer intent); version1 is
explicitly unsupported, with no fallback or migration. Scientific worker/plan
protocols are unchanged. Existing scientific tools and the assembly wizard remain.

Final native/WASM check driver47353 is terminal0. All11 focused cases pass
(6 workflows,5 tab-lifecycle); WASM passes. Evidence prefix:
/big/temp/collagene2-compact-workflows-final-
Permanent evidence: docs/audits/compact-workflow-ui-integration.json.
No browser/HTTP checks or broad suites. Changed Rust files were scope-formatted;
layout audit checks1827 files in342 directories with zero violations/warnings.

Actual frontend build/stage40904 is terminal0;15 immutable assets,
222027054 bytes; references/integrity/WASM headers pass static validation.
Source hashes remain unchanged. State: /tmp/collagene2-compact-delivery.json
Assets: /big/temp/collagene2-compact-workflows-20261201T075533Z-staged
Manifest: /big/temp/collagene2-compact-workflows-20261201T075533Z-manifest.json

8082 now serves the compact layout from native PID66646. Startup and the
process-owned listening socket pass. Only --assets changed; database, member
credentials, MCP-safe root and all unrelated ports/services were preserved.
Private configuration: /big/temp/collagene2-preview-08c94bf-private.
Never read/print key contents. The compact-rollback-command.json metadata and
previous prototype asset directory remain intact. All changes are uncommitted;
no new goal, release or Git push was requested for this feedback task.

Current review entry: refresh http://beagle:8082 and use + beside the shared tabs.
The requested feedback task is complete; wait for further user review rather
than expanding method, graph or database scope.

## Completed prototype goal

Implement the approved additive
[cloning workflow proof of principle](design/CLONING_WORKFLOW_PROTOTYPE.md).
Retain all existing GUI elements. Broader GUI redesign, graph editing, other
cloning methods, database synchronization and MCP authoring are outside scope.

The preceding stable batch is committed/pushed; v0.0.1 points to ca85c3b.
The prototype is an uncommitted experiment on top of that checkpoint and is
now deployed for user review at http://beagle:8082. The approved goal is complete;
wait for user feedback before expanding the redesign.
The conceptual proposal is [workflow tab design options](design/CLONING_WORKFLOW_TABS.md).

## Implementation

`crates/web/src/workflow` owns the prototype document and UI. Workflow stores an
optional intent plus the existing native DesignPlan, not another executor.
Captured parent sequences, source identities and ranges stay immutable. The
component collection and intended-product arrangement are separate. Design and
Steps views stay mounted; multiple named workflow tabs retain unfinished work.
One workflow is designated as the collection destination. Sequence and map
right-click menus and the toolbar can send a selection or whole DNA document.

Explicit generation uses PCR plus native ProfiledOverlap with the default HiFi
profile. Reversed components use reverse-primer tails and oriented assembly
operands, rather than unsupported direct Bottom PCR on imported inputs or an
unnecessary extra PCR. Existing steps get a replacement preview. Manual PCR and
overlap steps, sources, primers, orientations and overlaps are editable. Intent
removal preserves steps. Existing worker Verify reconstructs products; intent
matching uses native circular-rotation comparison and full report status.
Results are invalidated on edits and async replies are bound to ticket/document
fingerprint. Workflow-only calculation does not claim an intent match.

Save/reopen uses one bounded binary .cg2workflow encoding; unsupported signatures
and trailing data are rejected. No prior encoding, decoder fallback or database
integration. Checks are not persisted. Closing a tab retains it for the current
session; page reload requires a saved file.

## Verification and delivery

Final check driver38503 is terminal0. Native build, all five focused tests and
WASM check pass. Evidence prefix: /big/temp/collagene2-workflow-final-
The tests include native report validation, both product topologies and all four
two-component orientation combinations. Permanent scoped evidence:
docs/audits/workflow-prototype-integration.json. No broad suite or browser
checks were run. The layout audit checks1827 Rust files in342 directories with
zero violations or size warnings. Source hashes are unchanged since that audit
and the build snapshot; changed Rust files were formatted only.

Actual preview build/staging37089 is terminal0.15 immutable assets,
222147831 bytes, with references/integrity/WASM headers checked statically.
Assets: /big/temp/collagene2-workflow-prototype-20261201T002126Z-staged
Manifest: /big/temp/collagene2-workflow-prototype-20261201T002126Z-manifest.json
State/source hashes: /tmp/collagene2-workflow-delivery.json
Active worker:45e76389584a236068c93be2f49a72bc68358ff74a559dc22453a195826a95cf

The preceding prototype deployment used native server PID3701641 (now superseded). Startup and the
process-owned0.0.0.0:8082 listening socket are confirmed. No HTTP request or
browser check was made. Only the --assets path changed; the existing database,
member credentials and restricted filesystem roots were preserved. Private
operator configuration: /big/temp/collagene2-preview-08c94bf-private.
Never print/read the preview key. Rollback command metadata is stored privately
in prototype-rollback-command.json. The previous asset root remains intact:
/big/temp/collagene2-next-phase-public-20261129T211305Z-staged.
Ports8083/8084/8791 and unrelated storage/services were not changed.

Refresh http://beagle:8082 and choose + New cloning workflow above the sequence
tabs. Use the review walkthrough in the prototype scope document. Save a local
workflow file to retain it across page reloads. No new release or Git push was
made for this experiment; v0.0.1 remains the preceding published checkpoint.

## Repository constraints

Do not read, hash, search or stage docs/GATEWAY_STRAND_GEOMETRY.md. Its untracked
status is unrelated to this batch. Exclude it before any file scan/snapshot.
Use /big/temp/collagene2-lean-target and /big/temp/collagene2-tmp for builds; no
new caches. Keep the approved prototype scope and minimal verification. The approved prototype goal is complete. Do not start the broader redesign
without user feedback.
