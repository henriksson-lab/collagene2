# Technical-debt review — 7 December 2026

Source reviewed: `abead1dd9fd8ab1b386f312bed411cb9fd7f1825`.
Three parallel, read-only audits covered cloning/scientific ownership,
server/AI/persistence, and frontend lifecycle. Findings were consolidated and
checked against their callers. This is a targeted source audit, not an exhaustive
correctness certification. No code fixes, Cargo builds, browser checks, or
application HTTP checks were performed for this review.

The [project plan](../PROJECT_PLAN.md) owns the pending implementation queue.
Existing product exclusions remain, including production login rate limiting
and fair admission. No compatibility adapters, migrations, alternative internal
workflow representation, or broad GUI rewrite are proposed.

| ID | Priority | Finding | Cohesive fix |
| --- | --- | --- | --- |
| R1 | P2 | Deleted components leave overlap/Golden Gate recipes behind | Make method-owned component cleanup cover all preparation kinds |
| R2 | P1 | Concurrent ChatGPT sign-ins can persist an unreadable personal profile | Validate account installation atomically and complete the account-capacity lifecycle |
| R3 | P2 | Valid lab and personal settings can produce an invalid effective roster | Give aggregate connection bounds and ownership one explicit contract |
| R4 | P2 | A second server can interrupt the first server's live AI recordings | Acquire exclusive writer ownership before startup recovery |
| R5 | P2 | Reading AI settings cancels an active chat request | Publish configuration revisions only after actual changes |
| R6 | P2 | Personal requests discard model caching and refresh unrelated accounts | Retain an owner-scoped runtime and refresh the selected credential when needed |
| R7 | P2 | Workflow-only protocol export reconstructs twice using a placeholder target | Separate reconstruction from optional target comparison and reuse fresh evaluation |
| R8 | P2 | Original Collagene project imports repeat the entire project per molecule | Retain one original package with explicit record bindings |
| R9 | P3 | Hidden, unopened AI panels start provider discovery | Initialize chat discovery on first opening |

P1 denotes a persistent profile-integrity failure. P2 covers reproducible
scientific-state, authorization, recording, performance, or import limitations.
P3 is avoidable startup work.

## R1 — Remove every method's component-bound preparation

[Workflow::remove_component](../../crates/core/src/planning/workflow/mod.rs#L853)
removes recipes only through `ligation_settings_mut()` at line 890. Overlap and
Golden Gate preparations survive. Meanwhile,
[capture](../../crates/core/src/planning/workflow/mod.rs#L411) reuses the first free
`component-N` ID, and
[prepare_components](../../crates/core/src/planning/workflow/mod.rs#L131) preserves
any existing recipe with that ID.

Removing a component and capturing a replacement can therefore silently retain
the previous component's explicit primers, digest choices, or supplied-material
declaration. Subsequent sequence validation may reject some inherited choices;
that does not make silently inheriting the preparation acceptable.

Have `BuilderMethod` own component-reference removal for every applicable method,
using the existing general preparation accessor and clearing method-specific
references where necessary. Keep `Workflow` responsible for orchestrating removal
of its component, input, and placement. Verify delete/re-add behavior for overlap
and Golden Gate with explicit PCR, digest, and supplied recipes.

## R2 — Admit completed sign-ins against the current saved profile

[StartChatGpt](../../crates/chat-host/src/personal.rs#L247) checks the eight-account
limit before starting a flow. Multiple flows can remain pending, but
[PollChatGpt](../../crates/chat-host/src/personal.rs#L302) appends a completed new
account without rechecking the current count. Nine distinct flows started below
the limit can persist nine accounts. The next
[load](../../crates/chat-host/src/personal.rs#L83) rejects that same profile,
preventing personal settings from opening normally.

Validate the complete candidate profile before writing it, while holding the
existing owner/file locks. A rejected completion must leave the saved profile
intact and usable. Check replacement of an existing registration separately from
insertion of a new one.

Also resolve the capacity lifecycle: the current error asks users to remove a
saved account, but sign-out retains registrations and the UI has no removal
action. Provide an explicit, usable account-management policy consistent with
the OAuth registration/session rules; do not make manual JSON editing the remedy.
Verify concurrent completions at capacity and reconnection/sign-out behavior.

## R3 — Own the aggregate connection roster and its identities

[Personal::host](../../crates/chat-host/src/personal.rs#L148) combines shared
connections, personal API connections, and connected ChatGPT accounts.
[Config::validate](../../crates/chat-host/src/config.rs#L139) applies the same
eight-connection ceiling to both independently saved configurations and the
combined runtime. Default shared SciLifeLab plus eight accepted personal API
connections already makes available settings, model discovery, and chat fail.

String IDs have a related boundary problem. A valid shared ID `personal-own`
collides with personal local ID `own` after prefixing. Shared configuration does
not reserve these prefixes, while
[TestConnection authorization](../../crates/server/src/chat.rs#L312) treats
`personal-` and `chatgpt-` prefixes as proof of personal ownership. A shared
connection using those names takes the personal authorization branch. This does
not demonstrate a cross-user credential leak; it demonstrates that identity and
authorization disagree with the actual configuration owner.

Define bounded editable and effective rosters explicitly, including their wire
admission limits. Construct and resolve owned connection identities centrally;
authorize tests by resolved ownership rather than a caller-controlled prefix.
Reject invalid or colliding configurations before persisting them. Verify a
maximum valid mixed roster, collisions/reserved namespaces, and reader versus
maintainer access to personal and shared connections.

## R4 — Establish writer ownership before recovering interrupted history

[Writer::open](../../crates/chat-history/src/writer.rs#L83) unconditionally calls
[recover_interrupted](../../crates/chat-history/src/storage.rs#L223), which marks
all running turns interrupted. There is no exclusive writer lifetime lock.
The server opens history at
[startup line 211](../../crates/server/src/main.rs#L211), before binding its port
at line 302.

Starting a second server with the same configuration can mark the first server's
live conversations interrupted even if the second process subsequently fails to
bind. The original writer's later
[event append](../../crates/chat-history/src/storage.rs#L271) rejects those turns,
losing their subsequent recording. This affects AI history, not the plasmid
library transaction store.

Acquire exclusive native writer ownership before recovery and hold it for the
writer lifetime. Keep read/export access possible. Only demonstrably abandoned
recordings may be recovered. Verify a second writer cannot alter an active
writer's turn and that recovery works after the original owner exits.

## R5 — Do not treat reading settings as a configuration change

[PersonalConnections](../../crates/web/src/chat/personal.rs#L135) emits
`settings_changed()` for every `PersonalSettings` response, including its initial
read at line 168. The workspace remains mounted beneath settings.
[ChatPanel's revision effect](../../crates/web/src/chat/panel.rs#L241) responds
with model loading, whose
[first actions](../../crates/web/src/chat/panel.rs#L154) cancel inference, stop tool
traces, and move a pending user question back to the composer.

Opening AI settings or returning to My connections can therefore cancel a chat
without changing a setting. Emit configuration changes only after successful
mutations, completed sign-in, or sign-out. Do not force discovery after read-only
settings loads. Verify read-only navigation preserves an in-flight chat, while
real credential/model-setting changes retain appropriate invalidation.

## R6 — Retain the personal runtime and narrow credential refresh

[Personal::host](../../crates/chat-host/src/personal.rs#L170) creates a fresh Host
on each request through
[with_configuration](../../crates/chat-host/src/lib.rs#L59). Each new Host starts
with an empty model cache at line 54, defeating the intended five-minute reuse.
This happens whenever personal rows or accounts exist, including disabled rows
and signed-out accounts. Each chat can consequently rediscover every provider.

Additionally, [lines 136–143](../../crates/chat-host/src/personal.rs#L136) refresh
every expiring ChatGPT account before answering available-settings requests or
running an unrelated local model. Each refresh can take 20 seconds; several
accounts add unrelated network dependencies before normal operation timeouts.

Retain an owner-scoped effective runtime tied to current shared/personal
configuration revisions. Keep credentials and caches isolated between owners and
preserve shared admission limits. Refresh the selected credential when needed;
an unrelated unavailable account must not delay local-model chat or a simple
settings read. Test cache reuse, precise invalidation, owner isolation, and an
unreachable unused account.

## R7 — Reuse one fresh reconstruction for workflow-only protocol output

[request_context](../../crates/core/src/planning/workflow/mod.rs#L975) invents a
one-base `Calculation` target because the verifier requires a target even for
workflow-only documents. That comparison is deliberately hidden; this review
does not claim it is presented as independent verification.

[Protocol export](../../crates/core/src/output/workflow_protocol.rs#L210) first
resolves/reconstructs the workflow. Builder workflows consume its fresh evaluation,
but workflow-only export discards it and calls `CheckedProtocol::new()` at line
237, which [runs verification again](../../crates/core/src/verification/output.rs#L345).

Separate reconstruction from optional comparison against an independently stated
target. Let both protocol paths consume the same fresh, exact-plan native
evaluation. Preserve all operation/source checks, method-specific requirements,
and the distinction between reconstructed output and matching a builder. Never
reuse a deserialized or historical report as current authority.

## R8 — Retain an original Collagene project once per import package

[attach](../../crates/core/src/formats/original/mod.rs#L75) base64-encodes the
complete original project into every imported molecule.
[The record loop](../../crates/core/src/formats/original/mod.rs#L391) repeats that
attachment and rejects the aggregate above 32 MiB. A 100-record, 1 MiB project
requires roughly 133 MiB for repeated original attachments alone, so a modest
external project can fail import. The existing limit prevents unbounded growth;
duplication causes the coverage limitation.

Retain the immutable original project once under an import/package owner and
bind records to it explicitly, reusing existing archive/storage owners where
possible. Preserve exact originals, record identity, privacy, and self-contained
export where promised. Update current representations and callers directly.
Original Collagene support is intentional external-format compatibility and
must remain product functionality. Verify multi-record aggregate storage and
exact original-source retrieval without per-record project duplication.

## R9 — Start AI discovery only when requested

[App](../../crates/web/src/app/mod.rs#L4033) mounts ChatPanel unconditionally and
only hides its containing div. The panel's initial effect requests available
settings and model discovery, so workspace startup contacts AI providers even
when AI has never been opened.

Initialize discovery on first opening. If preserving hidden conversations is
desired, keep the initialized panel mounted afterward. Check that initial
workspace display starts no AI discovery and reopening chat preserves its state.

## Organization and implementation order

`python3 scripts/check_rust_layout.py` passed: 2,019 Rust files in 373 directories,
zero violations. The existing App module has 4,574 lines and remains above the
3,000-line ownership-review threshold. That warning is already tracked in the
project plan; this audit does not create another generic split-files task.
`web/workflow` and `web/biology` each have 19 direct Rust files; `web/workspace`
has 18. Extend cohesive existing owners or create domain subdirectories before
adding siblings near the ceiling.

Suggested coherent implementation batches:

1. Personal AI correctness/runtime: R2, R3, R6. Coordinate the shared wire/host/
   server/desktop boundaries in one batch; no temporary compatibility layers.
2. In parallel, frontend lifecycle: R5, R9; history ownership: R4; scientific
   workflow ownership: R1, R7. Keep each worker's owner boundary explicit.
3. Original-project import ownership: R8, preserving the existing archive and
   library privacy/transaction contracts.

Use focused regression checks for the stated failure scenarios, then one
coordinated native/WASM compile batch. Formatting stays limited to changed Rust
files. CI remains background work; user product review remains GUI acceptance.

## Implementation record

R1–R9 are implemented and focused integration verification passed against code
commit `e02d116ebc983af3faeaaaebdee7b5187b96deea`. The read-only review and source
references above remain the original finding evidence.

- R1: `BuilderMethod` removes component-bound preparations and supporting-source
  references across methods before a component ID can be reused.
- R2/R3: candidate personal profiles are validated before atomic writes;
  completing sign-ins rechecks capacity, and explicit account removal frees a
  slot. Editable rosters allow eight connections; an effective owner-scoped
  roster allows 24. Native resolved ownership governs connection-test access.
- R4: an owner-only, no-follow OS lock is acquired before history recovery and
  retained through worker shutdown/draining. Read/export access remains available.
- R5/R9: read-only settings loads do not announce configuration changes or force
  discovery; chat discovery waits for first opening and hidden conversations stay
  mounted afterward.
- R6: owner-scoped runtimes preserve discovery caches and configuration
  invalidation. Chat and connection tests resolve only their selected provider;
  ordinary settings reads do not renew unrelated accounts. Explicit full model
  discovery can renew the accounts it inspects.
- R7: comparison-free reconstruction has no target revision or positive target
  agreement. Builder verification retains its independent target; checked TOPO
  still requires one. HTML/PDF protocol export consumes one fresh evaluation.
- R8: normalized imports retain source files once in the existing attachment
  owner, with source hash and record-index references on molecules. Upload,
  migration, MCP, workspace archives, native documents, library hosting and
  repository adapters preserve those sources. Standalone native document version
  2 packages exactly the selected molecule's required sources. Public sharing
  checks the actual indivisible original container; a partial plasmid selection
  cannot disclose other project records. Private closures retain the necessary
  source without unrelated attachments. Scientific-only typed MCP preload does
  not need original project bytes.

Current contracts are native document 2, worker 172, chat 9, URL-source 3,
scientific report `science-55`, and publication closure
`library-document-closure-6`. There are no fallback decoders or migrations for
the superseded development encodings. No application database was reset or
migrated for this batch.

Completed verification:

- Coordinated native harness build, WASM frontend check, Linux Tauri check, and
  matching native server build passed using the shared Cargo cache.
- Workflow checks: 93 existing/current workflow cases passed, followed by final
  checks of all later-changed authoring, prefix replay and protocol-output paths.
- AI and recording: 53 chat-host, 13 wire, 14 history, five server chat, and one
  model-projection tests passed.
- Import/storage: 157 sequence-format cases passed, including the four new
  source-package cases. The pre-existing official Geneious research-data test
  remains ignored because its separately acquired input is not distributed.
- Nine library-sharing unit cases, the lab-host publication regression, the
  corrected repository push/clone regression and two MCP original/native
  roundtrips passed. Another 29 focused verification unit cases passed.
- The source layout inventory passes: 2,024 Rust files in 374 directories, zero
  violations; App remains a reviewed warning at 4,575 lines.

An overly broad initial protocol filter also selected an unrelated expensive
Golden Gate witness case. That case was stopped after the relevant individual
protocol cases had passed; it is not included as a successful completed suite.
No browser, screenshot or application HTTP checks were used for acceptance.
The preview updater may perform its bounded native settings-protocol smoke after
installing the exact matching frontend/backend. Full CI continues independently.
