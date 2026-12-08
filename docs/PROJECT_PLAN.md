# Collagene 2 product and architecture plan

Current implementation priorities updated: 8 December 2026.

Source constants and the integration record define current internal versions.
Unsupported internal versions are rejected.

Related research: [Open source molecular cloning software comparison](OPEN_SOURCE_LANDSCAPE.md). The survey is retained for context; its projects are not implementation foundations.

Current progress: [Implementation status](IMPLEMENTATION_STATUS.md). Local build and example workflows are described in [README](../README.md).

Collagene 2 will be a Rust molecular cloning and sequence design application, delivered first through Leptos and WebAssembly in the browser, followed by a Tauri desktop application. Its distinguishing workflow is to let an AI propose a design through MCP, reconstruct that design with deterministic algorithms, inspect the evidence interactively, and export reproducible cloning instructions as HTML and PDF.

The foundation comprises shared `collagene-model` document/location types, a native Rust scientific engine, a WebGL2 sequence renderer, lightweight browser view caches and typed binary application messages. Existing libraries supply parsing, alignment primitives, UI infrastructure, and serialization. The molecule model, cloning chemistry, annotation transformations, design verification, and interactive sequence layout require substantial application code.

This is the single current implementation plan. Product scope, current work and
validation evidence are kept separate; dated execution histories are not pending tasks.

## Technical-debt work queued (sixth review, 8 December 2026)

The [sixth parallel review](audits/technical-debt-2026-12-08-sixth-review.md)
checked version 0.0.6 (`1aa592c`). Three concrete findings remain to implement;
previous completed batches remain complete. No new scientific defect was
confirmed in the inspected PCR/TOPO/primer/protocol paths.

| ID | Priority | Work |
| --- | --- | --- |
| I1 | P2 | Resolve genuinely rejected autosaves explicitly: preserve the newest capture, offer save-as-copy/discard, retire the exact queue row, and keep the competing head protected. |
| I2 | P2 | Distinguish private-settings precommit failure from post-rename durability failure; publish/invalidate the committed settings under the existing owner. |
| I3 | P2 | Retain existing bounded server admission through preference-file transactions, including actual native completion after caller cancellation. |

I1 can proceed in parallel with a shared services/storage owner for I2/I3. Use
current queue/store owners and one coherent verification batch; preserve atomicity,
account isolation and current-format validation. No compatibility layers or new
production login fairness/rate-limiting policy are proposed.

The requested [0.0.6 release](https://github.com/henriksson-lab/collagene2/releases/tag/v0.0.6)
is published; its required native/web checks and desktop package workflows passed.
The sixth review was read-only apart from this report/plan; layout inventory has
zero violations. It performed no compilation, tests or browser acceptance checks.

## Implemented technical-debt work (fifth review, 8 December 2026)

H1–H10 from the [fifth parallel review](audits/technical-debt-2026-12-08-fifth-review.md)
are implemented. All **281 focused regression cases**, coordinated native harness
compilation, the final WASM check and the backend build passed. Runtime source is
`30a6bc1`; `56583bf` adds only two CI fixture corrections. No finding from this
review remains queued.

| Priority | Findings | Work |
| --- | --- | --- |
| First, science | H1 | Bind primer analysis and PCR protocol naming to the actual component/PCR occurrence when several contributions share one source vector. |
| First, forms | H2 | Keep displayed controls and subsequent actions consistent with admitted drafts after rejection; handle incomplete text explicitly. |
| First, identity | H3 | Retain existing SAML processing admission until native verification actually ends after cancellation. |
| First, chat | H4 | Keep terminal proposal admission in its backing response bytes and offload large frame encoding. |
| With H1 | H7 | Share one admitted immutable primer-analysis frame within execution and across native PCR protocol stages; retain external report checks. |
| With H2 | H6 | Stage actual draft-asset deltas against an admitted immutable workspace footprint instead of reconstructing/revalidating all retained data per keystroke. |
| Parallel persistence | H5 | Subscribe autosave to authored workflow changes, not transient focus/progress/error signals. |
| Parallel protocol | H8 | Reuse the exact fresh intended TOPO product; still evaluate distinct alternatives. |
| Parallel settings | H9 | Offload complete owned private-settings read/edit/commit sections, preserving saved/runtime consistency and locking through cancellation. |
| Small cleanup | H10 | Remove the identity lineage DTO wrapper and format its source declarations; retain useful macros and existing source-size rules. |


The existing owners retain atomic draft admission, complete workspace bounds,
independent native PCR verification and separately checked external reports.
No compatibility layers or generic persistence frameworks were added. Production
login fairness/rate limiting remains out of scope.

Windows CI found a stale workflow-header assertion and a timestamp-only temporary
directory collision. Both test fixtures are corrected in `56583bf`; the three
receipt tests passed locally in parallel. Platform CI continues in the background.
The verified runtime/artifact identity remains `30a6bc1`; delivery admits only the
exact reviewed test-only descendant changes, preserving its actual source identity.
Port 8082 now runs the matching verified `30a6bc1` bundle with development no-auth,
configuration and the schema-2 database preserved. The review records delivery
and background CI evidence.

Layout inventory: 2,037 Rust files in 375 directories, zero violations. App's
existing 4,557-line warning received an ownership review; its small additions
wire existing owners and do not justify splitting the application solely for size.
No browser or screenshot acceptance checks were used.

## Implemented technical-debt work (fourth review, 8 December 2026)

G1–G7 from the [fourth parallel review](audits/technical-debt-2026-12-08-fourth-review.md)
are implemented in one coordinated batch. All **203 unique focused regression
cases**, native harness compilation, the WASM check and the backend build passed.
The runtime source is `58ea459`. The verified backend was built at `98e0271`;
subsequent edits affect only the WASM frontend and excluded unit-test fixtures,
so its frozen manifest records both identities without rebuilding unchanged
backend code. Completed batches below remain complete; the remaining draft paths
identified after F1 are now owned explicitly.

| Workstream | Findings | Implementation |
| --- | --- | --- |
| AI result delivery | G1 | A typed native-proposal result survives failed final model summaries; cancellation, authorization loss and retired configuration still revoke delivery. |
| Migration lifetime | G2 | Heap task guards outlive modal disposal and precede every late reactive access. |
| Draft integrity | G3 | Typed draft owners admit editor state and retained assets together against the complete workspace bound; preparation forms use the same owner directly. |
| Source processing | G4 | Parsing, provenance checks, gateway validation and MCP insertion run off async workers, retaining admission through actual CPU completion after cancellation. |
| Native output reuse | G5, G6 | Builder product capture reuses exact-bound native evaluation; gel tables consume bounded same-pass bands. External capture still verifies independently. |
| Workflow ownership | G7 | Removed redundant workflow mirroring and preparation/draft synchronization effects. Complete snapshots own persisted workflows. |

Chat messages advance from 9 to 10 for the typed native-only result; unsupported
version 9 is rejected. Other internal encodings remain unchanged. No database or
configuration replacement is required. The layout audit passes (2,036 Rust files
in 375 directories); App's existing 4,543-line ownership warning remains tracked.
Development no-auth and existing scope exclusions remain unchanged.

Independent preceding CI follow-up corrected a stale pooled-source repository
fixture; its three affected regressions pass locally. The Windows diagnostic
rerun passed all 58 chat-host tests and all eight marked provider cases. The
earlier abort did not reproduce; its cause is unconfirmed. Desktop/web checks
passed for the preceding source, whose preview remains in service until matching
new artifacts are ready. Matching preview delivery and CI continue in the
background; CI does not block feature work.

## Implemented technical-debt work (third review, 7 December 2026)

F1–F6 from the [third parallel review](audits/technical-debt-2026-12-07-third-review.md)
are implemented in one coordinated batch. All **405 focused regression cases**,
native harness compilation, the WASM check and the backend build passed. The
final source is `f3b2e0f`; its last change is native-test-only. CI and matching
preview delivery continue in the background. Completed R1–R9 and S1–S6 below
remain complete.

| Workstream | Findings | Implementation |
| --- | --- | --- |
| Workspace integrity | F1 | One full staged-frame admission owner covers edits, imports, retained assets, workflow changes and compound mutations before live state changes. |
| AI configuration | F2 | Active base/effective providers pin shared and personal generations; settings reads remain non-cancelling. |
| Find lifetime | F3 | Component-owned cancellable tasks capture their request before scheduling and guard disposed/stale completions. |
| Native workflow ownership | F4, F6 | Fingerprints and receipts are structural; explicit native capture admission is shared within its phase. Stage replay stops after the latest requested producer. |
| Original-container ownership | F5 | Benchling/Geneious join the pooled source owner; exact originals and container-wide inventories stay outside scientific-only selections. |

The native document payload remains current version 2. Original-source packages
use version 2 and one generic format/hash/record binding; obsolete embedded/source
encodings are rejected without adapters. Worker messages are 173, source gateway
messages 4, scientific reports `science-56`, file-service contexts 3 and publication
closures `library-document-closure-7`. Existing database/configuration files and
development no-auth are preserved. Layout limits pass; App's existing ownership
warning remains tracked. CI and matching preview delivery stay background work.

## Implemented technical-debt follow-up (7 December 2026)

S1–S6 from the [second parallel review](audits/technical-debt-2026-12-07-followup.md)
are implemented. All **125 focused regression cases**, native compilation, the
WASM check and the preview backend build passed against source `b3be8ac`. Platform
CI covers the unchanged desktop shell and continues in the background. The
completed R1–R9 batch below remains complete.

| Workstream | Findings | Implementation |
| --- | --- | --- |
| Selected desktop MCP scope | S1 | Admit the exact selected scientific/history closure without separate original blobs. Embedded foreign originals require their complete actual record roster. |
| Import lifecycle and admission | S2, S3 | App-owned cancellable tasks reject stale completions. Incremental deduplicated byte admission and full staged-workspace validation precede atomic installation. |
| Lab tree byte accounting | S4 | Share raw-byte plus bounded-metadata accounting with sequence imports; retain aggregate limits and atomic rejection. |
| AI credential concurrency | S5 | Account-specific rotation locks span renewal; short profile read/commit sections preserve concurrent edits and sign-out/removal. |
| TOPO protocol reuse | S6 | Use the fresh evaluation's exact preparation material for orientation appendices. |

Internal versions and existing databases remain unchanged in this follow-up.
Layout limits pass; App's existing ownership warning remains tracked. Existing
scope exclusions remain. CI and matching preview delivery stay background work.

## Implemented technical-debt batch (7 December 2026)

The [parallel source review](audits/technical-debt-2026-12-07.md) records nine
confirmed findings against `abead1d`. R1–R9 are implemented in the coordinated
batch. Focused native tests, the WASM compiler check and Linux Tauri compilation
passed against code commit `e02d116`; the complete platform CI matrix runs in
the background. Earlier completed batches below remain completed.

| Workstream | Findings | Implementation |
| --- | --- | --- |
| Personal AI correctness and runtime | R2, R3, R6 | Admit completed sign-ins atomically, unify aggregate connection bounds/ownership, retain owner-scoped discovery caches, and refresh only needed credentials. |
| Scientific workflow ownership | R1, R7 | Remove every method's recipes when a component is deleted; reuse fresh reconstruction for workflow-only protocol export without a fake comparison target. |
| History ownership | R4 | Acquire exclusive writer ownership before recovering interrupted conversations. |
| Frontend lifecycle | R5, R9 | Keep read-only settings navigation from cancelling chat; defer initial discovery until AI is opened. |
| Original-project import ownership | R8 | Retain an original Collagene project once per import package with explicit record bindings. |

The implementation uses direct current-format updates: native documents version
2, worker messages 172, chat messages 9, URL-source messages 3, scientific reports
`science-55`, and publication closure `library-document-closure-6`. Unsupported
versions are rejected. Existing databases and preview authentication settings
are preserved. Layout limits pass; the existing App ownership warning remains
tracked below. Existing scope exclusions remain unchanged.

## Implemented audit batch (5 December 2026)

The [0.0.3 technical-debt review](audits/technical-debt-2026-12-05.md) is the
basis of the accepted implementation batch. Its findings were established by
read-only source review; the current fixes and institutional features are
implemented and covered by focused native checks. Both requested example views
have been captured from the CI frontend. Full platform results belong to the
source commit in GitHub Actions; the user retains product/GUI acceptance. No
general GUI/graph rewrite is proposed.

| Order | Workstream | Scope / findings |
| --- | --- | --- |
| First | Scientific and async correctness | Bind assembly backbone roles to their operation/source mapping (D1); require workspace epoch and exact run identity for analysis completion/cleanup (D2); finish laboratory stage identity in alternative output (D4). |
| Parallel desktop/UI owner | Actionable failure and recovery | Visible native startup errors (D5); document names and direct branch/push recovery actions instead of internal IDs (D13). |
| Next, import/repository owner | Private batch archive ownership | Avoid repeating a complete workspace per imported record; preserve exact originals, atomicity and privacy (D3). |
| Next, scientific/performance owners | Bounded repeated work | Stream existing fingerprint bytes and reuse fresh in-process export products/templates (D6); narrow reactive invalidation only where justified (D7). |
| With schema changes | Typed state and admission | Replace English labels as eligibility control (D8); consolidate operation tags/resource profiles (D10). |
| Follow-ups | Target boundaries and delivery | Native-gate exporter execution/dependencies (D9); checked-in release coordination without duplicate branch/tag builds (D11); shorten this plan and relocate historical execution records (D12). |

The [4 December findings](audits/feature-debt-current.md) A1/A3–A12 were delivered
in the preceding fix batch; [integration evidence](audits/audit-fixes-current-integration.json)
records its scoped checks. The new review identifies remaining current paths,
not a reason to repeat those earlier changes. Production login rate limiting and
fair admission remain excluded. Other scope exclusions and the BAM/BAI deferral
remain in force. Older dated checkpoints below are reference material, not
competing implementation queues.

Current builtin catalogue: edition `2026-12-04.1`, **250 enzyme identities / 287
product formulations**. Existing mixed-ion thermodynamics, bounded energy-based
structures and constrained primer placement are implemented; connect/extend their
owners rather than implement replacements. Counts alone do not prove full vendor
roster or per-product condition coverage. [Format scope](FORMAT_DELIVERY_MATRIX.md)
remains profile-specific.

Batch shared schema/caller changes and focused native/WASM checks after coherent
source edits. The user's product review remains primary GUI acceptance. Existing
scope exclusions and the BAM/BAI deferral remain in force.

## Completed technical-debt follow-up (second review, 6 December 2026)

U1–U3 from the [second parallel audit](audits/technical-debt-2026-12-06-followup.md)
are implemented. Find/MCP restriction-site search uses the full pinned geometry
catalog and explicitly marks unresolved mechanisms. Workflow imports are pinned
to their workspace, connection and owner, with concurrent imports independent.
Reliable receipt encoding, SQL, lookup and backup verification share one 2 MiB
bound; reliable metadata schema 2 rejects unsupported versions directly.

The audit's implementation record tracks focused native/WASM verification.
The base library schema and existing transaction boundaries remain unchanged.
The earlier T1–T5 batch remains complete.

## Completed technical-debt batch (6 December 2026)

The five findings in the [parallel source audit](audits/technical-debt-2026-12-06.md)
are implemented. Account-owned workspaces are disposed on explicit logout or a
change of identity, while same-owner transient reconnects retain a frozen view.
Chat history uses a bounded native writer with terminal retry; compilation and
preparation choices share one immutable source replay frame, independently of
verification. Domain views now own the previously compressed inline shell code.

The integration record in the audit tracks focused native/WASM verification.
The readable App remains above the 3,000-line review threshold: it owns shared
session/controller composition and callback wiring; future feature rendering
must stay in domain views, and further shell growth requires extracting wiring.
It remains below the 5,000-line limit. Existing product exclusions remain.

## Active AI planning goal (6 December 2026)

Implement harness improvements 1–5 first, then the native `plan_construct` tool.
Implementation and focused verification are complete: 39 chat-host, nine wire,
five server chat, eight construct and four donor-selection tests passed, along
with the WASM compiler check and offline native evaluation baselines. Live Qwen
deletion, two-vector swap and three-vector assembly trials each used two model
requests without tool errors and returned native `MatchesBuilder` assessments
for the independent expected targets. This is a small qualitative sample.
Use [the recorded failures and design](design/QWEN_CLONING_PLANNING.md) and
[real-plasmid questions](../fixtures/ai_design/addgene/README.md) to check behavior.
Two recorded failures exhausted our six model requests; neither was truncated by
the provider. Discovery, nested arguments and oversized results consumed turns.

1. Reserve an answer-only final request and allow at most twelve provider requests,
   with separate bounded tool counts and one shared time budget across hosts.
2. Replace raw internal tool DTOs in chat with small typed current requests; Rust
   owns exact document bindings and routine defaults. Keep basic inspection tools
   available while discovering bounded advanced groups.
3. Return compact bounded cards with full native artifacts available on demand,
   explicit incompleteness/continuation, and actionable argument/tool errors.
4. Check the current harness with scripted providers and a small set of public
   plasmid questions; do not dump answer rubrics into prompts or claim model
   performance from fixture-validation tests alone.
5. Then implement `plan_construct`: an explicit revision-bound source roster,
   backbone edits or ordered product contributions, independent intended target,
   existing native preparation/primer design and verification, and compact results
   linking to the one canonical workflow artifact. Start with deletion/two-source
   replacement, then three/four-source ordered assemblies and mixed digest/PCR
   through the same interface. Respect donor constraints and saved primers.

Source vectors, intended contributions and physical fragments remain distinct.
No alternate persisted workflow representation, natural-language classifier,
legacy argument decoder or broad optimizer is required. Existing data/config and
explicit development no-auth are preserved. CI/preview delivery runs in background.

Layout review for the donor selector: `web/src/app/mod.rs` is 4,573 lines. Its new
code only supplies open-document cards and captures an explicitly chosen current
revision; the chooser and selection behavior live in `chat/sources.rs`. Keep this
workspace wiring together for this batch rather than distributing its state
ownership. The 5,000-line ceiling and directory limits still apply.

Completed follow-up (7 December): native feature-gap selection now computes
deletion boundaries, reports affected annotations, and attaches the canonical
workflow to chat answers. The application saves that proposal as a workflow
document without changing the source plasmid. Compact summaries replace raw
workflow paging in the model context. Focused native tests and the WASM check
passed; live demonstration-plasmid replays produced the correct 130 bp deletion
and 4,670 bp target. See the harness evaluation for scope and remaining limits.
The App composition remains 4,574 lines; this batch adds one controller binding,
while import lifecycle and chat rendering stay with their domain owners.

Follow-up from the live trials: fusion/frame explanations remain unreliable.
Even with native inspection, Qwen added unsupported linker/regulatory details.
Evaluate a more focused native coding-junction inspection interface; retain
the distinction between native sequence verification and model explanation.
The expanded suite also exposed intent mismatches: a requested digest backbone
became PCR-only, a standalone CDS remained without its required stop, and an
ambiguous Kozak request was resolved without asking the user. Native checks
correctly assessed the submitted declarations; those declarations were wrong or
underspecified relative to the question. Follow up on an explicit backbone
preparation option for edit requests, clearer ambiguity feedback, and showing
the native proposal alongside the model's explanation. Do not mask these gaps
with a natural-language classifier or claim full biological validation.

## AI provider batch (7 December 2026)

The current integration batch implements four services: SciLifeLab, Hugging Face
and similar, OpenAI, and Anthropic, with personal API connections and local
ChatGPT plan sign-in. Native/WASM verification is in progress. This is not yet a
claim of a completed real-account OAuth login or live OpenAI/Anthropic inference.

1. Add native OpenAI Responses and Anthropic Messages adapters. Reuse the
   current context builder, native tools, proposal attachments, analysis budgets
   and histories. Keep provider-specific messages/tool-result blocks and required
   continuation data inside those adapters; do not make Anthropic pretend to be
   OpenAI Chat Completions. Existing local/SciLifeLab connections retain their
   actual OpenAI-compatible transport. Use direct Rust HTTP, not external CLIs.
2. Offer API-key authentication for both companies, with model discovery and the
   existing connection test. Separate administrator-provided lab connections
   from personal connections owned by the authenticated Collagene account.
   Personal credentials must not become shared lab configuration; protect them
   in native secret storage, exclude them from browser responses and logs, and
   keep account switching, disconnect and in-flight cancellation scoped correctly.
3. Add **Continue with ChatGPT** for eligible personal plans through OpenAI's
   documented open-source/local-app OAuth flow: stable per-installation host ID,
   dynamic client registration, PKCE/state/nonce and ID-token validation, scoped
   credentials and refresh/revocation. Use the public Responses API with
   `store: false` and `stream: true`, including this route's different model-list,
   parameter/tool restrictions and terminal usage-limit errors. Never silently
   switch a subscription request to separately billed API usage.
4. ChatGPT sign-in starts in Tauri/local deployments. The remote lab web UI
   explicitly offers API keys rather than a loopback callback on the wrong
   computer. Protected desktop-to-server credential transfer and ordinary remote
   web-app sign-in remain follow-up work; the latter requires checking OpenAI's
   registration/partner availability. Do not copy Codex credentials or use
   undocumented ChatGPT backend endpoints.
5. Anthropic's documented linked billing uses Claude Console organizations and
   excludes Pro/Max/other consumer subscriptions. API keys are the initial
   supported route; organization OAuth/linked billing can follow if useful.
   Do not present Claude subscription login as available. An external ChatGPT or
   Claude client can separately use Collagene's MCP interface where that client's
   plan supports it; that does not make the embedded chat subscription-backed.

Credential records use the existing private atomic store, account-specific
filenames and OS locks for refresh rotation across app processes. Account
changes invalidate in-flight personal-provider replies. A missing model remains
selected but unavailable until the user chooses another; it must not become an
automatic switch from subscription usage to API billing. Native provider traces
redact their bearer/API credential, including malformed response bodies.

Current primary references:
[OpenAI OSS plan usage](https://developers.openai.com/siwc/token-sharing-open-source),
[sign-in](https://developers.openai.com/siwc/token-sharing-open-source/sign-in),
[inference restrictions](https://developers.openai.com/siwc/token-sharing-open-source/preview-limitations),
[self-hosted VMs](https://developers.openai.com/siwc/token-sharing-open-source/self-hosted-vms),
[commercial registration](https://developers.openai.com/siwc/request-client-id),
[Anthropic linked billing eligibility](https://support.claude.com/en/articles/18467148-use-your-claude-platform-account-in-a-third-party-app).

## Institutional deployment batch

- [x] Use the **Collagene icon at the top right** as the account menu. In server mode
  show the current user, Logout and Settings. Settings opens the dedicated page;
  administrator-only panels/actions remain role-controlled. Desktop mode offers
  settings without implying an institutional account is required for offline use.
- [x] Add a dedicated **Administration** page with a left-hand navigation bar,
  replacing the current Users menu. Sections: server/lab configuration; user,
  role and access editing (including SSO setup/linking); storage/usage statistics.
  Include space used, plasmid totals across the lab and per-user counts where
  ownership/attribution is meaningful. Specify shared plasmid attribution so
  multi-user edits do not count one plasmid several times. Restrict changes to
  administrators; do not expose secrets or allow arbitrary filesystem paths.
  This is a focused administration UI, not ELN/inventory or organizational reporting.
- [x] Add an operator-enforced **SSO-only** setting that disables password login at
  the server, with an explicit administrator recovery procedure.
- [x] Make linking registered users to verified institutional SSO identities easier;
  preserve exact issuer/subject identity and administrator control over access.
- [x] Add direct **SAML 2.0** institutional SSO support, prioritized for university
  deployments that cannot provide an OIDC client or broker.
- [x] Add **LDAP / Active Directory** integration; define directory authentication,
  optional group-to-access mapping and account lifecycle explicitly before
  implementation. Keep administrator-controlled Collagene access and roles.
- [x] Write a practical lab/university server installation guide using public HTTPS
  **port 443**, a private localhost backend, service startup, first administrator,
  institutional OIDC setup, backups and updates. Users should visit a hostname
  without a nonstandard port. SAML/LDAP institutions can use an OIDC broker;
  direct SAML and LDAP/Active Directory are also supported.

These are deployment tasks, not production login rate-limiting/fair-admission work.
The user authorized implementation of this entire current queue on 5 December.
These deployment/authentication/admin items are implemented. The supported SAML
profile and directory configuration still require acceptance against an institution's actual provider.

## Implemented viewer extensions (5 December)

- [x] Virtual digest: choose among common commercial DNA ladders and view predicted
  fragment bands beside the ladder, with the expected fragment-size table. First
  inspect existing gel/ladders/catalogue support and extend its current model.
  Include sourced supplier/product identities, band sizes and highlighted reference
  bands; do not imply exact intensity/migration prediction without a stated model.
  Focused native checks and the WASM compiler pass; product review remains with
  the user.
- [x] Show the amino-acid translation of a selected DNA region inline next to the
  DNA sequence, with residues aligned to their codons and an obvious strand/
  reading-frame choice. Reuse the current translation engine and sequence tracks;
  inspect existing controls before adding another translation representation.
  Consider incomplete terminal codons, stop symbols, selected genetic code,
  reverse-strand direction and circular-origin selections. Keep controls compact.
  Focused native checks and the WASM compiler pass; product review remains with
  the user.
- Reference UI research: [SnapGene translations/ORFs](https://support.snapgene.com/hc/en-us/articles/10383962342804-Show-or-Hide-Translations-and-ORFs)
  displays translation tracks in Sequence view and distinguishes forward/reverse
  strands; [reading-frame control](https://support.snapgene.com/hc/en-us/articles/10383967310484-Choose-the-Translation-Reading-Frames)
  selects the frames shown. [Benchling translations](https://help.benchling.com/hc/en-us/articles/39768268305805-How-to-characterize-sequences-with-annotations-and-translations)
  integrates translations with sequence annotations and genetic-code choice.
  Compare their inline layouts rather than opening a separate protein window
  for this use case. Existing rendering has not been browser-reviewed in this batch.

## Architecture and ownership

- MIT-licensed Rust workspace; independently authored cloning algorithms and GUI.
  Narrow format-only research may inspect third-party parsers to understand an
  external format. External libraries require suitable licensing and validation.
- Leptos/WASM owns rendering, editing and lightweight browsing calculations.
  Native Rust owns file parsing, scientific jobs, exports and durable storage.
  Simple Tm calculations need not move merely because they run in WASM.
- Server mode uses the shared SQLite library through same-origin binary APIs.
  Tauri owns an offline local repository and explicit pull/push to chosen remotes.
  No mandatory project hierarchy or external database daemon is required.
- A single typed DesignPlan represents the actual workflow. The optional builder
  declares intended components/order/preparations and regenerates a consistent
  plan. Manual/AI authoring can use the plan directly. Fresh deterministic replay
  checks products against the independent target; LLM output never verifies itself.
- Keep intended paths and alternative products, including orientations in blunt,
  TA and relevant restriction cloning. Do not rank outcomes with invented
  probabilities. PCR can add literal bases, substitutions and indels through primers.
- One set of typed method-specific lab recipes drives the protocol viewer and
  HTML/PDF exports. Global reagent defaults are convenient; operation-specific
  roles must retain exact source/operand identity across stages.
- Binary transport uses bounded current-format messages. Unsupported internal
  versions are rejected explicitly. Remove superseded code and direct callers;
  never add internal compatibility adapters, fallback decoders or migrations.

## GUI direction

Use one document-tab list for sequences and cloning workflows. Keep common
cloning methods in the same workspace with method-specific disclosure rather
than separate wizards or a large fixed cockpit. Right-click actions concern the
current selection; detailed settings can open the corresponding panel.

Sequence and Map toggle independently, with at least one visible. Circular maps
support rotation and curved labels; precise selection/editing belongs in the
sequence view. Component and result maps share an optional relative scale, on by
default. Keep menus mutually coherent and right-hand tool groups foldable.

The builder updates the protocol automatically when settings permit; no Create/
Analyze button is required to maintain consistent state. Save a product as a
separate document. Preserve user-authored primer names and full oligos; derive
binding domains/conditions for metrics rather than requiring users to maintain
an arbitrary annealing/tail boundary. Put metrics under the relevant primer.

The Collagene account menu/settings and document-action placement changes are in
the current batch above. The [cloning workspace design](design/CLONING_WORKSPACE_REDESIGN.md)
remains interaction context, not a second implementation queue. Benchling and
Geneious public UI documentation/screenshots may inform interactions; do not copy
their code or import their project hierarchy.

## Feature inventory and delivery priorities

The complete retained capability matrix, including feature IDs F01–F41, is in
[PRODUCT_SCOPE.md](PRODUCT_SCOPE.md). It is a scope reference, not a second plan.
Current delivered behaviour and validation are in [IMPLEMENTATION_STATUS.md](IMPLEMENTATION_STATUS.md).
Actual file dialects and loss boundaries are in [FORMAT_DELIVERY_MATRIX.md](FORMAT_DELIVERY_MATRIX.md).

Cloning remains the primary product: viewer/editing, restriction/digest, PCR,
Gibson/HiFi/In-Fusion, ligation/end repair, Golden Gate, Gateway/TOPO, reusable
intermediates, protocol output, source import and shared/offline libraries.
Supporting protein/RNA, QC, sequence comparison and specialized design features
reuse existing owners; their presence does not justify separate overlapping UIs.
All NEB restriction identities, methylation sensitivity and supported reaction
conditions remain catalogue goals. Counts alone do not prove complete coverage.

## Scope constraints

Support Windows, macOS and Linux, through browser and Tauri. Scientific processing
uses embedded Rust/libraries, never external executables, sidecars or shell tools.
Primers, DNA/protein design and protocols do not imply ELN or stock tracking.

Excluded: ELN, inventory/freezers, sample management, barcodes/reagent stocks,
instrument/automation interfaces, workflow scheduling and organizational
reporting. The new administrator storage/count view is operational application
administration, not an organizational reporting product. Biosecurity/controlled-
sequence screening is also excluded by the user's earlier decision.

Deferred: mobile design/acceptance until desktop review; OpenGel formats and
predicted-versus-observed integration; literal Primer3 translation/bindings and
MAFFT/MUSCLE/Clustal-style external alignment engines. Existing independent
primer analysis and bounded alignment algorithms remain product functionality.
Further BAM/BAI/indexed high-throughput work waits until the rest of the product.

Production login rate limiting and fair admission remain explicitly excluded
from this batch. Development/preview authentication on this workstation stays
disabled until the user asks otherwise; product server defaults require login.

## Implementation and verification

Follow [AGENTS.md](../AGENTS.md): cohesive ownership, no compatibility scaffolding,
max 20 direct Rust files per directory and max 5,000 formatted lines per file,
with an ownership review at 3,000. Shared concepts belong in cohesive subdomains,
not numbered files, statement stacking or include fragments.

Parallel workers contribute to one integration batch. Finish coherent schema,
core, transport, UI and fixture edits before compiling. Format only changed
relevant Rust files once per batch; run the layout inventory. Reuse shared Cargo
cache `/big/temp/collagene2-lean-target` and temporary root
`/big/temp/collagene2-tmp`. Focused native/WASM checks run in the background.
Do not repeat unchanged passing cases without a specific failure or new change.

No browser/CDP/screenshots/application HTTP until in-scope source is complete.
The user's final product inspection remains primary GUI acceptance. Deterministic
scientific correctness, data integrity, current-format validation and resource
bounds remain meaningful acceptance checks; avoid implementation-mirroring tests.

## Deployment and release

The user-facing server URL uses standard HTTPS port 443, with a private localhost
backend behind the institution's TLS proxy. [Lab server setup](LAB_SERVER_SETUP.md)
is the operator manual; [SERVER_LIBRARY.md](SERVER_LIBRARY.md) holds API/config
reference. Server users build from source. Desktop downloads are clickable Tauri
apps with icons and embedded interface/engine.

Tag releases reuse successful exact-source Check/Desktop build artifacts and
verify source manifests, GUI packaging and checksums before publishing. Unsigned
packages are documented as such; signing/notarization is not silently claimed.
Source/build failures must be fixed, not hidden by weaker checks. Keep databases
and private settings separate from replaceable frontend/binary assets.

## Current evidence

- [Current integration record](audits/institutional-viewer-integration.json): focused
  native checks, matching frontend staging, requested screenshot scenarios and
  provider/acceptance limits. CI checks the final source commit separately.

- [5 December technical-debt findings](audits/technical-debt-2026-12-05.md): accepted
  findings and implemented corrections; scoped integration is recorded alongside it.
- [4 December fixes](audits/audit-fixes-current-integration.json): prior delivered
  batch, historical validation only.
- [Implementation status](IMPLEMENTATION_STATUS.md), [format matrix](FORMAT_DELIVERY_MATRIX.md)
  and domain documents contain current contracts; dated audit files are evidence,
  not extra execution plans. Git history retains removed chronological plan text.
