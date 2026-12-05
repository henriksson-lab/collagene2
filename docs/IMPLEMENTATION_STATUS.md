# Collagene 2 implementation status

## 0.0.4 integration batch

The accepted 5 December TODOs are implemented. Local integration passes 310 focused
native cases; the WASM check and frontend build passed CI. The matching preview
runs on port 8082 with authentication disabled and the existing database preserved.
Both requested screenshots use actual synthetic example workflows: a three-fragment
Gibson assembly and a virtual digest beside a commercial DNA ladder. The Gibson
scenario survives reload without calculation errors or dropped IndexedDB callbacks.
Full native/platform/desktop results are recorded by GitHub Actions for each code
commit; user review remains the primary product acceptance.

The batch covers D1–D13, dedicated configuration/users/access/usage navigation,
local credentials, OIDC, a bounded SAML profile, LDAPS/Active Directory, verified
account linking and SSO-only policy/recovery. The practical
[server guide](LAB_SERVER_SETUP.md) uses public HTTPS port 443 and a private backend.
Real institutional provider acceptance has not been performed.

Virtual gels offer four sourced NEB/GeneRuler ladders, relative migration,
reference bands and fragment tables. Selected DNA translates inline using
selection-relative strand/frame and genetic-code controls, with bounded viewport
work. Pending builder-only drafts can autosave without weakening correspondence
checks on nonempty routes; persistence callback ownership handles cancellation.

Current formats are workflow13/session8/worker171, candidate48/plan46/science54,
account-wire2, private publication-service4, desktop-sync6 and repository
checkpoint2. Library2/sync2/desktop6 are unchanged. Superseded internal formats
are rejected without adapters or migrations. Layout checks pass with 1,936 Rust
files in 357 directories and zero violations/warnings.

[Integration record](audits/institutional-viewer-integration.json) retains scoped
checks and limitations. Production login rate limiting/fair admission remains
excluded. General browser QA was not expanded; the requested screenshots and
specific autosave regression were exercised.

## Previous audit-fix delivery (4 December)

The 4 December audit fixes pass native compilation and 190 focused cases.
The matching frontend passes compilation and static staging and is deployed on
port 8082. Scoped asset/account HTTP checks pass; no browser checks were run.
Production login rate limiting/fair admission is excluded.
That delivery used workflow12/session7/worker170, library2/sync2/desktop6,
publication-service3; plan45/candidate47/science53 are unchanged. The source layout
gate passes with 1,927 Rust files in 355 directories and no violations/warnings.

The batch covers reliable collection, preserved editor drafts and active-only
analysis; coherent laboratory numbering/roles and common kit recipes; current
workflow AI actions/schema discovery; shared primer chemistry; measured SnapGene
compact/RNA and Geneious folder profiles; atomic folder publication and exact-source
privacy checks. [Current integration evidence](audits/audit-fixes-current-integration.json) records
scoped checks; graphical acceptance remains with the user.


The Workflow builder supports PCR + HiFi/Gibson/In-Fusion, restriction/ligation,
Golden Gate, Gateway BP/LR, TA/blunt cloning and TOPO. Oligo annealing remains a
native protocol operation; PCR mutagenesis starts from sequence editing. Compatible methods accept mixed PCR, actual restriction fragments, supplied
linear DNA and designed synthetic substrates. Full primer sequences and junction settings
remain part of the enabled builder declaration; native algorithms check its
single typed workflow against the independently intended construct.

Full oligos use native template-derived Tm and compact per-primer metrics;
authored names survive regeneration. TOPO preparation updates automatically from
a vector-type choice and native primer inference. Sequence-first PCR mutagenesis
publishes linked primers and a workflow, with mismatches and indels rendered in
sequence/map tracks.

DNA documents can be sent from the left-hand list by right-click or dragged into
the active Workflow builder. Sources retain their exact sequence and annotations.
PCR cleanup offers purification, gel purification and compatible DpnI treatment.
Protocols identify the PCR band to recover; digest tables list expected fragment
sizes and mark the selected product, including equal-size ambiguity.

Workflow-wide reagent comboboxes select PCR polymerase and the free digest,
ligation, kinase and phosphatase reagents used by the plan. Choices include NEB,
Thermo Fisher, Phusion and KAPA products. Native recipes drive both practical
HTML and PDF output, with reaction mixes, cycling, incubation and cleanup.
Generated primer names fit 25 characters; the editable full oligo highlights its
native-derived template-binding region. Method controls sit beside product actions.
Twenty common Thermo Fisher FastDigest formulations join the shared catalog.

That delivery passed 190 focused native cases in 38 groups, retaining
unchanged passing evidence and rerunning corrected failures. All prior cases in
the reorganized format and comparison harnesses remain discoverable.
Formatting and layout checks pass with 1,927 Rust
files in 355 directories and no violations or size warnings. That workflow12/session7/worker170 delivery rejected superseded internal formats directly.
The current native batch adds method-specific common kit recipes and explicit
admitted fragment-count bounds; unusual unsupported processing remains explicit.
Stock-dependent DNA volumes remain variable. PCR annealing temperatures update
from the template-binding domains, with per-pair overrides and optional NEB
calculator links. The Q5/classic Phusion values are independent starting estimates.
PCR programs use one table; simple incubations are numbered steps. Headings identify
the DNA target, and repeated
captures of the same starting DNA appear once without a size label.

Workflow documents share sequence tabs, autosave and library folders. They retain
selected source history, preserve dirty local branches during synchronization and
use the same native engine offline in Tauri. Native publication creates annotated
sequence documents with material/provenance status that can be reused in later
workflows. Typed intermediate dependencies and temporary later-stage builders
support multi-stage designs without a second saved plan. Direct authoring remains
available. Current workflow tabs now have guarded WebMCP access and saved workspace
workflows have native MCP actions. A full graph editor remains deferred.

Workflow documents now use one continuous workspace: shared component preparations
and maps, one inspector and one construct preview. Sufficient wizard settings
automatically generate the protocol alongside the builder; editing settings
replaces it without a separate creation or regeneration action. Saving a product
creates an independent sequence document. The intended construct map stays stable
while native analysis completes. Primer analysis updates automatically and discards
results from superseded settings or sessions.
Automatic 5′/3′ restriction-site selectors replace the workflow search table.
Selections identify actual cuts and resolve into native digest fragments. Pending
or invalid choices cannot publish the previous result. Routine phosphorylation is
generated natively; unresolved digests contain no arbitrary enzyme choice.
The development preview is http://beagle.henlab.org:8082/. Updates pair the native
server with its matching immutable frontend bundle and preserve the lab database
and restricted folders. Graphical acceptance remains with the user. Server
startup uses `serve --config server.json`; development authentication stays
disabled through its separate command-line flag. Earlier broad CI and deployment
evidence is retained in the integration record below.

The protocol viewer and native HTML/PDF exports retain intended paths and supported
alternatives. Source or setting changes invalidate current results; reopening saved
results never establishes fresh verification. Browser HTML previews are sandboxed.
In-Fusion retains its downstream rescue step; Golden Gate builder generation
currently targets circular constructs.

Scientific generation, parsing and export run in the native HTTP/Tauri host.
The browser keeps rendering, editing, compact catalog metadata and lightweight
receipt checks. Current internal versions are workflow 12, workflow session 7, worker 170,
candidate 47, plan 45 and science 53; unsupported internal versions are rejected directly.

The earlier workflow priorities 1–6 batch established the underlying features.
Its validation included native/server/offline-host compilation, a WASM check,
133 distinct focused cases, static staging/payload gates and scoped HTTP asset
delivery checks. Current shared-workspace validation is recorded above. [Current integration record](audits/workflow-documents-current.md).
The user's inspection remains primary graphical acceptance. Earlier common-method
and account checks are recorded in their respective audit documents.

Catalog startup is fixed for alternate listener hostnames. Public catalog downloads
have the same reachability as GUI assets; authenticated lab APIs retain their
canonical-origin checks.

The current account batch replaces flat member-key configuration with persistent
username/password accounts, private browser-session cookies, a Users control panel
and registered-identity OIDC. The operator can explicitly disable authentication
for development; this workstation's previews must remain in that mode until the
user asks otherwise. The existing lab database remains connected in both modes.
Password and SSO login use one account authority. Native/MCP clients use per-account
API keys. Independent reviews, native/WASM compilation,59 focused native cases,
layout/staging and an isolated browser account/protocol check pass. The matching
build is deployed at http://beagle.henlab.org:8082 with authentication disabled, confirmed by
its public configuration. No live institutional identity provider is configured;
SSO links and native verification are ready for operator setup.
[Account design](design/ACCOUNT_AUTHENTICATION.md) · [Integration record](audits/accounts-current.md).

The [project plan](PROJECT_PLAN.md) records current scope and remaining work.

Application/scientific code is independently implemented and MIT licensed. Runtime
scientific operations use Rust libraries, without external scientific programs.

## Earlier next-phase checkpoint

Current source adds backend-only downloads, typed import/design controls,
clearer enzyme selection, reviewed multi-file migration, selected Geneious and
Benchling sequence profiles, mixed-ion primer conditions, constrained positional
primer design, and bounded hairpin/dimer energies shared by single and pool
analysis. Benchling account connections are member/session bound and temporary.

The expanded catalogue is sealed at schema7/edition2026-12-04.1:
250 enzyme identities,287 formulations and289 sources. One canonical cut model
represents paired breaks, multiple breaks and single-strand nicks; unsupported
mechanisms remain explicit. All60 assembly definitions use the current edition.
Applied simultaneous/sequential digestion and its UI/MCP callers use the existing
verified plan executor and retain the whole fragment pool. Annotation/inspector
sections and all four secondary tool-menu groups are foldable.

The integrated batch passes the focused18-package native build, WASM web-bin
check,841 distinct selected cases and the actual255-tool memory-only MCP stdio
check. Unchanged passing results are reused; corrected affected cases supersede
earlier failures. This is scoped evidence, not whole-workspace or installed-platform
acceptance. [Stable integration record](audits/next-phase-stable-integration.json).

Checkpoint versions: worker159, candidate46/workspace plan44, assembly draft35,
science50, material derivation8 (record/capsule7), MCP255 tools. Structure energies
currently apply only to the explicit37°C/1MNaCl reference profile. Broader native
format dialects and unsupported restriction mechanisms remain queued. Broad GUI
cleanup and the unified cloning-workspace redesign are deferred by the user.
The frontend build and static staging pass;8082 now serves08c94bf through the
native server with a separate restricted storage root. Startup and listening-socket
metadata are verified; no browser or application HTTP checks were run. That previous
stabilization goal completed under the user's clarified scope. Graphical acceptance remains
with the user.

## Earlier published checkpoint

| Item | Current version |
| --- | --- |
| Worker protocol | 156 |
| Candidate / workspace plan | 43 / 41 |
| Active assembly draft / combinatorial design | 32 / 9 |
| Scientific engine | science-47 |
| Physical recombination model / engine | lambda-int-completed-exchange-1 / physical-recombination-1 |
| Native MCP tools | 251 |

The published `d47a743` source checkpoint passes native/WASM compilation and the
connected **321-unique-case** focused batch (204 unchanged exact-binary results
reused, 117 executed), plus the actual **251-tool memory-only MCP stdio check**.
[Connected evidence](audits/connected-workflows-current-integration.json).
Earlier evidence remains scoped to its checkpoint; overlapping counts are not
added as full coverage. No graphical or installed-platform acceptance is claimed.

The current cloning integration includes live-plan Golden Gate inspection and
keyed selection, connected stage editing, joint junction placement review, saved
TOPO-component reuse through derived material, contextual YTK/EMMA/SEVA reviews,
and per-stage alternatives in HTML/PDF. Typed SBOL source-library, selected-tuple
and explicitly declared Implementation/provenance export uses existing export
actions. These are scoped sequence/material models, not universal toolkit or
experimental compliance.

Current source includes degenerate-codon coverage and sequence-design oligo
exports, with exact finite counts, explicit pool overlaps and an independent
coding/oligo window. The current oligo table is version2 with a required purpose:
Primer or SequenceDesign. Mixture designs do not acquire PCR annealing authority.
All ten native codon cases, both SDK cases, both UI model cases and the selected
oligo-table/current workspace callers pass. Evidence is retained under
`/big/temp/collagene2-source-recovery/codon-test-results.json`.

VCF collection-aware guide assessment and prime-guide/multiplex-array authoring
are integrated through native, binary, web, MCP and export owners. Selected antibody
CDR/supported-interval exports add source-bound TSV, protein FASTA and colored HTML
for proteins and focused alignment rows, with passing source/gap-map fixtures.
[Current handoff](SESSION_HANDOFF.md).

The restriction catalogue edition2026-11-29.3 has41 enzyme identities and47
source-specific formulations, with explicit archived KpnI documentation. This
is a subset; all current NEB products are required in the next phase. All60 installed assembly profiles have coherent current pins.
The exact mouse C57BL/6J lambda scope adds3 V and6 admitted J references, retains
one omitted provider record and distinguishes actual10/11-residue FR4 alternatives.
It supports IMGT numbering/regions only and is separate from C57BL/6 heavy scope.

Martin numbering and independent AbM regions, exact corpus/locus selection,
human/mouse four-locus TCR references and rhesus lambda are now checked source.
Named mouse8A/84A positions and actual J129 extents survive source-bound analysis;
taxonomy/cohort is separate metadata. Alignment rows retain independent settings,
candidates and global/per-row visibility, with atomic multi-row TSV/FASTA/HTML
exports. AHo, accepted additional species, genuine linked nucleotide details
and the additional18 restriction formulations are implemented in the connected
checkpoint, within their explicitly admitted scientific profiles.

Cloning methods, supported external format profiles and platforms are summarized
in the [README](../README.md). Current workflows include target verification,
intended and alternative products, PCR-added bases and internal edits, reusable
materials, saved native history, HTML/PDF protocols, shared plasmid folders and
offline desktop storage/sync. Their detailed contracts are linked from the plan.

The implemented image workflow provides **File → Images…**, bounded JPEG/PNG/TIFF/BigTIFF
original retention, private worker previews, historical document associations,
native workspace save/load and MCP attach/list/export. Images remain documentary
attachments and leave sequence, features, material origins and scientific verdicts
unchanged. Archive encoding is checked before UI attachment installation, with a
fresh workspace/document/lifetime check afterward. Standalone sequence exports
omit workspace attachments. [Image workflow](IMAGE_EVIDENCE_WEB.md).

The pinned MG1655 host-preference catalogue is integrated with exclusive uniform,
explicit or reference-host selection, retained count/weight provenance and web/MCP
controls. Fresh Rust derivation matches an independent source tally of all 192
count values. Native/WASM checks and **61 focused cases pass**. Observed codon
preferences do not predict expression. [Host integration evidence](audits/codon-host-current-integration.json).

The user confirmed antibody capabilities remain in scope where supported by
Benchling and Geneious. Existing conditional human-reference tracks do not imply
broader scheme/species/chain coverage; additional supported scope remains in the
feature queue.

The restriction-condition batch adds explicit formulations, contextual unit-assay
assessment/common-condition suggestions, guarded digest controls and paired
historical setup evidence. Catalogue schema 2 fixes typed Postcard admission;
named digest setups use version 3. Native/WASM checks and **103 focused cases
pass**. This does not establish cleavage, kinetics, star risk or experimental
success. Broader condition coverage and full cloning-step protocol integration
remain. [Integration evidence](audits/restriction-conditions-current-integration.json).

The F36–F38 batch adds source-bound structural QC, the scoped RFC10 part-format
profile and collection-wide scored oligo footprints through the worker, Analyze
panels and immutable-document MCP tools. Final native/WASM checks and all 50
focused cases pass, including the budget-admission correction. [Integration
evidence](audits/design-checks-current-integration.json).
These are partial implementations: broader QC predicates, other assembly profiles,
wizard/protocol integration and an applicable mismatch thermodynamic model remain.
[Controls and supported scope](DESIGN_CHECKS.md).

The next connected source batch retains explicit reaction choices through cloning
preparations, current verification, native material ancestry and HTML/PDF protocols.
It adds declared element-chain geometry and literal reference-copy requirements,
with shared bounded searches and indeterminate uncertainty. The assembly-standard
catalogue now includes the scoped RFC1000 Level-0 documented-body profile. Final
native/WASM compilation and all 86 focused cases pass. [Integration evidence](audits/reaction-elements-current-integration.json) · [Reaction choices](CLONING_REACTION_CONDITIONS.md).

The saved-product/physical-exchange batch adds guarded continuation from actual
retained products, conditional physical BP/LR and selected MultiSite execution,
reciprocal products, inherited strand/modification evidence and MCP discovery.
Native and WASM compilation, **107 focused cases** and the default **236-tool MCP
stdio check pass**. Activity remains an explicit hypothesis; no experimental
success or isolation is inferred. [Current integration evidence](audits/physical-exchange-current-integration.json).
The following ancestry/YTK batch adds the compact selected-product route at saved
source and run-product controls, exact source occurrence identity, explicit capped
frontiers and read-only MCP inspection. Its named YTK BsaI interface profile covers
16 classes and 15 paths. Native/WASM compilation, **60 focused cases** and the
actual default **237-tool MCP stdio** check pass. [Integration evidence](audits/assembly-route-current-integration.json).
The current source extends that checkpoint with joint live-plan optimization and
source-backed reserved-site/vector-context rules. Their verification is tracked
above. Broader biological or complete-toolkit compliance is not established by
those structural profiles.

## Verification and CI

An earlier connected batch passed native and web/worker WASM checks and **302 unique
focused cases**, including the four oversized-source cases found by the preceding
scientific CI, image codec/admission/orientation, native archive/transport, actual
in-memory MCP and UI state models. All 1,449 prior names in the 19 compared harnesses
remain; expanded selected discovery has 1,484 cases in 21 harnesses. Discovery is
not execution. [Current evidence](audits/image-evidence-current-integration.json).

The preceding PNG/catalogue/hosted-MCP/security batch passed 490 focused cases;
its [evidence](audits/features-security-current-integration.json) retains that
scope. Counts from different batches overlap and must not be added together.
All 27 extant NCBI genetic codes are implemented, with explicit context-dependent
stop uncertainty. Exact search/PCR has bounded work; model/plan/archive admission
precedes amplified construction; hosted MCP pins member/lab/workspace lifecycles.
[Security findings](DELIVERY_AUDIT.md#security-findings).

At `2bfcc6e`, desktop CI produced the **Windows portable executable, macOS
installer/app and Linux Debian package**, including packaged-executable stdio MCP
smoke checks. These are unsigned development artifacts, not installation or GUI
acceptance. [Package evidence](audits/desktop-packages-current.json) ·
[Package instructions](DESKTOP_PACKAGING.md).

The resource-error and captured-byte fixes pass scientific CI on all three native
platforms plus web at `9d3c76e`; desktop packages also succeed there. At the host
checkpoint `476127e`, scientific cases and web/package jobs pass, while the final
MCP smoke step still used the removed codon field. Its caller now uses current
Explicit preferences, and its catalogue assertion uses schema-2 evidence. Full
local application/HTTP smoke remains deferred. The corrected caller and catalogue
assertion pass CI at `095fe39`. The first connected F36–F38 paths also pass all
native platforms and web at `2bfcc6e`; current reaction-retention/QC-element/RFC1000
source is outside that CI evidence until publication.
[Cross-platform evidence](audits/cross-platform-fixture-fix-current.json).

No browser, CDP, screenshot, application HTTP or live-provider acceptance was run
in these batches. Such checks remain deferred until in-scope code is complete.

## Public preview

The last recorded preview for port **8082** was CI frontend `48a82bc` (worker121),
served without an application filesystem API. Its current deployment has not been
rechecked during this implementation batch. Do not infer current source or product
acceptance from that historical preview record.

## Remaining feature work

The [4 December current audit queue](PROJECT_PLAN.md#current-audit-queue-4-december-2026)
is authoritative. The [source review](audits/feature-debt-current.md) separates
confirmed defects, incomplete connected features and intentional deferrals.

- First: reliable rapid component capture, correct laboratory stage numbering and
  backbone roles, and complete common kit recipes. Production sign-in admission
  needs hardening before authenticated deployment.
- Next: connect current Workflow tabs to AI tools and existing primer chemistry;
  avoid hidden-editor analysis and whole-session work during ordinary edits.
- In parallel: measured external-format profiles and folder/dependency migration.
- With relevant edits: remove standalone oligo annealing from the wizard and move
  repeated source-capture invariants out of App. Group cohesive test domains before
  adding siblings to the two directories already at 20 direct Rust files.

The current layout gate covers 1,917 Rust files in 353 directories, with zero
violations and zero 3,000-line warnings. App is the largest owner at 2,891 lines.
No runtime code, compiler/browser checks or deployments changed in this audit.

ELN/inventory/freezers/stocks/barcodes, instrument/automation interfaces,
scheduling/reporting, OpenGel comparison/formats, external Primer3/MSA engine
ports and mobile expansion retain their exclusions or deferrals. Further BAM/BAI
work remains behind cloning features. Broader acceptance is not an invitation to
reopen those exclusions or repeat unchanged passing checks.
