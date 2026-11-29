# Current implementation handoff —29November2026

The user clarified current goal acceptance: finish this integrated batch to a
stable state, prioritize the foldable right-hand menu, then close this goal.
Further GUI cleanup and the broader redesign are deferred. Remaining scientific
and external-format scope stays in PROJECT_PLAN for future work; closing this
batch does not claim every future feature is delivered. All cloning workflows
must later share one GUI; an inspectable workflow graph is a candidate.

HEAD is d47a743d407849e3b08d7de12a35fbffaca89e2e; current next-phase edits are
uncommitted. Preview8082 remains that checkpoint. No browser/application checks.

## Current source

- Backend-only provider downloads; no browser provider-fetch/CORS fallback.
  Shared enzyme picker, clearer digest controls, typed analysis controls and
  removal of ordinary JSON/debug/manual-AI exports. Saved-result copy shortened.
- Native primer constrained-position/region/junction/forced-primer design under
  `pcr::primers::design`; synthesis uses the same solver through
  `PrimerSearchSettings`. Original mixed-ion chemistry remains separate from
  explicit37°C/1MNaCl/noMg/pH7 unbranched structure energies. Same canonical
  energy evaluator/budget powers workerjob251/reply237, single-primer/pair GUI,
  optional pool energies and MCP `analyze_oligo_structures` (tool count255).
  Native mode is Hairpin or Dimer; species derives from concrete ordered DNA.
- Bounded BenchlingAPI-v2 DNA/RNA response import, original retention, migration
  profile, original download and actual member/desktop-session connection flow.
  Sourcewire2; no persisted secret, cross-member handle or public credential
  endpoint. Normal offline Cargo resolution updated only local dependency edges
  for model and existing zeroize. Geneious/SnapGene migration source remains.
- Canonical model::restriction mechanisms/cut rosters now integrated across
  core, physical nicks, annotations/search/tracks and fixed-pair consumers.
  No first-pair projection. Nick end groups retained; Unknown staysUnknown.
  Mixed/opposite nick fragmentation remains explicitly unsupported.
- Expanded catalogue sealed with the native example: schema7/.5,
  250 identities/267 formulations/286 sources/8 hosts/1 sequential guidance.
  Content hash e81ffc5c088b61d6f3b24ca4f50e6acc1ae620ff9280d81c7e9d9b643023d874.
  54 citation-only empty setup records correctly becameNone; all their citations
  already remain on the formulation. All60 assembly definitions repinned, including their complete installed-profile
  dependency DAG identities, using the current canonical Definition checksum.
  Standard definition/identity/assessment versions are5. Main
  mechanism package150paths integrated with one clean analysis.rs three-way
  merge preserving Primer PartialEq; do not reapply the old staged package.
- Human HTML/PDF summaries use names/1-based coordinates and typed settings.
  Embedded JSON escapes markup delimiters; no visible debug dumps. Root added
  staged-digest rendering and FASTA output, pending native operation completion.

Global current gates: worker159/candidate46/plan44/draft35/science50;
derivation engine8/attachmentv8/record+capsule7/MDRV lastbyte7. No compatibility
branches for older internal versions.

## Stable integration checks

The integrated source passes the focused 18-package native build (tests and
binaries) and the WASM web-bin check, using the existing shared cache. Driver
36309 completed successfully with zero source drift; later native builds corrected
only test fixtures. Final native driver49149 also completed successfully.

841 distinct selected cases pass after resolving every observed failure. Results
reuse unchanged passing executions and replace affected cases with their corrected
runs; overlapping runs are not added together. The actual memory-only MCP stdio
check passes all255 tools. This is scoped integration evidence, not a claim that
every workspace test, external dialect or installed platform was exercised.
See [stable batch record](audits/next-phase-stable-integration.json).

Two scientific defects found by this batch were fixed: duplicate restriction-site
diagnostics are rejected, and private same-pass nick-only circular projection
preserves native axes and end groups. Decoded fragments cannot authorize new
nicks or shifted source locators. Updated encoding assertions reject superseded
internal versions; no compatibility decoders were added.

Foldable annotation/inspector sections and all four secondary tool-menu groups
are implemented. Controls stay mounted while folded. Broader GUI cleanup, the
shared selection context menu and the unified cloning workspace are deferred.
The final layout audit checks1821 Rust files in341 directories with zero
violations or size warnings. No browser/application checks were run.

The actual frontend delivery build remains with delivery_image_evidence,
exec36111, /big/temp/collagene2-next-phase-public-20261129T211305Z-build.
It uses the same shared cache and frontend profile; do not start a duplicate.

## Delivery before closing

User previously authorized updating8082 at a suitablepoint. It still serves old
d47 Python PID4004493, root /big/temp/collagene2-d47a743-public-dist. Leave8791,
8083/8084 and every old database/credential/asset directory untouched. Delivery
worker is building/staging new frontend; do not restart its live handle.
collagene-server is included in currentnative build and has scoped sourceauth
fixtures. New realbackend preview should use a separate0700private previewroot
with database/mcp-safe +0600memberregistry/key, exact authorizedorigin
http://beagle:8082 and new immutableassets. Do not print/readsecret key contents.
Replace only8082 afterstability; rollback is previous Pythoncommand/root.
No liveprocess/storage/key/service modifications have been performed yet.

## Integrated UI and deferred work

- Annotations now have foldable table, selected details, sequence, qualifiers and
  batch controls; source attribution summary shows selected name/counts. Folding
  retains mounted controls/state. All4 secondary tool-menu groups are foldable
  via native details; no larger shell/navigation redesign was implemented.
- Removed catalogue-data dump entirely. Selected enzyme properties are a compact
  table with actual activity, temperature, methylation and heat facts; unknowns
  and conflicts remain explicit. No separate evidence workflow.
- Removed requested oligo/digest convention/policy paragraphs and completed a
  finite10file copy pass. User subsequently said stop further GUI cleanup.
- MAYBEDESIGN records the broader alternatives, source/task persistence issue,
  one cloning GUI/possible graph direction and shared selection context menu.
  The context menu is PLANNED ONLY: /tmp/collagene2-selection-context-menu/HANDOFF.md.
  Do not begin its10path refactor before this batch is stable/closed.
- MA4 explicit-declaration import is SOURCE-FROZEN OUTSIDE MAIN at
  /tmp/collagene2-next-native-format; patchSHA
  c20663da4abd232038be69a122b834757f87e516cbd1debebc1e086bcde6b53c.
  Do not integrate now. CM5/CX5/PA4/OA4 and larger native dialects stay queued.
- Known safe TypeIIS carryover refusal: BsaI sourceAAAGGTCTCAAAACCCC leaves a
  recognition-bearing free-ended fragment; later carried BsaI can be refused at
  an existing terminal break. Required idempotent-boundary proof is documented
  /tmp/collagene2-staged-digest/HANDOFF.md. Do not fake omission of carried enzyme.
- Fullstate Product.state correction is already MAIN, with actual Duplex/position
  validation+hash equality; callers use state.duplex.top/bottom. Do not reapply
  scratch patches. SourceHost uses canonical current-membership validation;
  no historical fallback was introduced.

Next: collect current diagnostics once; fix concrete failures together. When
native/WASM and focused affected cases pass, record the stable checkpoint and
close this user-scoped goal. Broader features/redesign remain future queue.

## Operating rules

NEVER read, hash, search or stage docs/GATEWAY_STRAND_GEOMETRY.md. Exclude it
before every scan/snapshot. A worker earlier ran one unexcluded docs-wide search;
no protected content was returned or file modified. Root already disclosed that
breach to the user and restricted workers to finite source paths.

Use CARGO_TARGET_DIR=/big/temp/collagene2-lean-target,
TMPDIR=/big/temp/collagene2-tmp,CARGO_INCREMENTAL=0,
CARGO_PROFILE_DEV_DEBUG=0,CARGO_PROFILE_TEST_DEBUG=0.
No new caches, automatic release checks, per-patch builds or interim browser/CDP/
screenshot/applicationHTTP checks. Keep code readable after rustfmt,<=20direct
Rust files/dir,<=5000lines/file, review at3000lines. Fix/delete obsolete code;
no compatibility scaffolding. MIT; embeddedRust/WASM; no external scientific
executables. User authorized parallel workers and pushes after verified coherent
checkpoints. No vendor outreach or external messaging is authorized.
