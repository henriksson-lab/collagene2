# Current implementation handoff —29November2026

The user clarified current goal acceptance: finish this integrated batch to a
stable state, prioritize the foldable right-hand menu, then close this goal.
Further GUI cleanup and the broader redesign are deferred. Remaining scientific
and external-format scope stays in PROJECT_PLAN for future work; closing this
batch does not claim every future feature is delivered. All cloning workflows
must later share one GUI; an inspectable workflow graph is a candidate.

Stable batch08c94bf is committed and pushed to main. Preview8082 now serves this checkpoint through the native server. No browser or
application HTTP checks were performed.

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

## Delivery and goal completion

The actual frontend build36111 and static staging completed successfully.
8082 now serves08c94bf through native collagene-server, PID819102:
http://beagle:8082 . Process metadata confirms the expected listening socket;
no browser or HTTP check was performed. Staging validates references, integrity
and WASM headers:14 files,221487286 bytes. The active worker is
8666ba288910e2ebf068c0e0ec4d571a07bc9162345be25eb179cf9429476cec.

Assets: /big/temp/collagene2-next-phase-public-20261129T211305Z-staged
Manifest: /big/temp/collagene2-next-phase-public-20261129T211305Z-manifest.json
Private operator configuration: /big/temp/collagene2-preview-08c94bf-private
Database and MCP filesystem access use separate subdirectories in that0700 root;
member registry and key are0600, outside static assets. Key contents were never
read or printed. API requests require member credentials. Existing databases,
credentials, ports8083/8084/8791 and old preview assets were left untouched.

The previous Python preview root is retained at
/big/temp/collagene2-d47a743-public-dist for rollback. Its previous command was
python3 -u scripts/serve_preview.py --root /big/temp/collagene2-d47a743-public-dist
--bind 0.0.0.0 --port 8082.

The current goal is complete under the user's clarified stable-batch acceptance.
Broader GUI redesign and remaining scientific/import scope stay in PROJECT_PLAN.
