# Current implementation handoff — 29 November 2026

The full PROJECT_PLAN goal remains incomplete. The last pushed base is
`d2a74e368ddab25aae67ced648d22339ff1ab47d`; inspect Git HEAD for the newer reference
checkpoint prepared here. Its CI Check46261566549 and Desktop46261566579 are still
running; web passed when last read. Existing gh authentication works only with
network escalation; SSH lacks a usable key. Authorized HTTPS publication works via
`git -c credential.helper= -c 'credential.helper=!gh auth git-credential' push https://github.com/henriksson-lab/collagene2.git main`.

## Current checked source

Worker155; reference corpus5/mapping7/candidates7/tracks9/alignment8/windows2;
247 MCP tools. Other cloning versions remain candidate43/plan41/science47/draft32/
design9/profile4/table2/template2. Catalogue remains2026-11-29.2,41identities and
29formulations;60 assembly profiles have coherent pins.

Martin/AbM, exact corpus/locus selection, named mouse8A/84A and J129 positions,
human/mouse four-locus TCR and rhesus lambda are integrated. Source scope and
functionality labels remain distinct. Simultaneous alignment-row tracks retain
independent settings/candidates, global/per-row visibility and exact gap maps;
visible rows export atomically as TSV, FASTA or HTML. Limits32rows/128,000 track
residues/8MiB exports. All earlier connected cloning, codon, VCF, prime/array and
protocol features remain implemented; do not reapply their old patches.

Native/WASM compilation,124 unique focused cases and actual247-tool memory-only
stdio pass. See [current audit](audits/reference-tracks-current-integration.json).
Layout1698Rustfiles/307directories:0violations0warnings. No browser/CDP/screenshot/
application HTTP/provider/installed-platform acceptance was run. Those checks
remain deferred until source completion; user's final product review is primary.

Current durable receipts: `/big/temp/collagene2-source-recovery/reference-tracks-*`.
Build helper `build_reference_tracks.py` preserves the coherent14-package/native
and web-WASM selection, offline/locked/j2, existing shared cache and TMPDIR.
Native attempts1/2 fixed curation constructor/typed Position callers; attempt3
compiled successfully. Final native build after raw-source repair passed4.5s;
WASM passed186.1s before test-only/maintainer corrections. No runtime WASM source
changed after its pass. Source JSON from a malformed no-newline patch had a diff
header appended; restore is exact1723482B/SHA25699ddd02166818417790c3ab6d7162dc64af0b0643ac89df0f1f00e06e15e97e5.
Final tests retain106 unchanged exact-binary passes plus18 current harness cases,
124passed0failed. All compiler/test/stdio sessions are terminal. Do not restart
unchanged checks or sum overlapping earlier evidence.

## Next source-only batch

- Security worker: primary AHo native owner and full-source structural-anchor
  fixtures, scratch `/big/temp/collagene2-aho-patch`; not frozen at last update.
  Exact curated structural/class internal31 facts; no new manual-anchor Selection
  input or global IMGT offset conversion. Image's frozen AHo consumers and SDK
  deltas are `/big/temp/collagene2-aho-consumers-patch` and
  `/big/temp/collagene2-aho-sdk-connected-patch`; apply only after native.
- Image worker: exact rat/rabbit/pig lambda and one shared current IMGT maintainer
  owner replacing `build_tcr_references.py` with `build_imgt_references.py` directly.
  No wrapper/alias. Raw missing metadata/range disagreements remain explicit;
  genomic mapping is not invented. Further accepted species/chains remain open.
- Hosted worker: genuine linked nucleotide CDR/region detail, based on retained
  translation ancestry and exact native translation replay/current protein match.
  Owns shared native translation_link + narrow antibody_export/UI integration.
  No coordinates inferred from protein-only imports or metadata alone.
- Its frozen18-formulation package is
  `/big/temp/collagene2-source-recovery/restriction-formulations-18/changes.patch`,
  SHA71decef0f16cbbd60f0e127ff60e0aaf2e2c8018e09b199fe36f233601bf4814.
  Edition2026-11-29.3/schema5,47formulations/376facts/61sources; all41 identities
  covered,60 standards/1357 Installedrefs coherently repinned.69paths,5newtests.
  Private applied reconstruction matches all69 after-byte hashes; no builds/tests.

Workers use scratch only; root composes coherent batches, assigns current wire
version and owns builds. Validate after-byte hashes as well as patch applicability,
particularly for exact raw files without final newline. MIT code; source-specific
CC0/CC-BY attribution retained. Current IMGT terms explicitly license data/metadata
CC-BY4; older academic-only README conflict and newer grant reliance are recorded.

Never read/hash/edit/stage `docs/GATEWAY_STRAND_GEOMETRY.md`; exclude BEFORE content
reads. Preserve preview assets, runtime databases/credentials and ports8083/8084/
8791. Do not deploy8082 or run application/browser checks yet. Use
CARGO_TARGET_DIR=/big/temp/collagene2-lean-target and TMPDIR=/big/temp/collagene2-tmp;
no new cache/release verification. Relevant Rust formatting only, then official
layout gate. No compatibility scaffolding; keep all scope exclusions/deferrals.
