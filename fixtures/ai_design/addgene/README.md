# Real-plasmid AI design cases

Ten questions in `cases.json` exercise inspection, simple edits, two-to-four-vector assembly, mixed restriction/PCR preparation, and necessary clarification. Six have independently assembled expected reference sequences in `expected_targets.fasta`. The questions and review criteria are separate fields: give the model the question and its allowed source documents, **not** the answer criteria or expected targets.

| Addgene ID | Catalog name | Length | Useful properties |
|---|---|---:|---|
| [50005](https://www.addgene.org/50005/) | pUC19 | 2,686 bp | Across-origin bacterial origin, MCS, AmpR |
| [54767](https://www.addgene.org/54767/) | mEGFP-N1 | 4,733 bp | CMV, mEGFP with stop, duplicate NeoR/KanR annotations |
| [54563](https://www.addgene.org/54563/) | mCherry2-C1 | 4,722 bp | mCherry2 CDS without stop, MCS downstream, SV40 poly(A) |
| [67302](https://www.addgene.org/67302/) | pcDNA3.1_Lifeact-mCherry | 6,143 bp | Lifeact–linker–mCherry fusion, two Kozak annotations |

## Provenance

These are public archived Addgene-derived GenBank records from [OpenPlasmid](https://huggingface.co/datasets/wconnell/openplasmid), archive revision `cbf7784b8b0aee5228a0d6a1981c165c0b60e6b1`. The GenBank headers identify August 2024 exports. Current Addgene downloads required authentication and returned HTTP 403 here; no credential bypass was attempted. These fixtures **do not establish current Addgene sequence verification**.

`provenance.json` records exact source URLs, archive row indices, retrieval time, original file SHA-256, depositors and publication attribution. Original GenBank bytes, annotations and citations are retained. The repository's MIT license describes Collagene's code; it does not replace third-party attribution or establish a license for the source archive or deposited biological materials.

## Native import

From the repository root, choose a new output directory:

```sh
cargo run -p collagene-core --example import_ai_design_fixtures -- /path/to/new/output-directory
```

This produces four native `.cg2` documents plus `sources.json` with exact document revisions, feature indices, spans and import warnings. Catalog names become display names; original GenBank records remain attached unchanged. It does not insert examples into the shared lab database. Open the resulting documents using the normal importer.

Focused integration tests are in `crates/core/tests/assembly/intent/ai_design_cases.rs`. They import all four records, round-trip native documents, compare six independent reference targets, and check the frame/origin/stop/ambiguity facts used in the rubric. Expected FASTA bases were assembled separately from raw ORIGIN sequences using the declared source intervals; native target building does not generate its own answer key during tests.

These are reference-target checks, not verified cloning reactions or a completed Qwen benchmark. Candidate primers, physical ends and generated reaction plans still need the existing native compiler and verifier. See `docs/design/QWEN_CLONING_PLANNING.md` for the resulting tool design.
