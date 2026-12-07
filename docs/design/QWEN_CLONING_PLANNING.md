# Focused improvements to cloning advice

Status: implemented and verified with focused native/WASM checks. Small live qualitative trials are recorded in [the harness evaluation](../experiments/SCILIFELAB_TOOL_DISCOVERY.md); broader model reliability is not established.

The observed failure was an unnecessarily complicated deletion strategy. The design keeps the existing model and native scientific owners, with compact source context and one high-level construction tool. Inspection remains available when needed.

## Evidence and limits

The private case is saved at:

`/big/temp/collagene2-ai-evaluations/vector-deletion-2026-12-06/`

It contains the complete supplied UI transcript, its final self-reflection verbatim, provenance/hashes, an expected-result rubric and a fuller analysis. The directory is private and outside Git. The public proposal below uses only coordinates from the repository's synthetic interface demonstration, not user DNA or the full conversation.

The supplied transcript has no provider requests, tool events or submitted document snapshot. It therefore cannot establish which tools were used or precisely what the model received. Its self-reflection is a hypothesis, not a causal explanation supported by a trace.

For the shipped 4,800 bp demonstration, the named promoter spans bases 121–320 and reporter spans 451–1250. Deleting the gap removes bases 321–450: 130 bp, leaving a 4,670 bp circular target and a new junction between source bases 320 and 451. The model's first proposed fragment, 451–4800 followed by 1–320, already described the complete retained vector. Its second fragment duplicated that desired backbone instead of contributing a distinct sequence.

One inverse-PCR amplicon of the retained arc followed by appropriate recircularization is the sensible initial strategy. One-fragment overlap-based recircularization is also acceptable if accurately described. Exact primer sequences, end chemistry and product validation come later when an actual design is requested.

Several claims in the model's retrospective explanation are unsupported or incorrect:

- The joined annotation 4651–4800 plus 1–60 does **not** overlap the promoter beginning at 121, nor the deleted interval. Crossing coordinate zero does not mean crossing the promoter.
- That joined annotation is a `misc_feature`, not the biological replication origin. The demonstration has a separate replication-origin annotation at 3201–3700.
- Outward primer orientation is inverse-PCR method knowledge. It is not extra plasmid information the user must supply.
- Marker identity is unnecessary for this method-level suggestion when that region is retained untouched. The example marker label does not establish a particular antibiotic resistance.

## Current harness

[The compact context builder](../../crates/chat-host/src/document.rs) supplies source aliases, exact revisions, topology, length, coordinate convention, selection and annotation spans/strands. Up to eight explicitly selected sources share one 16 KiB context budget. Each source contributes at most 64 annotation cards; omitted annotations remain available through inspection tools. Original files and arbitrary metadata never enter this context.

[The conversation harness](../../crates/chat-host/src/conversation.rs) starts a fresh native session for each question. Earlier history contains user/assistant text, not earlier native tool results. The basic inspection tools and `plan_construct` are available immediately. Discovery replaces only advanced tools. Rust binds the selected source and routine defaults; model arguments cannot substitute raw document references or native limits.

The budget is eleven working provider requests plus one answer-only finalizer, with a shared 240-second deadline reserving 30 seconds for synthesis. At most 48 tool invocations are admitted, with native/discovery counts recorded separately. Interrupted multi-call batches receive explicit replies for unexecuted calls. Completed evidence survives finalization; unavailable analysis stays unavailable.

The default personal planning instruction favours simple practical designs, avoids unrequested synthesis and asks the assistant to obtain needed sequence context through tools. It is editable per user. Exact provider messages, advertised definitions, native results and errors are retained for diagnosis and evaluation; model self-reflection is not a substitute for these traces.

## Native design owner

[`planning::construct`](../../crates/core/src/planning/construct.rs) resolves a desired product into the existing canonical `Workflow` builder. The intended target is computed before generating preparations. Existing inverse-PCR, overlap preparation, primer-reuse and verification owners implement and assess it. No alternate persisted workflow or scientific algorithm is introduced.

A circular contiguous edit normally uses one inverse-PCR fragment and native recircularization steps. Ordered assemblies use Gibson, HiFi or In-Fusion. Adjacent compatible contributions coalesce, including across a circular seam; explicit preparation constraints prevent inappropriate merging. Digest choices and saved primer indices are optional source-part constraints, with native geometry/binding checks. Stored oligo sequence is required for reuse; a coordinate-only binding annotation is insufficient.

The initial contract admits 1–8 DNA sources, at most 32 contributions and 500,000 total source/target bases. Literal additions contain at most 200 DNA bases. Backbone edits require a circular source; ordered assemblies can be linear or circular. Unclear compound/fuzzy locations, ambiguous feature names, stale revisions and infeasible preparations fail explicitly. This is one conventional candidate, not an all-method optimizer. Unknown methylation or treatment applicability is not invented.

Results distinguish the independently intended target, reconstructed product and fresh native assessment. The full report retains the canonical workflow, preparation choices and applicable alternative products in an artifact. No probability estimates or claims of laboratory success are added. Source plasmids remain unchanged.

For deletions between annotations, `between_features` takes revision-bound
upstream/downstream feature indices. Native code resolves strand and circular
geometry, rejecting overlapping, uncertain or incompatible flanks. The returned
edit reports exact removed/inserted counts, affected features and unassessed
annotations. This avoids delegating boundary arithmetic to the model.

The chat host attaches the current canonical workflow binary to the answer;
the model receives its compact checked summary without artifact IDs for paging
the full workflow. The application imports and saves the attachment through the
existing native workflow loader, keeps the chat visible, and provides **Open
workflow**. Reopening that action reuses the saved entry. Failed saves offer a
retry, and stale source/account/workspace responses cannot import a proposal.
The versioned chat wire rejects older internal versions directly.

## Multi-vector refinement grounded in real plasmids

The fixture suite is [fixtures/ai_design/addgene](../../fixtures/ai_design/addgene/README.md). It contains four public archived Addgene-derived GenBank records, ten questions, evaluator-only review criteria and six independent expected target sequences. Current Addgene downloads required authentication; the archive's 2024 sequence records are not presented as current Addgene-verified downloads. The fixture-collection batch established native source/target checks; qualitative model results are recorded separately from these baselines.

| Case | What it tests | Expected result |
|---|---|---|
| Resistance labels | Annotation versus biological identity | NeoR/KanR locus; an AmpR promoter alone does not establish AmpR |
| Lifeact fusion | Frame, linker, internal stops | 17-residue Lifeact + 7-residue linker + mCherry; one terminal stop |
| Delete Lifeact/linker | Simple edit without redundant fragments | 6,071 bp target; normally one retained inverse-PCR product |
| Replace red with green | Two-vector replacement | 6,152 bp Lifeact-mEGFP reference |
| Specified promoter and cassette donors | Three-vector assembly | 4,188 bp; the intact cassette is one contribution despite many annotations |
| Prefer an intact cassette | Three available vectors, two needed | 4,362 bp; retain contiguous CMV–Lifeact-mCherry region |
| Ignore unused sources | Four available vectors, two needed | Same 6,152 bp reference; no gratuitous donor fragments |
| Four required donors | Repeated use of a donor and explicit constraints | 4,057 bp; four sources contribute five ordered regions |
| Digest backbone + PCR insert | Mixed preparation and saved primers | Resolve actual cut ends, supply the missing mCherry2 stop, check real oligos |
| Ambiguous Kozak | Necessary clarification | Two different loci; avoid duplicating a CDS start when joining a Kozak feature |

### Three different things, kept separate

**Available sources** are the plasmids the user permits the assistant to inspect. **Product contributions** specify the desired final sequence. **Prepared fragments** are what the native planner chooses to make that sequence. Their counts need not match.

A source can contribute several nonadjacent regions. Several adjacent annotations can fit in one donor interval and one PCR product. A circular backbone can appear as two coordinate ranges while still being one physical fragment. An unused fourth vector must not create a fourth PCR. Conversely, an explicit requirement to use a particular donor must not be silently discarded to shorten the protocol.

The native planner should preserve contiguous donor context when the request allows it, but never change an exact declared target to gain simplicity. The 4,188 bp three-donor case and the 4,362 bp intact-cassette case deliberately differ: the latter retains additional native intervening context. They are distinct products, not interchangeable optimizations.

### Bounded multi-source context

Extend the existing native chat session to preload an explicit roster of selected source documents. Start with the current plasmid plus components explicitly attached to the conversation or current workflow. Do not silently search the entire lab database or assume every open tab is an authorized donor. A source alias such as `lifeact` resolves server-side to an immutable document revision, not an arbitrary model-supplied path or URL.

Give each source a small card: alias, display name, exact revision, topology, length, and a bounded relevant feature index. Include compact CDS/origin/marker summaries and indicate omitted features; retain targeted inspection and sequence reads. Apply one total context budget across sources rather than multiplying the current 20 KiB allowance by four. A sensible initial evaluation setting is a 16 KiB total source-card budget, followed by bounded requested details. This is a starting measurement, not a claimed model context limit.

The full GenBank files have generic LOCUS names such as `sequence-204493-`. Display aliases and catalog names must be distinct from source identity and exact revision. Preserve those original records instead of treating a friendly name as proof of identity.

Feature indices are meaningful only within the pinned revision. These records include duplicate NeoR/KanR annotations at the same locus and two genuinely distinct Kozak features. Same-span annotations may be summarized together while preserving their individual identities and qualifiers; never merge different loci by label. Use feature index plus source alias for unambiguous calls. A compound origin is not permission to concatenate arbitrary remote ranges; unresolved or unclear locations require inspection or clarification.

### One high-level tool, two common product declarations

Keep `plan_construct` available on the first provider request beside `discover_tools`, and retain inspection tools for questions that are not designs. Avoid charging several discovery rounds before a basic design can be attempted. Do not add a required free-text `task` field: the conversation already carries the request, while typed sequence intent supplies the information native code can actually use.

The tool accepts either:

- **A backbone edit:** choose one source and the region/feature to replace or delete, plus ordered replacement contributions. This handles vector insertion, cassette swapping and inverse-PCR deletion without making the model calculate the retained circular complement.
- **An ordered product:** ordered source contributions, optional literal bases, and topology. This handles assemblies without a privileged backbone and explicit multi-donor constructs.

Both lower to the existing native assembly-intent target and typed workflow. These are request conveniences, not two new persisted protocol representations. Start with a single contiguous backbone replacement; do not build a general nested expression language, search engine or arbitrary edit graph.

For a conversation with Lifeact-mCherry as `current` and an explicitly selected `megfp` donor, the two-vector swap is:

```json
{
  "name": "Lifeact-mEGFP",
  "product": {
    "kind": "edit",
    "backbone": "current",
    "region": {"kind": "range", "start": 994, "end": 1705},
    "insert": [{
      "kind": "source",
      "source": "megfp",
      "selection": {"kind": "feature", "index": 6}
    }]
  },
  "method": "auto"
}
```

The schema is generated from the native request type. Feature index 6 is the mEGFP CDS index in this imported record and must be obtained from the pinned source card. Range arguments keep the existing zero-based half-open convention. A contribution specifies exactly one selector, not contradictory coordinates plus a label. Native output retains resolved source spans and an independent target summary; the assistant presents positions as one-based inclusive.

Literal short additions, such as a stop codon or overlap added through a primer, are not a request for gene synthesis. Do not silently add such bases: establish the requested junction and record the addition in the target. For coding fusions, inspect frame, terminal stops, translated junctions and orientation before claiming the design is coherent. These checks do not prove promoter activity or expression in a particular cell type.

### Native candidate selection and compact feedback

For the first implementation, support the sensible common cases: a single circular edit, overlap assembly from a few source intervals, and mixed digest/PCR overlap assembly. Reuse existing inverse-PCR, primer-reuse, overlap-primer, restriction and workflow verification owners. Do not ask the model to invent individual end-treatment operations or enumerate every cloning method.

Coalesce compatible adjacent source contributions, including circular adjacency, before choosing fragment boundaries. Then generate one conventional candidate using the requested method and explicit digest/saved-primer constraints. Preserve donor identity and target sequence. More general preparation search and unavailable-PCR constraints are outside this initial interface; do not claim a globally minimal laboratory protocol.

`primer_bind` annotations in these records describe binding sites, not laboratory oligo inventory. Reuse a primer only when an actual saved or supplied oligo sequence passes native binding checks. Where template methylation or treatment applicability is not known, leave that concrete choice unresolved rather than inventing it.

Return the intended product, actual used sources, ordered physical fragments, proposed method, primer changes, and concise missing/conflicting choices. Attach bounded detail through existing artifacts. Distinguish `needs clarification`, `no feasible checked candidate`, and `verified candidate`; a reference target alone is none of the last category. Keep intended-path identity and extractable alternative products for applicable ligations, without probability estimates.

### Evaluate the harness, not only the model

Run fresh sessions for each question with identical source snapshots and the default user instruction through the current Host harness. Capture exact provider rounds and tool results. Compare with recorded earlier failures without retaining an obsolete second tool runner.

Score target fidelity, donor/strand selection, frame and stop handling, unnecessary fragments/steps, appropriate clarification and unsupported claims of verification. Record tool calls, provider rounds and whether the model reaches its analysis limit. Treat model-reported explanations as hypotheses. Do not put evaluator criteria or expected target sequences into the model prompt, and do not claim this fixture-validation batch demonstrates model performance.

Evaluate deletion and two-vector replacement first, then three/four-source ordered products and explicit mixed digest/PCR preparation through the same interface. This tests whether native orchestration reduces wasted rounds without a generalized optimizer or another protocol representation.
