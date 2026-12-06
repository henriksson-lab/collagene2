# Focused improvements to cloning advice

Status: proposal only; no application changes in this document's batch.

The observed failure was an unnecessarily complicated deletion strategy. Use the existing model, compact source context and native tools; first improve how the assistant chooses and checks a plan. Do not expand the tool catalog or require inspection before every answer.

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

## What the current harness already supplies

[The compact context builder](../../crates/chat-host/src/document.rs) supplies topology, length, coordinate convention, selected region and annotation spans with strands. Its limits are 64 annotation cards and 20 KiB; the demonstration's six annotations fit. The claim that more topology/strand/origin information was needed is therefore not a persuasive explanation for this error, although the original request payload was not captured.

[The conversation harness](../../crates/chat-host/src/conversation.rs) starts a new native session and tool catalog for each user question. Earlier history contains user and assistant text, not earlier native tool calls/results. A later self-reflection cannot inspect an earlier execution trace merely because the chat still shows the earlier answer.

The current system prompt already distinguishes conceptual answers from sequence-dependent claims. It lacks a strong instruction to choose the simplest practical reaction design and avoid redundant fragments.

[The staged catalog](../../crates/chat-host/src/catalog.rs) initially advertises only `discover_tools`. Category changes replace the active group on the next provider request. The six-request conversation limit includes discovery turns. Blindly inspecting first, then switching between inspection, primer and cloning groups can spend most of the budget on tool discovery. The problem is not solved by forcing additional inspection calls.

## First change: a small planning instruction

Add a short rule to the existing system prompt, along these lines:

> Establish the intended retained product before choosing preparation steps. Prefer the fewest practical PCR products and steps that satisfy the requested edit. For a single contiguous deletion from a circular plasmid, normally propose one inverse-PCR product of the retained arc and suitable recircularization. Do not describe the same retained backbone as two different fragments. Add fragments or engineered restriction sites only when the user's constraints justify them. Use source geometry already supplied; inspect missing or ambiguous information rather than asking the user to retrieve it. Use native checks before claiming exact primer or product correctness.

This should produce one concise primary recommendation, with a second method only when it addresses a real constraint. It should not turn into a long cookbook of instructions for every cloning method.

For this example the assistant can state the 130 bp deletion, 4,670 bp expected product, one inverse-PCR product and recircularization. If primer design follows, the forward primer extends from the reporter side toward increasing source coordinates and the reverse primer from the promoter side toward decreasing coordinates. Native primer/PCR checks must confirm the actual retained product. Applicable parental-template treatment and end preparation belong in the resulting protocol; DpnI applicability must not be assumed for every template.

## Follow-on checks using existing code

1. Construct the expected retained target independently of the PCR simulation. For the example it is source `[0,320)` followed by `[450,4800)`, circular; the rotated retained arc is the same target.
2. Use existing primer design, primer analysis and PCR simulation when a sequence-level design is requested. Compare the simulated retained product to the independent target, allowing circular rotation, and check primer placement and end compatibility.
3. Keep geometry and method selection separate from claims about biological function. Preserving an annotation does not validate its identity or activity. Conversely, an unspecified marker identity does not prevent proposing a deletion elsewhere.
4. Capture exact initial context and each provider request, advertised tool definitions, parsed response and bounded native tool output before UI formatting. Record which user turn and provider round produced each event. This supports diagnosis without relying on model introspection.
5. Optionally add a small explicit source-role field for trusted built-in demonstration data. Its current synthetic/demo metadata is omitted from the compact context. Do not dump arbitrary source metadata or original files into the prompt.

Do not add a natural-language intent classifier, another workflow representation, a new broad tool category or persistent model memory solely to patch this case. If the present six-round budget becomes a measured obstacle in exact designs, adjust that bounded budget or tool grouping based on captured traces.

## Evaluation

Compare independent fresh sessions using the current prompt, the short planning rule, and then the planning rule plus explicit demonstration provenance. Keep the model and source fixed. Save the actual provider messages/tools/results for each round.

Judge the answers against the expected target and reaction structure, not agreement with the model's self-reflection. Check correct deletion boundaries and product size, one retained amplicon, primer direction when discussed, no invented marker identity, no false annotation overlap, and no claim of native verification without a matching result. A conceptual answer does not need a tool call when complete geometry is already available.

Repeat with renamed annotations, a genuinely across-origin deletion, reverse-oriented features and a requested deletion that intersects a feature the user wants preserved. When exact primers are requested, native target/product and primer checks provide the acceptance evidence. The expected-result rubric remains evaluator-only and must not be included as an answer key in the model's prompt.

## Recommended first design tool

A stronger next step is a high-level `plan_construct` tool, advertised alongside
`discover_tools` from the first request. The current chat cloning category exposes
reaction simulations but not the existing inverse-PCR design or independent
assembly-intent builders. Asking the model to assemble those low-level operations
manually also spends the six-round budget on discovery and category changes.

The model should declare an ordered desired product, rather than invent PCR
fragments and primer tails. Initial scope: the bound current plasmid, with
selectors for explicit regions, unambiguous named features, current selection,
and optional literal inserted bases. Preserve an explicit orientation on parts.
For low-level coordinate selectors, retain the existing zero-based half-open
convention and return resolved human coordinates so mistakes are inspectable.
For the synthetic example, retaining `[0, 320)` and `[450, 4800)` declares the
4,670 bp circular product. A deletion convenience operation should let the model
specify the removed region or selected feature directly, with native code
constructing its complement.

Native responsibilities:

1. Resolve selectors and construct the intended sequence independently using the
   existing assembly-intent machinery. Reject ambiguous feature names, invalid
   ranges and unclear compound locations rather than guessing.
2. Coalesce adjacent source contributions, including circular adjacency. Two
   retained coordinate ranges around a deletion must not become two physical
   fragments merely because they were submitted as two rows.
3. Detect simple deletion/insertion/replacement geometry and prefer one inverse
   PCR plus appropriate recircularization when feasible. Reuse the existing
   inverse-PCR compiler/verifier and primer-reuse algorithms. Do not rank methods
   by step count alone when a shorter design is not feasible.
4. Check primer binding and reconstruct the product against the independently
   declared target. Reuse suitable primers only when their actual sequences work;
   otherwise return concrete new primers or the missing information.
5. Return a compact proposed method, ordered steps, product length, primers and
   essential unresolved choices. Keep full native evidence available separately.
   Do not imply laboratory success or silently introduce gene synthesis.

This should be one orchestration layer over current native representations, not
another protocol format or a second scientific implementation. The model chooses
biological intent and presents results; native code performs coordinate work,
primer design and product validation. This section is a proposal, not an already
implemented tool. Test the supplied deletion case first, then extend to additional
sources and cloning methods without changing the basic intent interface.

## Multi-vector refinement grounded in real plasmids

The fixture suite is [fixtures/ai_design/addgene](../../fixtures/ai_design/addgene/README.md). It contains four public archived Addgene-derived GenBank records, ten questions, evaluator-only review criteria and six independent expected target sequences. Current Addgene downloads required authentication; the archive's 2024 sequence records are not presented as current Addgene-verified downloads. This batch imports and checks the sources natively; it does not yet measure Qwen's answers or implement `plan_construct`.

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

The tool should accept either:

- **A backbone edit:** choose one source and the region/feature to replace or delete, plus ordered replacement contributions. This handles vector insertion, cassette swapping and inverse-PCR deletion without making the model calculate the retained circular complement.
- **An ordered product:** ordered source contributions, optional literal bases, and topology. This handles assemblies without a privileged backbone and explicit multi-donor constructs.

Both lower to the existing native assembly-intent target and typed workflow. These are request conveniences, not two new persisted protocol representations. Start with a single contiguous backbone replacement; do not build a general nested expression language, search engine or arbitrary edit graph.

A proposed call for the two-vector swap would be:

```json
{
  "product": {
    "replace": {
      "source": "lifeact",
      "region": {"start": 994, "end": 1705},
      "with": [{"source": "green", "feature_index": 6}]
    }
  },
  "method": "auto"
}
```

This is illustrative API design, not an implemented schema; `feature_index: 6` is the mEGFP CDS index in this imported record and must be obtained from the pinned source card. Range arguments keep the existing zero-based half-open convention. A contribution specifies exactly one selector, not contradictory coordinates plus a label. Native output returns resolved human coordinates and an independent target summary so an interpretation error is easy to spot.

Literal short additions, such as a stop codon or overlap added through a primer, are not a request for gene synthesis. Do not silently add such bases: establish the requested junction and record the addition in the target. For coding fusions, inspect frame, terminal stops, translated junctions and orientation before claiming the design is coherent. These checks do not prove promoter activity or expression in a particular cell type.

### Native candidate selection and compact feedback

For the first implementation, support the sensible common cases: a single circular edit, overlap assembly from a few source intervals, and mixed digest/PCR overlap assembly. Reuse existing inverse-PCR, primer-reuse, overlap-primer, restriction and workflow verification owners. Do not ask the model to invent individual end-treatment operations or enumerate every cloning method.

Coalesce compatible adjacent source contributions, including circular adjacency, before choosing fragment boundaries. Then generate a small number of practical candidates and compare preparation needs. Respect any explicit digest provenance, unavailable-PCR restriction, method choice, donor identity or saved-primer constraint. Choose simpler feasible preparation; do not claim a globally minimal laboratory protocol.

`primer_bind` annotations in these records describe binding sites, not laboratory oligo inventory. Reuse a primer only when an actual saved or supplied oligo sequence passes native binding checks. Where template methylation or treatment applicability is not known, leave that concrete choice unresolved rather than inventing it.

Return the intended product, actual used sources, ordered physical fragments, proposed method, primer changes, and concise missing/conflicting choices. Attach bounded detail through existing artifacts. Distinguish `needs clarification`, `no feasible checked candidate`, and `verified candidate`; a reference target alone is none of the last category. Keep intended-path identity and extractable alternative products for applicable ligations, without probability estimates.

### Evaluate the harness, not only the model

Run fresh sessions for each question with identical source snapshots and the default user instruction. Compare: current discovery-only tools; first-request source cards plus the high-level tool; and the same tool with on-demand expanded inspection. Keep all other settings fixed and capture exact provider rounds and tool results in the server history store.

Score target fidelity, donor/strand selection, frame and stop handling, unnecessary fragments/steps, appropriate clarification and unsupported claims of verification. Record tool calls, provider rounds and whether the model reaches its analysis limit. Treat model-reported explanations as hypotheses. Do not put evaluator criteria or expected target sequences into the model prompt, and do not claim this fixture-validation batch demonstrates model performance.

The first implementation should be the source roster plus `plan_construct` for deletion and two-vector replacement, tested against the existing single-vector failure and these two cases. Add three/four-source ordered products and mixed digest/PCR preparation in the same interface next. That is sufficient to test whether orchestration reduces wasted rounds; no new GUI, generalized optimizer or protocol representation is needed for this experiment.
