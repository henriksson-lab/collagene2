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
