# SciLifeLab LLM: context-first experiments and integration plan

Updated 2026-12-05. This document contains the integration design and evaluation
plan; actual pilot findings are recorded in the
[tool-discovery report](experiments/SCILIFELAB_TOOL_DISCOVERY.md). Following that
pilot, the user selected `Qwen3-235B-A22B` for the GUI integration. The web chat
uses the native host described below. The main question remains how Collagene should
provide relevant context, not whether an LLM can produce text.

## Start with the current plasmid

The main use case is a question about the active plasmid or a named annotation:
“Does gene XXX appear to be in frame?”, “What tag does it have?”, “Where might it
be expressed?”, or “Does its promoter seem correctly placed?” Definitions such
as “What is an LTR?” or “What is lacZ?” should also work, with local context when
it helps. Do not force a sequence analysis for an ordinary definition.

Keep these kinds of information distinct in the model's context:

| Kind | Examples | How to obtain it |
| --- | --- | --- |
| Annotation claims | Gene/product names, tag labels, promoter identity, original notes | Current feature records and relevant qualifiers |
| Computed findings | CDS translation, internal stops, cut sites, primer matches | Existing native analysis engine |
| Reference knowledge | What lacZ encodes; usual properties of a named promoter | Model knowledge, or a specific reference lookup when needed |
| User intent | Intended fusion, expression host, protected sequence, desired assembly | Current selection/workflow plus the user's request |
| Unknowns | Unspecified host, ambiguous duplicate name, absent reference protein | Preserve the gap; ask one focused question if it blocks the answer |

An imported label is not a sequence check. A sequence check is not an expression
experiment. These distinctions should improve the answer, not create boilerplate
warnings for the user.

## Context supplied automatically

Every turn starts with a compact snapshot of the active document: short alias,
name, alphabet, topology, length, selected region/feature, and the relevant
annotation map. Internally bind it to its immutable source revision and editor
lifetime. The user should not paste/export a file, choose hashes, or refresh context
manually.

Resolve names in the question against the current annotations. Include relevant
`gene`, `product`, `note`, `db_xref`, coding and partial/review qualifiers. If there
are multiple plausible XXX annotations, offer their names/locations rather than
silently choosing one.

Do not initially send the entire workspace, full history, unrelated plasmids,
every annotation qualifier, full enzyme catalog, all available tool schemas, or
large JSON reports. A filtered feature map must say internally whether it is
complete: omitted information must not be interpreted as absence.

Retrieve short sequence windows and native analysis results when the question
needs them. Summarize the result into a question-specific context card, retaining
a handle for more detail. Rebuild context on an edit or document change; previous
model conclusions must not silently become established facts in later prompts.
Cache keys must include the source/event, relevant annotation state and analysis
options. Identical DNA with a different coding offset or genetic code can need a
different answer. Old tool results are not refreshed just by restating them in chat.

## Practical context size: measure the useful limit

A deployment's hard token window is not a quality guarantee. Relevant-fact
placement and distracting material can matter before the hard limit. Published
[NoLiMa results](https://github.com/adobe-research/NoLiMa) for Gemma 3 27B decline
from 73.3% at 1K tokens to 48.1% at 4K and 32.7% at 8K on a semantic-retrieval task.
Those results are not a plasmid evaluation or a measurement of the SciLifeLab
instance. [Lost in the Middle](https://aclanthology.org/2024.tacl-1.9/) also
illustrates sensitivity to where relevant information is placed.

For an initial engineering budget, aim at roughly 2–4K total input tokens for a
focused plasmid question, expanding only for a demonstrated need. This is a
starting point to test, not a measured safe limit or a universal threshold.
Count the system prompt, conversation history, tool definitions and results, not
just the plasmid summary. Reserve room for tool turns and the selected model's
generation/reasoning needs. Use the actual tokenizer or reported token usage;
bytes, words and base pairs are not interchangeable with tokens.

The full CDS report should stay on the host. Extract the few relevant facts:
frame/coding qualifiers, internal-stop count, terminal stop, trailing bases,
reference agreement and local junction findings. Fetch a peptide/sequence window
only if useful. Do not send the whole report merely because it contains those fields.

A local metadata-only inventory of the existing MCP executable found 256 tools
and about 1.8 MB of compact tool-list JSON (about 1.65 MB of input schemas alone).
The `translate_cds` input schema is 594 bytes, whereas `propose_overlap_assembly`
is about 38.6 KB and `propose_plan` about 62.4 KB. These are byte measurements,
not model-token counts. No documents were imported or inference requests made.
The operational inventory is
`/big/temp/collagene2-llm-tool-context-inventory.json`.

Consequently, a fixed tool count is not a sufficient budget. A frame question can
start with a couple of relevant tools and a compact analysis card. A cloning task
should expose its current stage/high-level operations, rather than every possible
low-level plan variant at once. The harness may discover the full MCP catalog
without putting the full catalog into the model's prompt.

Add a small load experiment on two representative questions: keep the relevant
facts fixed, then increase realistic surrounding annotations/history to roughly
1K, 2K, 4K, 8K and 16K input tokens where supported. Inspect whether the model
still uses the decisive facts and respects the same constraints. On one longer
case, move the decisive finding from near the question into the middle to check
position effects. This separates missing information from distraction/context
length. It is not a required full matrix over all 80 questions.

Rebuild a compact working context between turns instead of appending every full
report forever. Preserve confirmed user decisions and exact current references;
recompute source-dependent facts after edits. Record the first useful degradation
point for the actual model/task, rather than presenting its advertised window as
a safe operating budget.

## Worked example: “Does gene XXX appear to be in frame?”

1. Resolve XXX to its gene/CDS annotation. A gene feature is not automatically an
   exact CDS; include the relationship to any matching CDS and adjacent tag.
2. Provide coding direction, joined/origin-crossing location, `codon_start`,
   `transl_table`, partial flags and annotation-review state.
3. Run the existing native CDS translation when supported. Include internal-stop
   count, terminal-stop presence, trailing bases, ambiguity, stored-translation
   agreement and relevant warnings. Include protein length and a short relevant
   peptide window; a full backbone DNA dump is unnecessary.
4. If the question concerns a tag/fusion, include its actual linker/junction and
   the intended upstream coding frame. Inspect/translate that junction using the
   existing engine. The standalone CDS report does not establish fusion frame.
5. Use an expected/reference protein if supplied. Without one, distinguish an
   apparently consistent ORF from confirmation of the intended protein identity.

Actual current code: `translate_cds` uses compound locations, `codon_start` and
`transl_table`. Its full `CdsTranslation` includes the detailed fields above, but
the MCP summary omits some of them. A harness can read the report artifact or
project the same native report into a concise context card. See
`crates/core/src/sequence/translation/mod.rs` and
`crates/mcp/src/tools/analysis/mod.rs`.

`complete_under_model = false` is not a frameshift diagnosis: partial CDSs and a
deliberately omitted stop before a fusion can also produce that result. Length
being divisible by three is not sufficient either. The current CDS API rejects
review-needed and unsupported exceptional annotations. Do not clear those flags
to obtain a positive answer; an explicit hypothetical region translation is a
separate analysis and must retain that distinction.

A small hidden prompt can be:

> Answer the user's question about the bound current plasmid. Use the named or
> selected annotation and retrieve only the additional facts needed. Use native
> tools for sequence calculations. Distinguish annotation claims, computed
> findings and biological interpretation. Do not treat omitted context as absent.
> Give a concise conclusion with relevant named features/ranges. Answer what the
> available information supports; ask one focused question only if needed.

Example context layout, filled with actual data rather than these placeholders:

```text
Question: Does gene XXX appear to be in frame?
Current document: A1 — [plasmid name]
Question scope: [resolved gene/CDS; any selected fusion junction]
Coordinates for display: one-based inclusive
Annotation: [location, strand, coding offset/code, partial/review flags]
Native findings: [translation/stops/trailing bases/ambiguity/reference agreement]
Fusion context: [tag, linker, intended frame and junction result, if relevant]
Additional information available: [specific bounded reads/analyses]
```

Keep actual API coordinates in their declared convention; formatting a location
for the answer must not alter the coordinates passed to a native tool.

## Small qualitative context experiments

Hold the model, question and underlying plasmid constant while changing context:

| Variant | Context | What we learn |
| --- | --- | --- |
| Compact | Active-document/selection card and relevant annotation map | What ordinary questions need before any calculation |
| Targeted | Compact card plus the question's native analysis/reference facts | Which missing facts account for poor or vague answers |
| On demand | Compact card and a small relevant tool set | Whether the model retrieves the missing facts effectively |

A raw GenBank/DNA dump is an optional comparison on one or two cases, not the
presumed production prompt. Do not run every question against every context and
model. First choose about eight questions matching the user's examples, compare
two context arrangements, inspect the transcripts, and revise the context builder.
Then try the best arrangement on another currently available model.

Use a small public/synthetic collection: an annotated expression construct, a
bacterial cloning vector suitable for lacZ/marker questions, and a minimally
changed or sparsely annotated counterpart. Do not force every concept into an
artificial all-purpose plasmid. The synthetic promoter/gene labels in
`docs/examples/gibson-three-fragments.gb` support sequence-assembly exercises,
not claims about promoter activity or protein function.

Review whether an answer is useful as written, useful after a small correction,
needs substantial correction, or is misleading. Record what context was missing,
misinterpreted or unnecessarily retrieved. Valid JSON, number of tool calls and
long explanations are not the objective. Exact native findings can be checked
against independently prepared expected results; biological usefulness remains a
human review.

Also try asking about A and then switching to B while the request is pending,
and asking a follow-up after editing A. Cancel/rebind or keep the answer visibly
tied to its original document; never mix the sources or reuse stale calculations.

## Cloning context experiments

For a cloning request, start with the user's goal, component order/orientation,
selected regions, topology, hard constraints and actual starting materials. An
intact plasmid, selected digest fragment, PCR product and delivered synthetic DNA
are different material states. Retrieve actual prepared ends, local overlap
windows and primer reports at the stage where they matter.

Compare compact component/material cards with the same cards plus staged
instructions: choose preparations, design primers, reconstruct/check, repair.
The independently specified intended construct stays fixed when a repair is made.
Native verification must not be allowed to make a plan pass by changing its target.

Start with four cases:

- Three-fragment Gibson: backbone, promoter, gene; compare full sequences with
  compact component cards and selective overlap/primer retrieval.
- Restriction-prepared backbone plus PCR inserts: state “do not amplify the
  backbone” and supply actual preparation options/termini.
- Golden Gate with an internal site: state whether synonymous changes are allowed;
  provide site/coding context before choosing domestication or another enzyme.
- Repair a nearly correct proposal: compare a whole verifier artifact with a
  concise step/junction finding and an optional detail handle.

Later cases can cover tagged CDSs/primer tails, synthetic fragments already
bearing overlaps, blunt/TA orientation alternatives, and one genuinely missing
biological decision. Retain the intended path and alternative-product information;
probability estimates are not needed. Reaction-condition/methylation claims need
the relevant facts, not just a recognition-site scan.

Prefer high-level builder/recipe tools for the ordinary supported approaches.
Compare direct workflow graphs only where they offer a useful additional freedom.
Do not require every model to author a large low-level graph in the first pilot.

## How the model gets tools

The [development tool-discovery pilot](experiments/SCILIFELAB_TOOL_DISCOVERY.md)
compares focused tools supplied upfront with category-based discovery. Discovery
takes only `category`; a static mapping supplies that group's schemas on the next
request. There is no `task` argument or semantic routing layer. The pilot records
actual tool calls, provider token usage and native sequence findings.

MCP is an interface used by the host, not a language the model must speak.
A small native Rust harness can:

1. Bind the active document/selection and choose the relevant tool group.
2. Supply compact context and the selected tool schemas to the inference API.
3. Execute returned tool calls through MCP or the same in-process native services.
4. Feed bounded factual results back to the model until it can answer or propose
   a design; locally validate parameters and stop unproductive loops.

The existing scraper client at
`/data/henriksson/github/claude/btyper_scraper/crates/llm-extract/src/scilifelab.rs`
has text-only chat DTOs. It does not currently send `tools` or parse `tool_calls`.
A tool-capable request/response path is required. If a selected endpoint/model
cannot call tools, compare host-selected context cards first; a strict structured
action experiment can be evaluated separately, rather than parsing arbitrary prose.

Relevant current tools include `search_document`, `view_tracks`,
`read_sequence_region`, `translate_cds`, `translate_sequence`, `find_orfs`,
`inspect_restriction`, `lookup_enzyme_catalog`, `analyze_primer`,
`compare_molecules`, recipe/design tools and `verify_plan`. Offer roughly six to
ten relevant tools per task, not the entire catalog. Obtain their current schemas
from the implementation/tools listing instead of inventing argument shapes.

`list_documents` lists imported immutable MCP-session documents, not all saved
records in the lab database. The pilot can preload its explicit fixture set. An
embedded chat needs an automatic bridge from the live GUI document into that
session. Full lab-library search needs a separate thin query boundary. Existing
WebMCP already exposes current editor pins and bounded reads/navigation, but
browser WebMCP availability is not a dependency for the built-in Rust harness.

## Chat and settings

The initial web implementation has an **AI** toolbar button, a resizable chat panel
below the sequence/map editor, and a dedicated **Settings → AI** page. Questions
automatically bind the current molecule, selected interval and annotation;
document changes reset the conversation. The backend imports that exact native
document into an isolated MCP session and exposes the category-based read-only
tools. API credentials remain on the server. The browser/server boundary uses
the bounded binary `chat-protocol` crate; inference and native tools live in
`chat-host`. See [server configuration](LAB_SERVER_SETUP.md#optional-ai-chat).

This first interface supports questions and discussion, including suggested
cloning approaches. It does not write or save cloning workflows. Desktop chat
through a connected lab and workflow-changing tool actions remain future work.

The split initially assigns half the height to each pane. Provider settings use a
shared lab credential managed by administrators, separate from Collagene user
authentication. No provider key belongs in WASM or sequence archives.

Future additions can include answer-linked highlights, reviewable cloning
candidates, model discovery in settings and native desktop credential storage.
The tagged 0.0.4 release predates this integration.

## Provider evidence and what is not established

The scraper uses `GET /models` and `POST /chat/completions` at the documented
OpenAI-compatible SciLifeLab endpoint, with a configured model and Bearer key.
The pilot used authenticated model discovery and tested the returned IDs
`Qwen/Qwen3.8-27B` and `Qwen3-235B-A22B`. Its reports record model settings and
provider token usage. The larger model completed four conversations across two
synthetic reading-frame fixtures. No model's cloning-planning accuracy or useful
context-length limit has been measured.

Public SciLifeLab deployment files describe Open WebUI/vLLM, and a configured
Qwen backend enables automatic tool choice with a tool parser. Their workshop
connects OpenLLM-backed agents to MCP tools. These support the proposed host/tool
architecture; they do not prove this account's exposed models, current limits or
API options. Public configuration examples also differ in model names, reinforcing
why live discovery is preferable to hard-coded assumptions.

Sources checked 2026-12-05:

- [SciLifeLab deployment repository](https://github.com/ScilifelabDataCentre/openllm-setup).
- [Example tool-enabled Qwen configuration](https://github.com/ScilifelabDataCentre/openllm-setup/blob/main/vllm-03-c3se-podman/single-node/models/qwen3-32b.conf).
- [SciLifeLab MCP workshop](https://github.com/ScilifelabDataCentre/scilifelab-ai-agent-mcp-workshop-2026-11-02/blob/main/Section_2_MCP/README.md).
- Local API notes: `/data/henriksson/github/claude/btyper_scraper/docs/scilifelab_llm_usage.md`.
- Current tool surfaces: `docs/MCP.md`, `docs/WEBMCP.md` and `crates/mcp/src/tools`.

## Question bank

These are candidate user questions, not a required test matrix. XXX denotes an
actual annotation name. Implicit phrases such as “this”, “these primers” and
“previous version” should resolve from selection/current context where possible.
Ask one short clarification when that reference really is missing.

### Gene and protein identity

Context: Annotation names, feature types, product/gene/note qualifiers and provenance first; retrieve current translation or a specific reference when needed.

1. What kind of gene is XXX?
2. What protein does XXX appear to encode?
3. Is XXX the gene of interest, a reporter, a selectable marker, or part of the backbone?
4. Is this a complete copy of XXX, or only a fragment or domain?
5. Two annotations both say XXX. Are they two copies, overlapping annotations, or different things?
6. The annotation says XXX. Does the sequence or translated protein agree with that description?

### Reading frame, tags and fusions

Context: Exact gene/CDS location, biological strand, coding qualifiers, partial/review state and native translation; retrieve relevant linker/tag junctions and any reference protein.

7. Does gene XXX appear to be in frame?
8. What kind of tag does gene XXX have?
9. Is that tag at the N terminus or C terminus of the expressed protein?
10. Is XXX fused to the tag, or are they expected to produce separate proteins?
11. Does the tag–linker–gene junction preserve the reading frame?
12. Is there a stop codon before the downstream tag that would prevent the intended fusion?
13. Will this junction introduce extra amino acids or a cloning scar?
14. Is this fragment oriented correctly for the intended fusion?

### Expression host and control

Context: The relevant expression cassette, promoter, initiation/termination signals, regulators and declared host; use reference knowledge about the named system rather than bulk DNA.

15. Any idea in which cells XXX will be expressed?
16. Is XXX expected to be expressed in bacteria, mammalian cells, yeast, or another host?
17. Is expression of XXX constitutive or inducible?
18. What controls expression of XXX, and is the necessary regulator represented on this plasmid?
19. Does this plasmid contain separate expression cassettes for different hosts?
20. Does XXX have a signal peptide, localization signal or other feature suggesting where the protein will end up?

### Promoters and cassette layout

Context: Promoter/CDS/termination positions and strands, intervening features and small initiation/junction windows; interpret upstream/downstream along the gene strand.

21. Does the promoter for XXX seem correctly placed?
22. Which of these promoters is most likely intended to drive XXX?
23. Are the promoter and XXX pointing in the same transcriptional direction?
24. Is there an appropriate translation-initiation region before XXX?
25. Is there a terminator or polyadenylation signal after XXX in the expected orientation?
26. Are there intervening features that might interrupt the intended promoter–gene cassette?

### Backbone, replication and selection

Context: Origin and marker annotations, current coding integrity and known origin/marker properties; distinguish propagation host from expression/selection host.

27. What antibiotic resistances does this plasmid have?
28. Which resistance marker is for bacterial propagation, and which selects the target cells?
29. What is the origin of replication in this plasmid?
30. In which hosts is this plasmid expected to replicate, rather than merely express a gene transiently?
31. Does this appear to use a high-copy or low-copy backbone?
32. Are the resistance marker and origin apparently intact, or is either interrupted by the insert?

### Viral, recombination and transfer elements

Context: Relevant element names, positions, orientation and extent; specific site identity when needed, plus reference knowledge of the named element.

33. What is an LTR, and what are these LTR annotations doing in this plasmid?
34. What is the difference between the LTRs and ITRs annotated here?
35. Which parts appear to be transfer-vector elements, and which are ordinary bacterial backbone?
36. What is the role of WPRE or the annotated post-transcriptional element here?
37. Are these loxP/FRT sites arranged to remove the intervening region or invert it?
38. Which part of the plasmid would be affected by the recombination sites shown here?

### Concepts explained in the current plasmid

Context: Short definitions and the matching local feature/surroundings; do not imply an element is present just because the user asks its definition.

39. What is lacZ, and what is it used for in this plasmid?
40. Is this a full lacZ gene or a lacZα fragment?
41. What is an MCS, and where is the cloning region in this plasmid?
42. What is the difference between a promoter and a ribosome-binding site, and which does XXX have here?
43. What does this IRES or 2A element do, and how does that affect the expected proteins?
44. What are the main functional parts of this plasmid, and which annotations are incidental to its intended use?
45. What does codon_start=2 mean?
46. Does the annotated codon_start fit the sequence of this CDS?

### Restriction sites and digests

Context: Topology, selected interval and actual cut/fragment summaries; retrieve reagent/buffer and source-methylation facts only when the question needs them.

47. What does “single cutter” mean?
48. Which enzymes cut this plasmid exactly once?
49. Which enzymes flank my selection without cutting inside it?
50. What fragments would I get from an EcoRI/XhoI double digest?
51. What ends will this selected digest fragment have?
52. Can I use these two enzymes together in one reaction?
53. Will methylation from my E. coli host affect this digest?
54. Why is the virtual digest giving three fragments rather than two?

### Primers and PCR

Context: Actual oligos/template and desired interval, native binding/product/Tm/structure reports, chosen polymerase and calculation conditions.

55. Which existing primers could amplify the selected region?
56. Does this primer bind anywhere else on this plasmid?
57. Will this primer pair amplify the insert or the whole backbone?
58. How long is the expected PCR product, and does it cross the plasmid origin?
59. Which part of this primer binds the template, and which part is an added tail?
60. Does the 5′ tail contribute to the annealing Tm?
61. What are the Tm values under the selected PCR conditions?
62. Do these primers have a problematic hairpin or primer-dimer prediction?
63. What annealing temperature should I start with for this polymerase and primer pair?

### Small cloning changes and method choices

Context: Desired change, protected sequence, actual starting materials and preferences; retrieve prepared termini, overlaps and native design results at the relevant stage.

64. How long should the overlaps be for the Gibson mix I’m using?
65. Is the overlap between these two fragments appropriate?
66. Can I insert this selection here without PCR-amplifying the backbone?
67. Would Gibson or restriction/ligation be simpler for joining these two fragments?
68. Can I add this short linker with primers rather than ordering another fragment?
69. Can I assemble this synthetic fragment directly, or does it still need overlaps?
70. Could I make this substitution or deletion by inverse PCR instead of rebuilding the construct?

### Comparison, sequence checks and troubleshooting

Context: Exact current/comparator revisions, intended target and localized native differences/junction findings; preserve the distinction between sequence identity, circular-origin equivalence and annotation equality.

71. What changed between this plasmid and the previous version?
72. Are these the same DNA sequence, just drawn from different origins or opposite strands?
73. Did my last edit change anything outside the selected region?
74. Where does my designed product first differ from the requested construct?
75. Why can’t these two prepared ends ligate?
76. What does this verifier warning mean, and what should I change to address it?

### Interpreting annotations and provenance

Context: Selected feature location, strand, original qualifiers/source and prediction/review state; native edit/annotation history when the question asks what changed.

77. What does complement(join(...)) mean for this selected feature?
78. What does this misc_feature or primer_bind annotation actually tell us?
79. Is this annotation experimentally supported, predicted, or simply imported?
80. Which annotations or primer-binding sites were affected by my last edit?
