# SciLifeLab harness evaluation

`crates/chat-host/examples/llm_context/main.rs` runs the current application's
`Host::chat`, including its native session, compact tool interface and budget.
It does not access the lab database or implement a second conversation loop.
The dated pilot observations below remain historical evidence.

## Current interface and limits

Basic inspection tools are available from the first request. Discovery selects
an additional advanced group while retaining those basic tools. Rust binds the
selected immutable source and supplies routine limits/defaults; the model supplies the
query, feature or region. No `task` classifier or permissive old-argument decoder
is involved.

The harness permits up to eleven working provider requests and one answer-only
final request. One 240-second clock reserves its final 30 seconds for synthesis.
Native/discovery counters are distinct, with at most 48 total tool invocations,
eight requested calls per response and 2,048 output tokens per provider request.
Tool results are compact bounded cards; full native artifacts remain available
through explicit reads. Evidence and incompleteness survive finalization.

`plan_construct` is available alongside basic inspection. It accepts a desired
backbone edit or ordered contributions and delegates preparation and verification
to the existing native workflow owners. The current source is `current`; donors
must be selected explicitly in the chat's Sources menu. Their prompt cards share
one 16 KiB budget. Tool calls use aliases, not model-supplied document revisions.

The three synthetic fixtures cover intact forward/reverse CDSs and a one-base
insertion. Native translation establishes evaluator baselines before inference;
those expected findings never enter the prompt. They check sequence reasoning,
not biological activity or model performance on cloning plans.

## Run the current harness

Build with `cargo build -p collagene-chat-host --example llm_context`, using the
workstation's existing shared build/temp directories. Verify native fixtures
without model access:

```sh
cargo run -p collagene-chat-host --example llm_context -- \
  --offline --out /path/to/new-offline-results
```

Run selected fixtures through the real application harness:

```sh
cargo run -p collagene-chat-host --example llm_context -- \
  --model Qwen3-235B-A22B \
  --cases forward_reference,single_base_insertion \
  --out /path/to/new-model-results
```

Or ask a question about a public imported plasmid:

```sh
cargo run -p collagene-chat-host --example llm_context -- \
  --config-root /path/to/private/server-storage \
  --input fixtures/ai_design/addgene/addgene_67302.gb \
  --question 'Are Lifeact and mCherry in frame, and what is between them?' \
  --out /path/to/new-plasmid-results
```

Use the public multi-source case suite through the same harness:

```sh
cargo run -p collagene-chat-host --example llm_context -- \
  --plasmid-cases delete-lifeact,swap-fluorophore,three-vector-cassette \
  --out /path/to/new-design-results
```

Only each case's question and explicitly selected source snapshots enter the
conversation. The runner saves its review checks separately for the evaluator.

`--config-root` reads the existing private saved AI configuration without changing
it; `--connection ID` selects one of its connections. Without it, configuration
uses `SCILIFELAB_API_KEY` or the private `~/scilifelab_api.txt` file. `--models`
queries available models through the current Host. Credentials are excluded from
reports.

The output directory must be new. It and its reports are owner-only on Unix.
Each case has separate baseline and conversation files. Conversations include
actual context, advertised tools, provider messages/results, answer/failure,
request/error counts and timing. Baselines/rubrics remain evaluator-only. Use
[the real-plasmid question suite](../../fixtures/ai_design/addgene/README.md) to
judge target fidelity, frame/stop handling and unnecessary steps. A successful
request alone does not demonstrate a correct cloning strategy.

## Current harness observations — 6–7 December 2026

### Demonstration deletion and workflow handoff correction — 7 December

The reported conversation had completed, but its workflow remained a temporary
native artifact. The model also selected `[320,451)` instead of `[320,450)`,
partly deleting the reporter, and spent ten calls paging the full report.

The native `between_features` selector now resolves the gap. A typed answer
attachment carries the canonical workflow to the application, which saves it as
a workflow document. The model receives compact checked edit/feature summaries
without the full workflow artifact ID.

Live `Qwen3-235B-A22B` replays used the repository's synthetic 4,800 bp
`pCG_demo`, not laboratory sequences. The original question, its `yes` follow-up,
and a separate explicit preserve-both-features request each completed with two
provider requests, one native design call, no tool errors and no artifact reads.
All three canonical outputs independently matched `source[:320] + source[450:]`:
130 bp removed, 4,670 bp remaining, and the complete 800 bp reporter at
`[320,1120)` without a review flag. Evaluator checks were not supplied to Qwen.

These trials still exposed gratuitous primer-orientation prose and a claim that
the strategy was executed. The instruction now refers readers to the actual
workflow for primers and distinguishes a proposed workflow from a performed
experiment. This is a prompt improvement, not proof that model prose is reliable.

A fourth replay continued the original incorrect assistant answer with `yes`.
It also used two requests, one native design and no errors or artifact reads;
its canonical target independently matched the same exact 4,670 bp sequence
with the reporter intact. It took 45 seconds. Its answer corrected the deletion
size but still misstated primer direction and asked whether to add the already
attached workflow. The application saves the attachment automatically; model
wording does not control that action. The trace is under
`/big/temp/collagene2-ai-handoff-existing-history/`.

Focused verification passed 41 chat-host, 12 wire, six workflow-import, five
server-chat and 13 native construct tests, plus the WASM compiler check and
repository Rust layout audit. Private traces and canonical workflow files are
under `/big/temp/collagene2-ai-handoff-{exact-prompt,preserve-features}/`.

The developer runner also accepts `--snapshot FILE` (a current typed Molecule
JSON fixture), `--history FILE` (current typed user/assistant messages) and
`--follow-up TEXT`. These are evaluation inputs, not application import formats.
Workflow attachments are saved separately as `.cg2workflow`; reports retain
metadata rather than duplicating binary payloads into JSON.

### Earlier multi-source trials

Focused checks passed: 39 chat-host tests, nine wire tests, five server chat tests,
eight native construct tests and four donor-selection tests. The construct tests
compare six independent public-plasmid target sequences, with circular rotation
allowed. The WASM check and three synthetic offline native baselines passed.
Initial tool definitions occupy 10,067 bytes, within a 10 KiB budget.

Five fresh `Qwen3-235B-A22B` conversations used the actual Host runner:

| Question | Model requests | Tool errors | Native result |
| --- | ---: | ---: | --- |
| Delete Lifeact/linker | 2 | 0 | Inverse PCR; 6,071 bp; `MatchesBuilder` |
| Replace mCherry with mEGFP | 2 | 0 | HiFi; 6,152 bp; `MatchesBuilder` |
| Assemble three specified donors | 2 | 0 | HiFi; 4,188 bp; `MatchesBuilder` |
| Lifeact/mCherry frame, initial prompt | 1 | 0 | No native tool; wrong linker peptide |
| Same frame question, stronger grounding instruction | 2 | 0 | Inspected tracks, but did not translate the requested junction |

The three construction trials chose the expected fragment counts and their
native targets matched the independent references. They took 34–45 seconds.
No trial exhausted its analysis budget. Actual per-request prompt usage ranged
from 6,809 to 10,757 tokens. These observations do not establish a model context
limit or a general success rate.

The frame trial initially invented `GSGSGS`; the native reference linker is
`GDPPVAT`. Adding direct interval translation to the basic tool set and a stronger
native-evidence instruction induced inspection, but the model still supplied
unsupported sequence/regulatory details. Likewise, successful construction
checks do not validate extra biological commentary. A focused coding-junction
inspection interface merits further evaluation; tool use alone is not sufficient
grounding. Do not equate these explanations with the native target assessment.

Private raw traces and evaluator-only baselines:

- `/big/temp/collagene2-ai-harness-public-20261207/`
- `/big/temp/collagene2-ai-harness-grounded-20261207/`
- `/big/temp/collagene2-ai-harness-offline-20261207/`

### Expanded suite, same compiled harness

Six further conversations completed the ten-question public suite (eleven
conversations total, including the frame retest). No analysis limit was reached.

| Question | Requests / tool errors | Finding |
| --- | ---: | --- |
| Four required donors | 2 / 0 | All four used; declared intervals correct; native 4,057 bp `MatchesBuilder` |
| Ignore unused sources | 2 / 0 | Only Lifeact and mEGFP used; two fragments; native 6,152 bp `MatchesBuilder` |
| Prefer intact cassette | 2 / 0 | Two fragments from the appropriate donors; native 4,362 bp `MatchesBuilder` |
| Mixed digest/PCR | 9 / 0 | Incorrect interpretation: submitted two PCR preparations, omitted the required stop, then described the design as digest/PCR |
| Ambiguous Kozak | 7 / 1 | Native ambiguity rejection occurred; model subsequently selected a locus without asking |
| Resistance labels | 1 / 0 | Correctly distinguished the AmpR promoter from a resistance CDS, but added unsupported functional/generic-vector claims |

The mixed case's native CDS result explicitly reported no terminal stop. Its
submitted product contained only the source interval, without a stop addition;
its workflow contained PCR, PCR and homology assembly. Native `MatchesBuilder`
therefore established agreement with that declaration, not with the requested
digested backbone or standalone ORF. The ambiguous case likewise demonstrates
that explicit coordinates can remove parser ambiguity while leaving user intent
unresolved. These are failed qualitative cases, not successes because a response
or native matching assessment was returned.

Follow-up should examine a direct backbone-preparation constraint for edit
requests (current constrained mixed designs require explicit prepared ordered
parts), clearer ambiguity feedback, focused coding-junction evidence, and a
readable native proposal alongside chat text. Keep scope explicit; do not add a
general language classifier or assume native sequence matching validates a
biological explanation.

Additional private reports:

- `/big/temp/collagene2-ai-harness-donor-constraints-20261207/`
- `/big/temp/collagene2-ai-harness-remaining-20261207/`

## First observations — 2026-12-05

The three offline fixtures passed their native translation checks. Both intact CDSs translated to 61 amino acids with no internal stops or trailing bases and matched their stored protein. The insertion fixture produced 16 internal stops, one trailing base and a protein-reference mismatch.

With `Qwen/Qwen3.8-27B`, the staged run correctly requested `discover_tools({"category":"translation"})`, then selected `translate_cds`. Its first request used 755 prompt tokens; supplying the six translation tools upfront used 3,161 prompt tokens. Discovery added another request, and the next staged request used 3,710 prompt tokens. Thus discovery reduced initial exposure, but did not reduce the cumulative input for this small, already-focused question.

Neither run reached a biological answer. The service returned tool calls with the document reference encoded as a JSON string rather than an object. Native validation rejected them. The model repeatedly retried malformed calls and ultimately exhausted the 2,048-token output budget on a request. The focused run made three model requests; the staged run made six. No permissive argument coercion was added.

This establishes that the smaller model can select a useful category without a `task` argument. It does not establish a context-length limit or whether the malformed arguments originate in that model or the service's model-specific processing.

`Qwen3-235B-A22B` successfully used the same native schemas and nested document reference in both modes. It called `translate_cds` directly in focused mode and called discovery followed by `translate_cds` in staged mode. Both answers correctly recognized the intact CDS. The focused answer additionally claimed it was “likely functional”; the supplied sequence findings do not establish that. Both answers repeated the native zero-based start coordinate without identifying its convention, which also needs attention before user-facing integration.

| Intact forward CDS, Qwen3-235B-A22B | Focused | Staged |
| --- | ---: | ---: |
| Model requests | 2 | 3 |
| Sum of provider prompt tokens across requests | 6,431 | 7,967 |
| Sum of provider completion tokens | 302 | 356 |
| Sum of request elapsed times | 31.8 s | 37.7 s |

For a question with an obvious tool group, focused tools were cheaper and faster in this small pilot. Category discovery worked and remains worth comparing against a much broader catalog, but that broader comparison has not yet been run. These single runs are qualitative observations, not model rankings or performance benchmarks.

The larger model also correctly rejected the disrupted CDS in both modes, citing the internal stops, trailing nucleotide and protein-reference mismatch. It did not invent the exact inserted base or its position. This gives four completed larger-model conversations across two fixtures. The reverse-strand fixture has passed native checks but has not yet been tested with a model.

These observations describe the earlier pilot, not the current tool interface. The current runner above uses the application harness directly; it does not retain a separate broad/focused conversation implementation. Subsequent comparisons should record the actual current request definitions and native results.

Local raw reports:

- `/big/temp/collagene2-llm-discovery-offline-20261205/native-baselines.json`
- `/big/temp/collagene2-llm-discovery-qwen38-20261205/forward_reference-focused.json`
- `/big/temp/collagene2-llm-discovery-qwen38-staged-20261205/forward_reference-staged.json`
- `/big/temp/collagene2-llm-discovery-qwen235-20261205/forward_reference-focused.json`
- `/big/temp/collagene2-llm-discovery-qwen235-20261205/forward_reference-staged.json`
- `/big/temp/collagene2-llm-discovery-qwen235-insertion-20261205/single_base_insertion-focused.json`
- `/big/temp/collagene2-llm-discovery-qwen235-insertion-20261205/single_base_insertion-staged.json`
