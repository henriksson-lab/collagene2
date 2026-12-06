# SciLifeLab harness evaluation

`crates/chat-host/examples/llm_context/main.rs` runs the current application's
`Host::chat`, including its native session, compact tool interface and budget.
It does not access the lab database or implement a second conversation loop.
The dated pilot observations below remain historical evidence.

## Current interface and limits

Basic inspection tools are available from the first request. Discovery selects
an additional advanced group while retaining those basic tools. Rust binds the
current document and supplies routine limits/defaults; the model supplies the
query, feature or region. No `task` classifier or permissive old-argument decoder
is involved.

The harness permits up to eleven working provider requests and one answer-only
final request. One 240-second clock reserves its final 30 seconds for synthesis.
Native/discovery counters are distinct, with at most 48 total tool invocations,
eight requested calls per response and 2,048 output tokens per provider request.
Tool results are compact bounded cards; full native artifacts remain available
through explicit reads. Evidence and incompleteness survive finalization.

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
