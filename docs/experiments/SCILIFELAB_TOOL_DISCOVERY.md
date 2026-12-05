# SciLifeLab tool-discovery pilot

This development experiment compares how to supply Collagene tools and current-plasmid context. It is separate from the application UI and does not access the lab database.

The Rust example is `crates/chat-host/examples/llm_context/main.rs`. It embeds the real MCP server in process and imports synthetic GenBank records. Native translation checks establish the expected findings before any model request. The model receives the question, current document reference and the relevant annotation index, but no expected answer or precomputed translation findings.

## Compared modes

| Mode | Initially advertised tools |
| --- | --- |
| `focused` | Six translation/sequence tools |
| `staged` | Only `discover_tools(category)`; choosing a category exposes its tools on the next request |
| `broad` | The union of inspection, translation, restriction and primer tools |

Categories are a static mapping: inspection, translation, restriction, primers and cloning. Discovery has no `task` argument and does no semantic routing. Categories replace each other. Every native call must have been advertised in the request that produced it; discovering a category cannot authorize additional calls bundled into that same response.

The full native catalog contains 256 tools and serializes to 1,797,866 JSON bytes. The focused set uses 9,213 bytes; the initial discovery definition uses 864 bytes. These are byte measurements, not token estimates. Reports also record the provider's token usage when returned.

## Fixtures and limits

Three fixtures cover an intact forward CDS, an intact reverse CDS and a one-base insertion that disrupts the CDS. The native engine checks translation, internal stops, trailing bases and agreement with the stored protein reference. These fixtures test sequence interpretation and tool use, not biological activity or cloning-planning quality.

Each conversation permits at most six model requests, eight tool calls per response, and 2,048 output tokens per request by default. Tool results have a 16 KiB context budget. Translation returns a compact card derived from the native detailed report, including stop and trailing-base findings that the ordinary MCP summary omits. Raw DNA and the entire tool catalog are not placed into the initial context.

## Running

Build the example with `cargo build -p collagene-chat-host --example llm_context`. Use the workstation's shared build/temp directories when running here.

First verify all native fixtures without contacting a model:

```sh
cargo run -p collagene-chat-host --example llm_context -- \
  --offline --out /path/to/new-offline-results
```

Then compare modes with an explicit available model ID:

```sh
cargo run -p collagene-chat-host --example llm_context -- \
  --model MODEL_ID \
  --cases forward_reference,single_base_insertion \
  --modes focused,staged \
  --out /path/to/new-model-results
```

`--models` lists model IDs. Authentication uses `SCILIFELAB_API_KEY`, or the existing private `~/scilifelab_api.txt` file. Credentials are not written into reports. The default endpoint is `https://openllm.scilifelab.se/api`; authenticated redirects are disabled.

Output directories must not already contain the report filenames: reports use exclusive creation. Each report includes the initial context, model configuration, prompt, tool calls/results, usage, answer or failure, and native expected findings for human review. Expected findings are stored after the conversation and never sent to the model. A failed conversation is recorded and stops that invocation; select another mode explicitly to inspect it independently.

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

The practical next steps are to compare discovery with the broad tool set, compare native retrieval with a compact factual card supplied upfront, and examine how to present coordinates and limit unsupported functional claims. Smaller-model tool argument failures need a focused interface experiment before interpreting them as a failure to reason about sequences.

Local raw reports:

- `/big/temp/collagene2-llm-discovery-offline-20261205/native-baselines.json`
- `/big/temp/collagene2-llm-discovery-qwen38-20261205/forward_reference-focused.json`
- `/big/temp/collagene2-llm-discovery-qwen38-staged-20261205/forward_reference-staged.json`
- `/big/temp/collagene2-llm-discovery-qwen235-20261205/forward_reference-focused.json`
- `/big/temp/collagene2-llm-discovery-qwen235-20261205/forward_reference-staged.json`
- `/big/temp/collagene2-llm-discovery-qwen235-insertion-20261205/single_base_insertion-focused.json`
- `/big/temp/collagene2-llm-discovery-qwen235-insertion-20261205/single_base_insertion-staged.json`
