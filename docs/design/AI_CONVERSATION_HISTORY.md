# AI conversation history

Current native storage and CLI design. This document contains no real prompts,
credentials, or plasmid data. Training recommendations below are external follow-up
work, not dependencies of the exporter.

## Purpose and current gap

Keep private server-side records so we can inspect why an assistant answered a
question, compare prompting approaches, and export a complete conversation for
qualitative evaluation. This is diagnostic storage, separate from the plasmid
library and its backups.

The current UI transcript is insufficient. It contains user questions and final
answers; tool-call display is a bounded summary. Discovery descriptions are
shortened for model context, and the UI intentionally omits schemas and clips
large results. Neither is a reliable record of what the model received.

There are two distinct levels to record:

- A **turn** is one user question and its final answer, failure, or cancellation.
- A **provider round** is one model request inside that turn. A turn can include
  several rounds, with native tool calls between them.

Currently every turn starts a fresh native session and tool catalog. Browser
history contains only user/assistant text. Earlier tool calls, results, and
category selections are not automatically included in the next question. A
model's later self-assessment therefore cannot establish which earlier tools
were used. Storing traces will make this inspectable; changing what is replayed
to the model is a separate prompting decision.

## Ownership and storage

The native `collagene-chat-history` crate uses the existing pinned
`rusqlite` dependency. It stores `<storage_root>/ai-history.sqlite` outside static
assets, separate from accounts, AI credentials, and the lab library.

Keep the schema small:

| Table | Contents |
| --- | --- |
| `story` | Server ID, authenticated owner ID, client conversation ID, creation and last activity times. Unique owner/client conversation pair. |
| `turn` | Story ID, start/end time, status, connection and model identity, document name/digest, selection and selected feature. |
| `event` | Turn ID, increasing sequence number, timestamp, event kind, and bounded JSON payload. |

Use foreign keys with cascading deletion and transactions for event ordering and
terminal status. Check the current SQLite schema version explicitly; reject
unsupported versions without migrations or fallback readers.

The chat UI generates a new random conversation ID on **New chat** or a source
change. Keep it across model changes. The server binds that identifier to the
current authenticated account; a client identifier cannot select another user's
records. The current chat protocol carries this conversation ID explicitly.

## What to record

Record actual data before the UI formatter, without changing analysis results or
model context:

1. Submitted turn: user question, submitted text history, source document and
   selection used for this turn. Retain the checked source snapshot in a bounded
   event so native results can be interpreted against the actual input.
2. The exact system prompt and initial document-context message.
3. Each provider request: the messages, advertised tool definitions and schemas,
   selected model, and generation parameters actually sent in that round.
4. Each parsed provider response, including returned model identity, tool calls,
   finish reason, usage when provided, and other returned model fields.
5. Each native tool invocation with provider-round and call IDs, its checked
   arguments, full chat-bounded result or error, and ordering. Include discovery results as received by the
   model rather than their UI summary.
6. Final answer, error, timeout, or cancellation.

Do not record authorization headers, cookies, API keys, account credentials, or
native configuration objects containing keys. Construct provider identity from
explicit non-secret fields. Capture HTTP status and a safe diagnostic for
provider failures; never dump credential-bearing HTTP headers into an error.

Current `provider_request` / `provider_response` events carry normalized exchange
format **1** for text and TRL export, independent of the model company's API.
Provider-specific continuation blocks stay out of those training messages.
Exact HTTP JSON/SSE results are retained separately as `wire_request`,
`wire_response` and `wire_error`, with configured credentials redacted.
Earlier provider-only envelopes remain available through raw JSONL export;
unsupported exchange versions are explicitly rejected for training export.

These are the actual bounded chat results, not unlimited underlying artifacts:
for example, if the chat harness rejects an oversized native result, record that
rejection. Do not silently substitute the underlying artifact for what the model
received. The UI's 4 KiB detail cap must not cap this trace.

## Recording and failure handling

A request-scoped append observer is attached to the existing native chat path. The
server supplies owner/story metadata; the host and provider emit typed events
at the point where context, requests, responses, and tool results are available.

Write events as they occur, not only after a successful answer. A turn recorder
marks an unfinished turn cancelled when its last recording handle is dropped. An orderly error
or timeout records its own status. On startup, mark leftover running turns
interrupted so process termination is visible. An export must distinguish these
partial traces from complete conversations.

Current fixed limits are 16 MiB per event, 64 MiB per turn, and 1 GiB of recorded
payload per database. JSON serialization is bounded before insertion. These
payload limits do not include SQLite's index/page/WAL overhead; compact explicitly
when reclaiming physical disk space. Existing chat limits remain authoritative.

If a recording limit or storage error is reached, preserve committed events,
mark the turn incomplete when storage permits, and warn the operator once. Do
not interrupt otherwise valid chat or clutter the chat UI. Diagnostics and
exports must not claim that a partial trace is complete.

**Do not automatically delete conversations by age.** Removal is an explicit
operator action. An optional configured retention policy can be added later.

## CLI

The server CLI provides:

```sh
collagene-server history-list --storage-root /srv/collagene --limit 50
collagene-server history-list --storage-root /srv/collagene --user USER_ID --model MODEL_ID
collagene-server history-show --storage-root /srv/collagene --story STORY_ID
collagene-server history-export --storage-root /srv/collagene --story STORY_ID --output /private/story.txt
collagene-server history-export --storage-root /srv/collagene --story STORY_ID --format jsonl --output /private/story.jsonl
collagene-server history-prune --storage-root /srv/collagene --older-than-days 90
collagene-server history-prune --storage-root /srv/collagene --older-than-days 90 --user USER_ID --compact
```

List output shows IDs, owner, Unix timestamps, models, matching turn counts,
active counts, and failed/partial counts. Owner, model, status and time filters are
supported; `--since` takes Unix seconds. Turn counts reflect the applied filters. The default show/export
format is readable text with ordered turns and tool activity. JSONL export is
optional for analysis scripts. Stream whole-story exports instead of loading the
whole database into memory; refuse to overwrite an existing export file.

Pruning removes complete matching stories transactionally, including their turns
and events. Exclude active stories and report the removed story/turn/event counts.
SQLite deletion alone does not necessarily reduce database or WAL file size.
Offer explicit checkpoint/compaction; document that `VACUUM` needs temporary disk
space and maintenance access, and must not race an active server writer.

## TRL tool-calling export

The database event format is independent of any trainer. `--format trl-sft`
exports JSONL examples for Hugging Face TRL. TRL accepts structured
conversations containing assistant `tool_calls`, tool-role responses, and a
`tools` column of function schemas. Its trainer also accepts conversational
prompt/completion pairs. [TRL SFT tool calling](https://huggingface.co/docs/trl/sft_trainer#tool-calling-with-sft),
[TRL dataset formats](https://huggingface.co/docs/trl/dataset_formats#tool-calling).

Command:

```sh
collagene-server history-export --storage-root /srv/collagene --story STORY_ID --format trl-sft --output /private/train.jsonl
```

Export one example per selected **provider round**. An optional
`--approved-rounds FILE` filter selects a manually curated subset. Use `prompt` for the exact
request message prefix, `completion` for its next assistant message, and `tools`
for the exact schemas advertised in that request. This matters because Collagene
changes the advertised category between rounds. Do not combine a whole story
with the union of every tool: that would teach from capabilities the model did
not have at that point. Do not invent earlier tool traces when the actual next
user turn contained only text history.

| Recorded data | Training export |
| --- | --- |
| Request `messages` | Ordered `prompt` messages, including the actual system prompt, document context and previous tool interactions present in that request. |
| Response assistant message | Single next-message `completion`, including its `tool_calls` when present. |
| Request `tools` | Full function names, descriptions and parameter JSON schemas; no UI description excerpts. |
| Assistant tool call | Preserve function name, call ID and argument values; convert the API's JSON-encoded argument string to a parsed object. |
| Tool message | Preserve role, response content and matching `tool_call_id`; retain the tool name when present. |
| Story/turn/round/model identity | Retained in the raw JSONL trace; export that beside the training dataset for provenance, without adding it to training prompts. |

Transformers expects structured function arguments rather than the API's encoded
string. Preserve call/result association and order, including multiple calls in
one assistant message. Validate the selected model's chat template, since call-ID
requirements vary. Retain the original trace for semantic comparison and reject
malformed arguments or unmatched results rather than guessing a repair.
[Transformers tool-use format](https://huggingface.co/docs/transformers/chat_extras).

The `messages` plus `tools` language-modeling form remains an option for a
reviewed episode whose tool set is fixed. It is not the default Collagene export:
per-round prompt/completion examples preserve the changing tool availability and
avoid repeatedly training on all earlier assistant messages in each prefix.

For per-round examples, use completion-only loss so prior messages and tool
results provide context rather than prediction targets. Assistant-only loss can
be combined with that setting. A full-conversation dataset needs assistant masks
from a suitable training chat template; check that tool calls are included and
tool responses excluded. [TRL loss configuration](https://huggingface.co/docs/trl/sft_trainer#train-on-completion-only),
[TRL training chat templates](https://huggingface.co/docs/trl/chat_templates).

The exporter validates roles, call/result associations, complete targets and
argument structure. Test a semantic round trip back to the recorded sequence,
including parallel calls and category changes. The exporter has no tokenizer or
trainer dependency. Inspect template rendering, loss masks and token limits later
in the external training/evaluation environment; these are not prerequisites for
exporting useful data. Do not silently truncate the source trace. Keep provider
reasoning fields in the private trace; their treatment as training targets needs
an explicit template and curation decision, not concatenation into answer text.

Recording a completed answer does **not** establish its quality. Exports are
available for selected stories/rounds without a separate approval workflow, with
the CLI reporting exported examples as unreviewed unless selected by the optional
curated-round filter. The filter itself does not verify biological correctness. Recommend human
review before positive SFT: assess factual claims, tool choice and any applicable
native verification. Do not treat successful HTTP completion as biological
verification. Keep known-bad Qwen replies as diagnostic examples, not implicit
positive labels. The optional approved-rounds filter can produce a curated
positive dataset. Structurally invalid or incomplete targets are rejected with
reasons; a valid unreviewed answer remains exportable.

Keep approval IDs and provenance beside the dataset, leave source events
unchanged, and report exported/rejected counts with reasons. Split train and
evaluation sets by story or source-document family so near-identical turns do not
leak between sets. Never upload a dataset automatically; these exports can contain
private plasmid sequences and lab conversations. The exporter introduces no
trainer, model downloads, or fine-tuning jobs.

## Privacy and acceptance

The storage directory is owner-only and the database and SQLite sidecars remain
private. Refuse symlinks or public/non-regular database paths. CLI exports use
private files by default. AI history is not part of the ordinary library-only
backup and must never be exposed as a static download.

Verify ordering, complete and cancelled turns, restart interruption, owner
separation, current-schema rejection, bounded events, recording failure,
credential exclusion, complete streamed exports, pruning, and physical-space
reclamation when explicitly requested. Use small fake provider/native events;
these storage tests do not require a live model.

User-facing history browsing, reopening chats, replaying historical tool state,
automatic prompt optimization, and model evaluation dashboards are outside this
batch. First make an accurate private trace and straightforward export/removal
commands.
