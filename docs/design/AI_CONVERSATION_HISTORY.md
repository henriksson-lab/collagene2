# AI conversation history

Proposed next implementation batch. This document contains no real prompts,
credentials, or plasmid data. It does not change the running chat system.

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

Use one native `collagene-chat-history` crate with the existing pinned
`rusqlite` dependency. Store `<storage_root>/ai-history.sqlite` outside static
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
records. This requires one direct update to the current chat protocol after the
model-selection batch is complete.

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
5. Each native tool invocation and its checked arguments, full chat-bounded
   result or error, and ordering. Include discovery results as received by the
   model rather than their UI summary.
6. Final answer, error, timeout, or cancellation.

Do not record authorization headers, cookies, API keys, account credentials, or
native configuration objects containing keys. Construct provider identity from
explicit non-secret fields. Capture HTTP status and a safe diagnostic for
provider failures; never dump credential-bearing HTTP headers into an error.

These are the actual bounded chat results, not unlimited underlying artifacts:
for example, if the chat harness rejects an oversized native result, record that
rejection. Do not silently substitute the underlying artifact for what the model
received. The UI's 4 KiB detail cap must not cap this trace.

## Recording and failure handling

Add a request-scoped append observer to the existing native chat path. The
server supplies owner/story metadata; the host and provider emit typed events
at the point where context, requests, responses, and tool results are available.
Keep one current chat implementation and update callers directly.

Write events as they occur, not only after a successful answer. A turn recorder
marks an unfinished turn cancelled when its future is dropped. An orderly error
or timeout records its own status. On startup, mark leftover running turns
interrupted so process termination is visible. An export must distinguish these
partial traces from complete conversations.

Bound individual events, turns, and total recorded payload. Initial proposed
ceilings are 16 MiB per event, 64 MiB per turn, and 1 GiB per database of trace
payload; make the database allowance configurable. Check bounds before
allocation/insertion. Existing chat limits remain authoritative.

If a recording limit or storage error is reached, preserve committed events,
mark the turn incomplete when storage permits, and warn the operator once. Do
not interrupt otherwise valid chat or clutter the chat UI. Diagnostics and
exports must not claim that a partial trace is complete.

**Do not automatically delete conversations by age.** Removal is an explicit
operator action. An optional configured retention policy can be added later.

## CLI

Use the existing server CLI style. These commands are proposed, not available in
the current binary:

```sh
collagene-server history-list --storage-root /srv/collagene --limit 50
collagene-server history-list --storage-root /srv/collagene --user USER_ID --model MODEL_ID
collagene-server history-show --storage-root /srv/collagene --story STORY_ID
collagene-server history-export --storage-root /srv/collagene --story STORY_ID --output /private/story.txt
collagene-server history-export --storage-root /srv/collagene --story STORY_ID --format jsonl --output /private/story.jsonl
collagene-server history-prune --storage-root /srv/collagene --older-than-days 90
collagene-server history-prune --storage-root /srv/collagene --older-than-days 90 --user USER_ID --compact
```

List output shows IDs, owner, dates, model, number of turns, and completion
status. Support owner, model, status, and time filters. The default show/export
format is readable text with ordered turns and tool activity. JSONL export is
optional for analysis scripts. Stream whole-story exports instead of loading the
whole database into memory; refuse to overwrite an existing export file.

Pruning removes complete matching stories transactionally, including their turns
and events. Exclude active stories and report the removed story/turn/event counts.
SQLite deletion alone does not necessarily reduce database or WAL file size.
Offer explicit checkpoint/compaction; document that `VACUUM` needs temporary disk
space and maintenance access, and must not race an active server writer.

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
