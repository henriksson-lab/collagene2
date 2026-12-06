# Bounded desktop repository IPC

`collagene-desktop-protocol` defines the raw byte contract for one desktop
`collagene_rpc` command. The browser supplies a `Uint8Array`; the native host
returns a checked binary response. Scientific core data continues to use its
existing native document/workspace formats. No JSON integer-array transport,
filesystem path, actor claim, window credential or network command is introduced.

The trusted host supplies window access, the owned repository/profile root and
the local library scope out of band. Bootstrap returns view preferences and an optional genuine host-derived
`LabContext`, together with catalog availability. Supplying an identifier in a
request does not grant access. This
crate is portable Rust/serde and contains no Tauri, SQLite, native filesystem,
HTTP or external-program dependency.

## Frame and resource bounds

Frames use a separate namespace from browser/server library and sync traffic:

| Bytes | Meaning |
| --- | --- |
| 0–3 | `DTQ\0` request or `DTR\0` response |
| 4–5 | little-endian schema, current **7** |
| 6–9 | little-endian payload length |
| 10–41 | BLAKE3 of postcard payload bytes |
| 42 onward | postcard payload, with no trailing data |

Only the current schema is accepted. Commands and replies share this schema;
unsupported development versions are rejected. Response encoding binds the
exchange and operation IDs to the actual request.

The request payload limit is 66 MiB. Responses are limited to 65 MiB and view
preferences to 1,024 bytes. Custom bounded byte,
string and collection DTOs are reused from the library protocol. Framing,
version, direction, declared length, checksum and complete consumption are checked
before a typed request is executed. Byte integrity does not establish native
scientific correctness or material authority.

`RequestEnvelope { request_id, operation_id, command }` uses a nonzero exchange ID
and an `op-` plus 32 lowercase-hex-digit operation ID. Responses bind both fields.
The host scopes operation IDs to its actual window capability, never to a
window/actor assertion accepted from the byte body.

## Commands

- `Bootstrap`: local library context, catalog availability and view preferences.
- `Library`: bounded local folder/document requests, including record imports and
  revision saves. They target the host's owned repository, not a caller-selected
  database. Durable native operation receipts make exact write retries idempotent.
- `ReadPreferences`/`SavePreferences`: independent bounded preferences version/CAS.
- `Cancel`/`OperationStatus`: window-scoped operation control; no data/profile
  selector or unrestricted host command is carried.

Preferences have their own `{version, bytes}` and compare-and-swap precondition.
An uninitialized preference value has no version and empty bytes; explicit
clearing can produce a versioned empty value. A conflict returns the current
preference metadata rather than overwriting another window's settings.

There are no automatic whole-workspace save or previous-slot recovery commands.
Explicit workspace files remain supported by the native archive services. The
frontend pending queue stores prepared individual record mutations, not sessions.

Local library replies retain ordinary document/folder IDs, archive descriptors,
revision parents, metadata generations and page snapshots.

## Cancellation and commit linearization

States are `Unknown`, `Queued`, `Running`, `CancelRequested`, `Committing`,
`Completed`, `Cancelled` and `Failed`. The native host owns transitions and the
atomic boundary before a durable write. A cancel arriving after that boundary
cannot truthfully undo the write: its acknowledgment reports Committing or
Completed. `Success::Cancelled` is a cancellation-request acknowledgment whose
**status** must be inspected; it is not a boolean assertion that work was undone.
The protocol rejects an acknowledgment that labels an unchanged Running/Queued
operation as an accepted cancellation.

The host can create a Cancelled tombstone for an unknown operation ID so a queued
job that has not registered yet cannot subsequently begin. Completed IDs are not
permission to rerun mutations. These are in-process window-scoped controls, not
durable remote mutation receipts or scientific verification.

`decode_control` is a deliberately narrow fast path. It checks the request
namespace/version/exact declared size and borrows only the exchange ID, operation
ID and command tag. For normal jobs it returns `None` immediately, without
decoding/allocating a possible large record payload or hashing that entire body.
**None is not normal-request validation**: the ordinary host path must still call
`decode_request`, which verifies the full checksum and payload before execution.

For Cancel/Status tags the complete frame must be at most 1 KiB. Its checksum and
full typed command are verified before `Some(ControlRequest)` is returned. This
lets native control dispatch run before the ordinary native host mutex while
preserving all validation required to perform a control action.

## Native and security boundary

Only the actual native host can bind a message to WindowAccess and its configured
profile. Native document/archive loaders still check formats, expansion limits,
exact history/events and source ancestry. Imported metadata, operation status,
hashes and IPC success do not bootstrap reusable physical material. Record payloads
and explicit imported archives require the corresponding native loaders.

Failures distinguish bounded public Invalid messages, preference conflicts, cancellation, service unavailability and typed local library failures.
They carry no raw database errors, paths, authentication material or arbitrary
host execution instructions. Preferences are a small opaque view-data payload,
not a replacement for native archives or a credential storage API.

## Source fixtures and integration status

Fixtures cover frame namespace/version/length/checksum rejection, preference CAS,
cancellation at Committing, small-control limits, hostile identifiers and exact
library reply/operation binding. The coordinated native/WASM checks and installed
GUI review are recorded separately; this document does not establish acceptance
of the per-record autosave integration.

## Saved catalog backup lane

`CatalogBackup::{Create,List,Verify,RestoreCopy}` uses only managed operation IDs,
selected archive hashes and typed receipt/page metadata. No archive bytes or
paths cross this lane. Requests are capped at 16 KiB and responses at 256 KiB.
The native shell dispatches it through a separate service/mutex and admission
lease, preserving priority access to cancellation/status and independent editor
working-file operations. Admission hints never replace complete frame validation.

Restore creates a new managed recovery copy after an exact archive-hash check;
it never overwrites the active catalog or editor autosave. Cached success replies
revalidate selected disk evidence, and durable operation intents preserve exact
retry identity across process restarts. Listings describe owned records, not a
new full cryptographic verification of every historical archive. See
[service and filesystem contract](DESKTOP_CATALOG_BACKUP.md) and
[controls](NATIVE_CATALOG_BACKUP_CONTROLS.md).
