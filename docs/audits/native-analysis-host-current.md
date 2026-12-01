# Native analysis boundary

The web client sends the existing CGQ/CGR scientific frames inside a small binary
session envelope. The HTTP endpoint is `/api/analysis`, with content type
`application/vnd.collagene.analysis`; Tauri accepts the identical envelope over raw
IPC. The envelope owns session lifecycle and retained artifact handles. Scientific
schemas remain owned by the core protocol.

Public selector metadata uses a separate `/api/metadata` GET and CMQ/CMR binary
envelope. Its immutable snapshot contains only antibody reference, restriction
enzyme, and ligation profile descriptors, capped at 1 MiB with a checked content
revision. It exposes no lab or document state, requires no scientific session,
and is installed before mounting the UI. Native descriptor generation happens
once on a bounded blocking lane; later reads share the cached frame. Desktop IPC
requires the existing live native window capability.

## Authority and bounds

- HTTP requires the existing library bearer credential, expected lab pin, and
  configured origin policy. Session ownership comes from the authenticated lab
  and member, never a request field.
- Tauri derives ownership from its live branded window capability. Generated
  saves use the existing export-directory capability and operation receipts.
- Scientific work runs on native blocking threads. At most two jobs run; closing
  a session suppresses its result while its actual running work retains admission.
  Close cannot universally interrupt an algorithm already executing.
- The host admits at most 32 sessions, 16 per owner; cumulative input is bounded
  at 256 MiB per session and 512 MiB total. It retains at most eight artifacts per
  session, 64 MiB per artifact, and 256 MiB of artifact bytes total.
- Sessions expire after five idle minutes. KeepAlive refreshes only existing
  sessions; it allocates no source and performs no scientific work. Closed nonce
  tombstones prevent queued work from reopening a cancelled session.
- Native execution, artifact admission, and artifact extraction catch panics so
  admission leases are released after native work actually returns.

## Generated files

PrepareArtifact admits explicit supported export jobs and validates their returned
scientific response and source/context pins before retaining output bytes. It
returns bounded filename, media type, length, content hash, and warnings. Genuine
scientific export failures retain a bounded explanatory message.

Library publication and import use the same authenticated session transport with
a separately framed library request. The native library owner computes selected
document closure, SBOL subset review, archive decoding, and merge validation.
Browser code handles source-bound receipts and review choices; it does not parse
the retained SBOL source or build publication archives.

The UI checks its existing source guard before saving. Browsers fetch the retained
bytes for download. Tauri commits the retained bytes directly through its permitted
export path, without transferring them through WASM. A stable operation ID and
identical commit request support receipt retries. Generation never saves a file
automatically. Session closure discards retained artifacts.

## Client receipts and native admission

Workspace receipt checks preserve bounds, content hashes, model/event identities,
history links, candidate shape, and attachment metadata. They do not replay opaque
archives or reconstruct scientific material. Native workspace admission retains
the full format and scientific record validators at execution/import/persistence
boundaries. Request framing and response receipt checks are distinct from those
native validators.

Implementation checks are recorded in the parent integration batch; this note is
an interface and ownership record, not a test result.

## Integrated delivery, 1 December 2026

The complete native-host batch is deployed at http://beagle:8082. Native, WASM and
Tauri compiler checks pass, along with50 focused native cases. These include the
six quantity-evidence cases, trace reverse-complement parity/stale-call checks,
and annotation raw-source/proposal tampering. The Rust layout audit reports
1,848 files in 344 directories, with no violations or size warnings.

The normal development frontend has one 78,750,635-byte WASM; the server's actual
gzip representation is 22,265,698 bytes. There is no scientific worker download.
The real-bundle staging gate confirms that full reference packs, ligation-source
spreadsheets and PDF fonts are absent. Generic external sequence imports and
trace reconstruction are native-only; browser edits use explicit typed receipts.
Native persistence and scientific execution retain full source admission.

Delivery verification used static asset validation, server startup/listening
metadata and public static HEAD requests. No browser automation was run.
