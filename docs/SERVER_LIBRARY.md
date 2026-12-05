# Native shared-library server

For installation, HTTPS on standard port 443, service startup and first login,
use the [lab/university server setup guide](LAB_SERVER_SETUP.md). This page is
the detailed configuration/API reference.

`collagene-server` hosts an immutable GUI asset snapshot and a same-origin binary
`POST /api/library` endpoint plus the retry-safe `POST /api/library/sync`
namespace. `POST /api/analysis` runs imports, exports and scientific calculations
using the same native Rust engine as the desktop application. Library operations
dispatch through `collagene-library-host` into
the embedded SQLite lab library. It does not start external scientific tools,
database executables or git processes. Static assets remain public; library
operations require an individual member credential.

Browser analyses use that same member login and require the selected lab pin.
Calculation sessions are isolated by lab, member and a random client session ID;
they close when their owning view is disposed and expire after five idle minutes.
The host runs at most two calculations concurrently, off the HTTP event loop.
Closing a session discards its results and retained files; an already running
calculation retains its capacity slot until it exits. Generated files stay native
until a browser download is requested. Tauri generates and saves files locally.
Neither host launches external scientific executables.

One configured lab is shared by registered accounts in `accounts.sqlite`.
Stable account IDs supply authorship; changing a username/display name does not
change identity. Reader accounts can browse, Contributor accounts can edit, and
Administrator accounts can manage users and moderation. Disabling an account or
changing its role is checked again before native dispatch.

Browser startup establishes an HttpOnly same-site session before opening the
workspace. Hiding the Library sidebar does not sign out. Reauthentication keeps unsaved
workflows mounted and refreshes the active workflow/protocol. Browser sessions
are not stored in scientific archives or exposed as JavaScript bearer values.
Native MCP/API clients can use revocable, labeled API keys belonging to a
registered account; each key is shown once when issued in the Users panel.

Tauri keeps its existing offline native-database path and explicit remote sync.
Credential-free remote bindings may be retained in workspace backups; passwords,
sessions and API keys must never be embedded in scientific files.

## Operator configuration

Initialize the lab, then create its first administrator. Put the initial password
in a private file rather than a command-line argument:

```sh
collagene-server init --storage-root /private/lab/database --lab-name "Example lab"
collagene-server create-admin --storage-root /private/lab/database \
  --username alice --display-name "Alice" --password-file /private/lab/password
collagene-server serve --config /private/lab/server.json
```

Put the server settings in `/private/lab/server.json`:

```json
{
  "storage_root": "./database",
  "lab_id": "lab-ID-PRINTED-BY-INIT",
  "assets": "/srv/collagene/static-snapshot",
  "bind": "127.0.0.1:8084",
  "origin": "http://127.0.0.1:8084",
  "max_concurrent": 2
}
```

Paths are relative to the JSON file's directory. Keep the configuration outside
static assets. `storage_root`, `lab_id`, `assets`, `bind` and `origin` are required;
optional settings are `max_concurrent`, `max_lab_bytes`, `mcp_storage_root`,
`oidc`, `saml`, `ldap`, `password_login`, `sso_only` and
`minimum_password_length` (default: 9 characters, configurable from 1 to 1024). Configure at most one
institutional provider. Unknown or duplicate fields are rejected. [Example configuration](../server.example.json).

`create-admin` works only for an empty account store. After that, administrators
create and manage users, change roles, reset passwords, link SSO identities and
issue/revoke account API keys through Settings → Users. Passwords are Argon2id
hashed; opaque session/API secrets are random and stored only as digests.
Browser login uses username/password or a configured identity provider. Account
administration rechecks the current administrator inside the write transaction.

For development, run `collagene-server serve --config server.json --development-no-auth`.
The valueless `--development-no-auth` flag is command-line only; JSON cannot disable
authentication. The browser
opens the configured lab directly, and actions use the explicit Development
administrator principal. Authentication remains enabled by default. This option
is trusted startup configuration, never a request parameter. It preserves
Host/Origin checks, expected lab pins and resource/filesystem limits. The public
8082 development preview uses this mode until the user asks to enable login.
Development links can use an IP literal, localhost or a different forwarded port
on the configured host. Browser Origin must exactly match the request Host and
port, using the configured scheme. Other DNS names, cross-origin requests and
wildcard CORS remain disallowed; authenticated deployments retain the exact
configured canonical origin.

For OIDC SSO, add an `oidc` object to the JSON file:

```json
"oidc": {
  "issuer": "https://identity.example",
  "client_id": "collagene",
  "client_secret_file": "./oidc-secret",
  "label": "Lab sign-in"
}
```

The callback is the configured canonical origin plus `/auth/oidc/callback`.
Register that exact URL with the provider. Public clients can omit the secret
file. HTTPS is required; `oidc.allow_loopback_http: true` is an explicit exception for
local loopback provider development. SSO uses state, nonce, PKCE and a private
browser-binding cookie. Only an already registered exact issuer/subject identity
can sign in; there is no auto-provisioning or email matching. Verified identity requests can
be approved in Settings → Access; signed-in users can explicitly link their own
SSO identity. A popup flow leaves
unsaved workflows in the main window intact.

The current plasmid-library SQLite schema is 2; the separate account store uses
schema 1. Earlier internal schemas are rejected without migration. Use an explicitly initialized current-schema storage area for cutover;
this code change does not modify any running service's existing storage.

The parent directory must exist. `init` creates the selected database directory
if absent, and prints the generated stable lab ID. Serving requires an existing
initialized database and the exact lab ID from trusted operator configuration.
The database filename is fixed to `library.sqlite` under that root. Root and
SQLite sidecar symlinks/non-regular files are rejected. There is no endpoint for
choosing paths, listing directories, or uploading arbitrary filesystem files.

Set `bind` to the listening IP and port, and `origin` to the exact public browser
address, including its scheme and port. The example uses `127.0.0.1:8084` with
origin `http://127.0.0.1:8084`. For example, behind
a TLS reverse proxy the operator would configure the public HTTPS origin and have
the proxy forward the original `Host` header. Forwarded identity/origin headers
are ignored. No deployment, firewall change or access-key publication happens
as a side effect of building this crate.

The source-independent `GET /api/metadata` catalog snapshot is public like the
GUI assets and loads on every listener hostname. It sends no CORS access grant
and contains no lab data. Canonical-origin checks still protect authenticated lab
and analysis APIs.

The server itself serves HTTP. Use a TLS reverse proxy for any non-loopback
access: a bearer key sent over unencrypted HTTP can be read in transit. Keep the
backend on a protected interface and configure normal proxy connection/header
limits. The canonical public origin is operator configuration; it is never
learned from a request.

On Unix the database directory must be owner-only (`0700` is appropriate), and
operator password/SSO-secret files must be owner-only (`0600`). Those files are
bounded and opened without following symlinks. On Windows protect the database
and private operator files with administrator-managed ACLs. Run under a restricted
service account. Static assets and managed data must remain separate trees.
The account store has its own current schema and is separate from the plasmid
library backup format.

## Binary API and authentication

Browser clients send the HttpOnly `collagene_session` cookie. Non-browser clients
send an account-owned `Authorization: Bearer <secret>` API key. Both use the same
current account authority; the server rejects multiple or conflicting credential
sources. Development mode explicitly admits requests without credentials.

Library requests use `application/vnd.collagene.library+postcard`. Account login,
session and user-administration actions use binary `POST /api/accounts/v1` with
`application/vnd.collagene.accounts+postcard`; no raw session token appears in
its response body. Successful login sets HttpOnly, SameSite=Lax, host-only cookies
with Secure on HTTPS. Logout revokes the session and expires the cookie. Password
hashing and account writes run off the HTTP event loop under a bounded permit.

Protected endpoints resolve current account authority before reading bodies and
again before native dispatch. `Host` must match the configured canonical origin;
`Origin`, when present, must match too. Foreign/null origins, duplicate credential
headers, unsupported media/encoding and query-string API requests are rejected.
No cross-origin access grants are added. Non-browser API clients can omit Origin
but still require the correct Host, database pin and current API key.

Every known lab context is also pinned with the
`X-Collagene-Expected-Lab: lab-…` request header. The header is an assertion about
the already selected startup database, never a namespace selector or permission.
After authentication and origin checks, a present malformed/duplicate pin returns
400 and a different lab returns 412 **before the body is polled**. Reusing an
individual credential while reconfiguring the server cannot redirect a pinned write
into another lab. The sync endpoint requires this header on every request
(missing means 428). V1 read/bootstrap requests may omit it to discover the
trusted lab context, but all eight v1 mutation operations require it before
dispatch; missing mutation pins return 428 without a database effect. V1 binary
frames and media types remain unchanged.

HTTP transport failures have generic bounded messages and meaningful statuses:
401 authentication, 403 origin or member write permission, 413 body size, 415 media type, 408 body timeout,
429 concurrent capacity, and 400 malformed framing. Successful transport returns
a typed binary envelope, including typed operation failures/conflicts and the
trusted lab context. Responses containing library information use `no-store`.
The service emits no request URLs, document names, payloads or bearer tokens to
logs. Startup messages contain only listener/lab/snapshot information.

Native validation and database operations run on Tokio's blocking pool under the
bounded library permit. A disconnected request does not release its permit while
its native task is still running. A mutex serializes this instance's database
handle, and SQLite provides transactional CAS protection across other handles.
Native processing is bounded by the protocol/core/archive limits and never calls
external software. There is no forced cancellation halfway through an atomic
write. If a client loses the connection while saving, retain local edits and
check the current remote head before retrying; do not assume failure means no
commit. In particular, v1 creation requests are not an idempotent job API; use the separate
retry-safe mutation namespace below for durable mutation IDs and receipt lookup.

The default maximum is two concurrent library requests, at most 65 MiB plus the
42-byte frame header per body, and 30 seconds to receive the body. Admission is
immediate: saturation returns 429 rather than building an unbounded queue.
In `server.json`, `max_concurrent` permits 1 through 16; raising it increases peak
native/archive memory use. `max_lab_bytes` sets the storage layer's retained-archive
quota (default 1 GiB, not preallocated). The `serve` command accepts these settings
through JSON, not individual command-line flags. See `LAB_LIBRARY_STORAGE.md` for other database
bounds, durability and backup requirements.

## Retry-safe mutation endpoint

`POST /api/library/sync` accepts only the separate
`application/vnd.collagene.library-sync+postcard` namespace and its checksummed
`CSQ`/`CSR` frames. The existing `/api/library` media type, frames and behavior
remain unchanged. Sending one namespace's frame or media type to the other
endpoint fails; neither route guesses a format.

Each sync request additionally carries `expected_lab` inside its checksummed
envelope. The server checks the borrowed frame prefix before decoding an archive,
and the native adapter independently checks it before any lookup, native review
or mutation. Header/body disagreement or a changed startup lab rejects the
operation without writing; response-context checks remain a final consistency
check rather than the first database-choice guard.

The sync route exposes only `Apply` and `Lookup`. An authenticated lab member
supplies a random mutation ID and an explicitly typed folder/document mutation.
A committed mutation and its exact receipt share one SQLite transaction. If its
response is lost, lookup or resubmission of the same ID/intent returns that
receipt without creating another document/revision. Reusing an ID with another
intent is rejected. CAS conflicts are durable rejections: retry returns the
original conflict snapshot even after the current head changes. Changed intent
or a deliberate retry after resolving a conflict requires a new mutation ID.

Receipt lookup happens before reconsidering a committed historical operation.
For new payload mutations the native adapter validates actual document bytes,
workspace pins and independently approved publication closure before executing
any database write. Malformed/unapproved native payloads return bounded failures
without storing a mutation receipt. It never accepts private checkpoints, local
repository scope creation, SQL, credentials or administration operations over
this endpoint. Both routes use the same trusted startup lab, header/origin
checks, body limits/timeouts and admission pool.

The shared admission lease follows both actual blocking work and the response's
`Bytes` backing allocation. Polling/dropping a response body does not free capacity
while a transport still holds one of its data frames, clones or slices. A slow
reader therefore cannot accumulate arbitrarily many large replies outside the
configured concurrent-request ceiling.

This endpoint provides a reliable remote mutation boundary. Full local/offline
repository synchronization, user-selected remotes and user-facing divergence
resolution remain separate layers; existing browser v1 saves do not silently
become a durable sync outbox.

## Archive publication and history

The native host validates `.cg2` document bytes and native workspace archives,
including the exact selected native document/revision/event. Workspace writes
must declare `DocumentClosure` and pass the server-owned, independently derived
publication closure check. It retains actual scientific ancestry and dependent
run/capsule evidence while rejecting unrelated documents, private later heads,
or unsupported graph-bearing sidecars. The server does not approve whatever
inventory a client sends, and never flattens history to a sequence-only document.

`ExplicitWholeWorkspace` on the wire does not itself authorize sharing everything;
this endpoint rejects it. A future explicit authenticated review interaction can
use the native host's separate trusted scope API. Current automatic publication
requires the exact approved document/dependency closure. Old native archives and
physical status labels do not create molecular authority: downstream reuse still
requires native origin reconstruction and verification.

## Immutable public assets

Startup snapshots only the explicitly selected compiled asset directory through
confined directory capabilities. File/subdirectory symlinks and special files
are rejected; hidden entries are not published. Limits are 4,096 files, 128 MiB
per file, 512 MiB total and 32 directory levels. These are bounds, not allocations.
An `index.html` is required. HTTP reads only in-memory bytes after startup; it
cannot read newly created files, directories, database records or arbitrary host
paths. Unknown, traversal/hidden and backslash paths return 404. Directory
listing and SPA fallback to unrelated paths are absent. Static methods are GET
and HEAD, with BLAKE3 ETags, no-cache revalidation, correct WASM/JS types and
`nosniff`/frame/referrer headers.

Deploy one fresh compiled frontend bundle, preserving its hashed JavaScript and
WASM paths. Scientific execution runs in the native server; current frontend
bundles contain no scientific worker assets. After an update that changes an
internal protocol, reload open tabs to use the matching frontend. The server
does not rewrite asset URLs or inspect current disk files on requests.

## Validation

`tests/router.rs` uses the in-process Axum router only, without binding a listener
or making application HTTP/browser checks. Fixtures cover authentication before
body polling, origin/host/content/body rejection, trusted lab binary dispatch and
CAS, precise archive closure versus unrelated/whole-workspace publication,
body-timeout/concurrency limits, immutable hashed assets and traversal handling,
private operator-file bounds/symlink refusal and current cookie/account admission. Native host/storage/sharing
fixtures separately exercise actual archived cloning evidence and restart history.
Additional sync router fixtures cover early authentication, namespace/media
separation, shared response admission, lost-reply lookup/replay, nonce mismatch,
exact CAS rejection replay, native payload rejection without a receipt and
history-preserving closure publication without unrelated-document exposure.

The expected-lab router fixture covers wrong/malformed/duplicate pre-body pins,
missing sync and every v1 mutation pin, unpinned read/bootstrap discovery,
contradictory sync envelope/header pins, absence of a receipt or data effect,
and successful writes under the same correct explicit lab pin.


## Human discussion endpoint

`POST /api/library/discussion` accepts only
`application/vnd.collagene.discussion+postcard`, with checked `CDQ`/`CDR` frames.
Discussion schema 2 rejects prior internal versions directly. Requests are at
most 16 KiB and responses at most 2 MiB. The expected-lab header
is required on every request, including identity lookup. The endpoint supports
`Identify`, revision-bound `List` and compare-and-append `Append`. Authenticated
author/role come only from the current registered-account authority. Appends include an
`expected_actor` consistency pin from the loaded review. It never grants identity
or permission: if current authentication resolves to another actor, the host
refuses the write before adding an event. Roles are always resolved afresh.

Responses retain request correlation, trusted lab/member context and typed
permission, missing-target, bound and generation-conflict failures. Appends bind
the exact target, action, author, role and next sequence; list responses bind exact
contiguous paging and generation. This is a human discussion API; it cannot grant
molecular verification or approval to a changed revision. [Discussion contract](LAB_COLLABORATION.md).

The binary SDK and native credential/permission fixtures are exercised without
HTTP or browser requests. Updated router fixtures are compiled; application HTTP
and graphical acceptance remain deferred until in-scope code is complete.
