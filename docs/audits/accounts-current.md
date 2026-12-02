# Accounts and development access — 2 December 2026

The server has one native account authority for password login, registered-identity
OIDC and account-owned API keys. Flat member-key configuration and its modules
were removed directly. Passwords use Argon2id with independent salts. Session/API
credentials are random, stored as digests, separated by kind and revocable. Browser
credentials stay in HttpOnly same-site cookies; source/scientific messages borrow
the confirmed application context without receiving the secret.

The Users panel creates accounts, changes roles, disables/re-enables users, resets
passwords, links exact issuer/subject identities and manages API keys. Native
transactions recheck administrator authority, generations and the last usable
administrator. An unlinked identity cannot provision or select a role. OIDC reuses
the local MIT inlogg flow with PKCE, browser binding, one-use state/nonce and native
signature/issuer/audience/expiry validation. Provider secrets remain native.

Development access is explicit with `--development-no-auth`; production defaults
require accounts. This workstation's previews must remain in development mode
until the user explicitly asks otherwise, as recorded in AGENTS.md. Both modes use
the configured lab database and retain origin, lab-pin and resource boundaries.
Tauri keeps its offline native path. No external scientific programs were added.

## Focused evidence

Native integration compilation and WASM checking pass. There are59 distinct
passing focused cases:14 native account/OIDC cases, one protocol case, four account
HTTP cases,25 router cases, one permission case, three CLI cases and11 hosted MCP
cases. Unchanged passing cases were reused after targeted fixture corrections.

The member-permission test retains its original name in the registered
`permissions` integration target. The two removed `members` cases tested the
superseded flat-key configuration; current account persistence, credential
separation/revocation and permissions have their own native/HTTP cases.

Independent parallel review found and resolved failed initial admission, last-admin
placeholders, malformed-cookie recovery, negative-session polling races, popup
lifetimes, callback redirect status/concurrency/cache policy and cookie forwarding
into MCP metadata. Browser self-administration updates local state before global
role changes can unmount its panel; own credential/role changes return to sign-in.

The restored MCP HTTP cases exposed stale fixture lab IDs and omitted routing
headers required by the installed SDK. Fixtures were corrected; production origin,
lab, authentication and protocol checks were retained.

The formatted layout audit passes with1,874 Rust files in348 directories and no
violations or size warnings. The normal frontend build, source-integrity and
native-payload/staging gates pass.

The disposable desktop-browser check passes password login/rejection, malformed
cookie recovery, HttpOnly cookie handling, user creation, role changes, explicit
SSO identity links, created-user login, reader UI permissions, own-password reset,
own-role revocation and reauthentication without a stuck panel. It also checks
sidebar/session lifetime, native import, automatic HiFi generation, protocol
preview/refresh and actual HTML/PDF downloads. A second fixture instance starts
with development access and opens its database/Users panel without credentials.
There were no application console errors. One selector-quoting error in the
temporary check helper was corrected without changing the staged application.

The matching frontend/backend is deployed at http://beagle:8082 with
`--development-no-auth`, preserving the existing lab database and operator paths.
Startup/socket, static identity/gzip and public binary account-configuration
checks pass. No production member credential was read or used, and no registered
user was invented for the development instance. The development WASM is80,468,649
bytes raw and22,672,865 bytes as actually served with gzip.

No live institutional identity provider has been configured or tested in this
batch. Native OIDC primitives and registered-identity lookup are covered by focused
cases; an operator must register/configure the real provider before enabling SSO.
Synthesis/mixed-preparation work remains a separately documented next phase.

## Development-host startup follow-up

The preview's no-auth option was active, but canonical hostname checks rejected
same-origin IP/localhost and forwarded-port access before account bootstrap.
The shared backend origin owner now accepts validated IP literals, localhost and
forwarded ports on the configured host in explicit development mode. Browser
Origin must match the request authority and configured scheme. Arbitrary DNS
names, foreign origins, null origins and malformed authorities remain rejected;
normal authenticated mode keeps the exact configured canonical origin.

The same policy covers account, library, analysis, source, sync and hosted MCP
admission. MCP's inner SDK filter defers to the validated outer development
policy, avoiding a second canonical-only rejection. Native compilation and20
affected focused cases pass, including actual MCP tools through both layers.
Existing scientific/browser code is unchanged; no frontend rebuild was needed.

The backend was updated on8082 with the same staged assets/database and
`--development-no-auth`. Live public Config/Session checks pass for beagle,
IPv4/IPv6 loopback and localhost with a forwarded port. Foreign-origin and
arbitrary-DNS checks still return403 with no CORS grant. No private lab documents,
user records or credentials were read for these live checks.
