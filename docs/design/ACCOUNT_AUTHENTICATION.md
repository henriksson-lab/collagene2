# Accounts, browser sessions and institutional sign-in

Current design, updated 5 December 2026. Registered Collagene users remain the
source of access and roles. Password and institutional sign-in issue the same
first-party, revocable account session. A provider authenticating someone does
not register them or choose their Collagene role.

## Current institutional profiles and administration

The server selects one configured institutional provider: OIDC, SAML 2.0 or LDAP /
Active Directory. Settings → Access controls local-password and SSO-only policy;
provider metadata/endpoints, filesystem paths and secrets remain operator files.
The dedicated settings page replaces the former Users menu. User/role editing
and lab-wide usage are administrator-only; usage counts actual shared documents,
folders, revisions and retained archive bytes, not invented per-user ownership.

SSO-only mode requires browser OIDC/SAML and is enforced on native login paths;
it rejects local-password and direct-directory login. Changes must preserve an
enabled administrator linked to the configured provider. The operator's
`recover-login` command resets/enables an existing administrator and restores
password policy from a private operator password file. An explicit configuration
override must also be removed for recovery.

Verified SSO identities can be linked by the currently authenticated user or
submitted as short-lived requests for an administrator to link to a registered
account. Neither path auto-registers by email. Native identity checks, current
account state and generation/CAS remain authoritative.

SAML uses `saml-rs 0.7.0` with only its RustCrypto backend. Signed metadata is
pinned to an operator-provided certificate. SP-initiated Redirect/POST flows
require signed RSA/SHA-2 assertions, audience, destination/recipient, exact request
correlation, valid time bounds, browser binding and replay checks. Persistent
NameID is required and stored under a `saml:<IdP entity ID>` issuer namespace.
IdP-initiated login, signed SP requests, encrypted assertions and federated logout
are not claimed.
The test certificate/key are independently generated public fixtures, not real
institutional credentials. This has not been tested against a live university IdP.

LDAP uses `ldap3 0.12.1` with Rustls. Both browser HTTPS and directory LDAPS are
required. Bounded escaped lookup must return exactly one entry; empty passwords
are rejected and the user's bind must succeed. Identity is read as `entryUUID`
or Active Directory `objectGUID` after authentication, not inferred from a mutable
username/DN. No automatic directory-group role assignment is implemented.

The new direct dependencies are MIT or MIT/Apache-2.0; the selected XML signature
stack includes BSD-2-Clause libraries. Dependency licenses remain their own;
Collagene application code remains MIT. No external authentication/scientific
executables, C XML signature service or runtime shell process is introduced.

See the [lab/university installation guide](../LAB_SERVER_SETUP.md) for deployment,
provider files, account linking, HTTPS port 443, backups and recovery.

## Shared Rust reuse

The native OIDC flow adapts the user's shared MIT-licensed `inlogg` crate, already
used by boka/puzzla. Its authorization-code/PKCE, nonce and one-use pending-flow
pattern is retained. The local labmon OIDC owner also demonstrates why immutable
issuer/subject identifiers are preferable to an email identity.

The adaptation lives in `crates/accounts/src/oidc.rs`. No absolute filesystem
crate dependency or `sqlx` store is introduced. Existing Collagene account storage
owns registered users, identity links and opaque sessions. The `inlogg` manifest
declares MIT; its inspected local source has no separate copyright/license file.
The adaptation remains under this repository's MIT license. Development source:
`/home/mahogny/github/claude/inlogg`.

Changes from that shared flow are intentional: return verified issuer/subject,
add a separate browser-binding cookie, bound pending transactions and provider
responses, avoid provider error/secret disclosure, and refresh discovery/JWKS for
each completed login rather than requiring a restart after key rotation.

## Registered accounts only

Account administration explicitly links an enabled existing user to an exact
`(issuer, subject)` pair. A verified identity without such a link is refused.
Email, preferred username, display name, provider groups and email-domain matches
do not create or silently link users. OIDC requests only the standard `openid`
scope; display names and permissions come from the registered account.

Password sign-in and successful linked OIDC sign-in both call the native account
store and issue its same opaque session token in a host-only HttpOnly SameSite=Lax
cookie. The browser resumes the account through that cookie and does not receive
an institution's client secret or provider access/refresh tokens. Account disable,
password/session administration and role checks remain native account/server
responsibilities.

Development access is a separate explicit operator option. Authentication remains
**disabled on this workstation's previews until the user explicitly asks otherwise**. Absence of
OIDC configuration never enables an authentication bypass.

## Operator setup

Configure a single trusted issuer, client ID and optional client-secret file.
The server derives the fixed redirect URL from its canonical origin plus
`/auth/oidc/callback`; register that exact callback at the provider. No callback
or post-login destination comes from a browser-supplied return URL.

The integration contract is:

- `Provider::discover(Config)` validates and discovers before server startup.
- `Provider::begin()` returns an authorization URL and separate browser binding.
- `Provider::complete(state, code, browser_binding)` returns a verified identity.
- `Provider::cancel(state, browser_binding)` consumes a provider-error callback.

`Config` contains issuer, client ID, optional secret, fixed callback and an
explicit loopback-HTTP development flag. It has no Debug/serialization output.
The HTTP owner reads the optional secret from an owner-protected file, rather
than an argument, browser field, scientific archive or log. Public deployment
uses HTTPS. The development exception permits HTTP only on literal loopback
addresses or localhost; it never permits public HTTP, including a workstation
hostname such as beagle.

`GET /auth/oidc/start` redirects to the configured provider and sets the temporary
browser binding as a host-only HttpOnly SameSite=Lax cookie scoped to `/auth/oidc`,
with a ten-minute maximum age and Secure on HTTPS. The callback validates it,
clears it, performs exact registered-account lookup and sets the ordinary account
session cookie. Provider denial or invalid/expired/replayed callback does not log
anyone in. Responses must not cache callback data, and access logs must omit its
code/state query. Completion redirects to the fixed `/auth/oidc/complete` page.

The browser opens OIDC in a separate sign-in window and observes the first-party
Session endpoint. Successful sign-in closes that window and resumes the existing
workspace; neither password nor SSO reauthentication unloads unsaved workflow tabs.
Each popup attempt has a lifetime generation, so a response from an earlier
attempt cannot close a newer one. A closed window gets a final session check.
Negative Session responses never set or clear cookies: an older polling response
must not erase a cookie just issued by the callback. Explicit Logout clears it.

## Native flow constraints

The OIDC library performs authorization-code exchange with S256 PKCE and verifies
ID-token signatures against JWKS, configured issuer, client audience, expiry and
the original nonce. The owner additionally rejects a future issue time beyond a
small clock tolerance and checks the access-token hash when supplied. No userinfo
or provider group lookup is used to grant access.

Pending transactions use independently generated256-bit state, nonce and browser
binding. Only the binding's cryptographic digest is retained; digest equality is
constant time. The server atomically consumes a matching transaction before any
exchange, so concurrent callbacks cannot both succeed. A wrong browser cannot
consume another browser's transaction. Transactions expire after ten minutes;
the in-memory map admits at most1,024 and reclaims expired entries. A server
restart requires restarting unfinished sign-ins; registered accounts and existing
account sessions use their persistent store. This pending owner is for one server
instance; distributing callbacks across replicas requires an explicitly shared
transaction owner, not a fallback or unverified callback.

Discovery, JWKS and token HTTP requests reject redirects and non-HTTPS endpoints,
subject to the explicit loopback development exception. Requests have a five-second
connect and twenty-second total deadline. Responses are streamed with a1 MiB cap.
Provider/configuration inputs and authorization codes have separate bounds. Errors
are coarse and contain no provider response, authorization code, secret or token.

Focused module cases cover one-use and browser binding, expiration, concurrent
callbacks, abandoned-flow bounds, configured endpoints, and real authorization
request PKCE/nonce separation. Parent integration owns compilation and HTTP/store
checks; live institutional-provider acceptance requires an actual configured IdP.
The module does not claim that those provider credentials have been configured or
that an external provider login has been exercised during this change.

References: [openidconnect4 authorization-code/PKCE API](https://docs.rs/openidconnect/4.0.1/openidconnect/),
[ID-token verifier](https://docs.rs/openidconnect/4.0.1/openidconnect/struct.IdTokenVerifier.html).
