# Install Collagene for a lab or university

This guide sets up a shared server at **https://collagene.example.edu**, using
standard HTTPS port **443**. People open that address in their browser; they do
not install Rust, configure a database, or enter a port number. Replace the
example hostname with your institution's assigned hostname throughout.

For one person working offline, use the [desktop downloads](https://github.com/henriksson-lab/collagene2/releases/latest)
instead. The desktop executable opens the GUI; it is not the server executable.

## What to ask IT for

- A Linux host or VM, persistent local storage, a DNS name and an HTTPS certificate.
- Permission to run one service and an HTTPS reverse proxy. The commands below use
  Debian/Ubuntu, systemd and nginx; equivalent institutional hosting is fine.
- For institutional login, an application registration and its supported protocol.
  Ask for OpenID Connect first; SAML and LDAP/Active Directory are separate options.
- A backup destination outside the server's own disk and a restore procedure.

Start with one server process and its local SQLite database. Do not put SQLite
files on a shared network filesystem or run independent replicas against them.
Capacity depends on sequence sizes and concurrent scientific work; the example
starts with two admitted library requests and a 1 GiB retained-archive quota.
That quota is a configurable limit, not preallocated disk space.

## 1. Build the server and interface

On Debian/Ubuntu, install the build tools first:

```sh
sudo apt-get update
sudo apt-get install -y build-essential pkg-config git ca-certificates
```

With Rust installed on the build host, check out the version you intend to deploy:

```sh
git clone https://github.com/henriksson-lab/collagene2.git
cd collagene2
git checkout main
rustup target add wasm32-unknown-unknown
cargo install trunk --version 0.21.14 --locked
cargo fetch --locked
trunk build --offline
cargo build --locked --release -p collagene-server
```

The outputs are `target/release/collagene-server` and the complete `dist/`
directory. Deploy these from the **same source version**. A Linux server build
should target the Linux distribution/architecture on which it will run.
No external scientific programs or separate database server are required.

This example builds the current development branch. To deploy a chosen release,
substitute its tag for `main`; record `git rev-parse HEAD` for your installation.
Keep the server and frontend on that same revision. The application rejects obsolete internal formats;
current development releases do not promise automatic internal-data migration.

## 2. Create a service account and private data directory

The server should not run as root. As an administrator:

```sh
sudo useradd --system --home-dir /var/lib/collagene --shell /usr/sbin/nologin collagene
sudo install -d -o collagene -g collagene -m 0700 /var/lib/collagene
sudo install -d -o root -g collagene -m 0750 /etc/collagene
sudo install -d -o root -g root -m 0755 /opt/collagene
sudo install -m 0755 target/release/collagene-server /opt/collagene/collagene-server
sudo cp -R dist /opt/collagene/dist
sudo chown -R root:root /opt/collagene/dist
```

Keep `/opt/collagene/dist` separate from data, passwords and configuration. It is
served publicly. `/var/lib/collagene` must be on persistent storage, not a
container's disposable writable layer or a temporary directory.

## 3. Initialize the lab and first administrator

```sh
sudo -u collagene /opt/collagene/collagene-server init \
  --storage-root /var/lib/collagene/database --lab-name "Example lab"
```

Record the printed **lab ID**. Use it unchanged in the configuration below.

Passwords require at least 9 characters by default. Set `"minimum_password_length": 12`
in `server.json`, for example, to require longer passwords for accounts created or
reset through the server. Existing passwords remain valid.

Create the first administrator with a password held in a private temporary file.
The following opens a shell as the service account and reads the password without
echoing it or putting it in the command line:

```sh
sudo -u collagene bash
umask 077
read -rsp 'Initial administrator password: ' initial_password; echo
printf '%s' "$initial_password" > /var/lib/collagene/bootstrap-password
unset initial_password
/opt/collagene/collagene-server create-admin \
  --storage-root /var/lib/collagene/database \
  --username labadmin --display-name "Lab administrator" \
  --password-file /var/lib/collagene/bootstrap-password
rm /var/lib/collagene/bootstrap-password
exit
```

`create-admin` initializes an empty account store; it is not a way to overwrite an
existing administrator. Once signed in, administrators manage registered users
and their Reader, Contributor or Administrator roles in the application.

## 4. Configure the public address

Create `/etc/collagene/server.json`, substituting the recorded lab ID:

```json
{
  "storage_root": "/var/lib/collagene/database",
  "lab_id": "lab-ID-PRINTED-BY-INIT",
  "assets": "/opt/collagene/dist",
  "bind": "127.0.0.1:8082",
  "origin": "https://collagene.example.edu",
  "max_concurrent": 2,
  "max_lab_bytes": 1073741824
}
```

```sh
sudo chown root:collagene /etc/collagene/server.json
sudo chmod 0640 /etc/collagene/server.json
```

`bind` is a private backend listener. `origin` is the address people actually
visit: HTTPS on standard port 443, with **no `:8082` suffix**. The proxy must
preserve that public Host header. A hostname change requires updating both the
proxy and this setting, and the SSO callback registration if enabled.

Authentication is enabled by default. **Do not add `--development-no-auth`** to
an institutional service. That flag is solely for intentionally unauthenticated
development previews.

## 5. Run it as a service

Create `/etc/systemd/system/collagene.service`:

```ini
[Unit]
Description=Collagene shared cloning workspace
After=network-online.target
Wants=network-online.target

[Service]
Type=simple
User=collagene
Group=collagene
WorkingDirectory=/var/lib/collagene
ExecStart=/opt/collagene/collagene-server serve --config /etc/collagene/server.json
Restart=on-failure
RestartSec=5
UMask=0077
NoNewPrivileges=true
PrivateTmp=true
ProtectSystem=strict
ProtectHome=true
ReadWritePaths=/var/lib/collagene

[Install]
WantedBy=multi-user.target
```

```sh
sudo systemctl daemon-reload
sudo systemctl enable --now collagene
sudo systemctl status collagene
```

Use `journalctl -u collagene` for startup diagnostics. The service needs outbound
HTTPS for URL imports and configured SSO providers. Its private storage path is
the only writable application area in this example.

## 6. Put HTTPS on port 443 in front

Ask IT to provide the certificate and key paths; the placeholders below are not
certificate files created by Collagene. With nginx installed, use a server block
such as:

```nginx
server {
    listen 80;
    server_name collagene.example.edu;
    return 301 https://collagene.example.edu$request_uri;
}

server {
    listen 443 ssl;
    server_name collagene.example.edu;
    ssl_certificate /etc/ssl/collagene/fullchain.pem;
    ssl_certificate_key /etc/ssl/collagene/privkey.pem;

    client_max_body_size 130m;

    location / {
        proxy_pass http://127.0.0.1:8082;
        proxy_set_header Host $http_host;
        proxy_set_header X-Forwarded-Proto https;
        proxy_read_timeout 300s;
        proxy_buffering off;
        # Do not log SSO callback query strings containing codes or state.
        access_log off;
    }
}
```

```sh
sudo nginx -t
sudo systemctl reload nginx
```

Open public ports 443 and, if using the HTTP redirect, 80 in the institutional
firewall. Keep 8082 bound to localhost; it does not need a public firewall rule.
Collagene uses the configured canonical origin rather than trusting forwarded
identity headers. Do not place an independent identity-header bypass in front of
it. If IT already runs a reverse proxy, give them the public hostname, private
upstream and Host-header requirements instead of installing a second proxy.

## 7. Sign in and admit lab members

Visit **https://collagene.example.edu** and sign in as the initial administrator.
Create a second administrator for recovery, then create accounts with the least
role needed: Reader for viewing, Contributor for plasmid work, Administrator for
access/server management. A successful institutional authentication does not by
itself grant access to this lab.

For an API or desktop remote connection, issue an account-owned, revocable API
key in the application and use the same public HTTPS address. Do not share the
administrator's password or one API key among the whole lab. The desktop app can
also work entirely offline and synchronize explicitly with a configured lab.

## Institutional sign-in

Before enabling an identity provider, agree with IT on stable user identifiers,
who admits users and how disabled institutional accounts lose access. Provider
email/display names are not reliable substitutes for immutable identities.

### OpenID Connect

Ask IT for the issuer URL, client ID and, for a confidential client, its secret.
Register this exact redirect URL:

```text
https://collagene.example.edu/auth/oidc/callback
```

Store the secret in `/etc/collagene/oidc-secret`, readable by the service account
only, and add this object to `server.json`:

```json
"oidc": {
  "issuer": "https://identity.example.edu/realms/university",
  "client_id": "collagene",
  "client_secret_file": "/etc/collagene/oidc-secret",
  "label": "University sign-in"
}
```

The object belongs alongside the other JSON properties, with the appropriate
comma. Restart Collagene after changing file-owned provider settings. Discovery
must be reachable over HTTPS. MFA and institutional login policy belong at the
identity provider; Collagene still controls registered lab accounts and roles.

Choose **one** institutional provider: OIDC, SAML or LDAP. Configure and test it
while local password login is still enabled. Provider changes are trusted
operator configuration, not arbitrary URL/path fields editable by lab members.

### Link people without copying identity IDs

An already registered user can sign in normally, open the top-right Collagene
account menu, choose **Settings → Access → Link my SSO account**, and authenticate
at the institution. This links that verified identity to their own current
account. It does not choose a different account by matching an email address.

For someone who cannot sign in locally, create their registered Collagene account
first. Have them try institutional login. Their verified identity appears under
**Settings → Access → Verified SSO account requests** for an administrator to
select the correct registered user and approve. Have the user try login again.
Requests expire, and restarting the server discards unfinished requests; no
access is granted until approval. LDAP also uses this registered-identity approval
route after a successful directory authentication.

### Require SSO

After linking and testing at least one enabled administrator with the configured
OIDC/SAML provider, enable **Require SSO** in Settings → Access. The server then
rejects local-password and direct-directory login, rather than merely hiding
those buttons. LDAP-only deployments cannot enable browser SSO-only mode.

For operator-controlled enforcement, `server.json` also accepts `sso_only: true`.
Do not enable it before linking an administrator. The separate `password_login`
setting controls local Collagene password login; disabling that alone is not the
same as requiring browser SSO. Account API keys remain independently revocable.

For recovery, stop the service and remove a forced `sso_only: true` or
`password_login: false` override from its configuration. Prepare an owner-only
password file as in step 3, then run:

```sh
sudo -u collagene /opt/collagene/collagene-server recover-login \
  --storage-root /var/lib/collagene/database --username labadmin \
  --password-file /var/lib/collagene/recovery-password
sudo rm /var/lib/collagene/recovery-password
sudo systemctl start collagene
```

This trusted local operator command restores local-password policy and resets/
enables the specified existing administrator. It does not create an arbitrary
new account or grant access from a remote request. Resume the intended policy
after repair and test institutional administrator login before requiring SSO again.

### SAML 2.0

Ask IT for the IdP entity ID, signed IdP metadata XML, and the trusted certificate
used to sign that metadata. Obtain the certificate through IT's trusted channel,
not from the sign-in response you are trying to validate. Put the files outside
static assets, readable by the service account only.

Replace the OIDC object with:

```json
"saml": {
  "idp_entity_id": "https://identity.example.edu/idp",
  "metadata_file": "/etc/collagene/idp-metadata.xml",
  "metadata_signing_certificate_file": "/etc/collagene/idp-metadata-signing.pem",
  "label": "University sign-in"
}
```

Give IT these service-provider endpoints:

| Setting | Value for this example |
| --- | --- |
| Entity ID / metadata | `https://collagene.example.edu/auth/saml/metadata` |
| Assertion consumer callback | `https://collagene.example.edu/auth/saml/callback` |
| Sign-in flow | SP-initiated unsigned Redirect request, POST response |
| User identity | Persistent NameID |
| Assertions | Signed with the configured trusted IdP keys; RSA/SHA-2 profile |

This is a specific supported SAML profile. IdP-initiated login, signed SP authentication requests, encrypted
assertions and sign-out federation are not supported by this profile. If an institution requires a
different profile, use an existing OIDC broker or arrange that extension before
switching off the working login method. Keep the metadata/certificate pin updated
through an operator-reviewed change when IT rotates keys.

### LDAP / Active Directory

Use an LDAPS endpoint with a certificate trusted by the server, a bounded search
base, and stable entry identities. The browser also connects to Collagene over
HTTPS. Do not send directory passwords to an HTTP deployment.

For LDAP:

```json
"ldap": {
  "url": "ldaps://directory.example.edu:636",
  "search_base": "ou=people,dc=example,dc=edu",
  "username_attribute": "uid",
  "identity_attribute": "entryUUID",
  "service_bind_dn": "uid=collagene-reader,ou=services,dc=example,dc=edu",
  "service_bind_password_file": "/etc/collagene/directory-password",
  "label": "University directory"
}
```

For Active Directory, IT will normally choose `sAMAccountName` or
`userPrincipalName` as the username attribute and **`objectGUID`** as the identity
attribute. LDAP normally uses **`entryUUID`**. Renaming a user must not silently
transfer their Collagene access to another directory entry with a recycled name.
The optional service account should have only the lookup permissions needed; if
the directory permits anonymous lookup, omit both service-bind properties.

Collagene searches for one entry, authenticates it and reads its stable identifier.
Directory membership does not automatically create a lab account or assign a
role. An administrator approves the verified identity's link to a registered
user. Automatic LDAP group-to-role provisioning is not implemented.

OIDC is available in Microsoft Entra ID. Keycloak can broker SAML providers or
LDAP/Active Directory directories and expose OIDC to an application; an existing
institutional broker may be the simplest deployment even when direct methods
are available. [Microsoft OIDC](https://learn.microsoft.com/en-us/entra/identity-platform/v2-protocols-oidc),
[Keycloak identity brokering and user federation](https://www.keycloak.org/docs/latest/server_admin/index.html).

## Back up before inviting users and before updates

Plasmids/folders/revisions live in `database/library.sqlite`; registered accounts,
identity links and credentials live separately in `database/accounts.sqlite`.
Live authentication policy is in `database/accounts.authentication.json`.
Backing up just one does not back up the entire service. Keep configuration and
provider-secret files privately backed up too; they do not belong in plasmid
exports. Avoid copying a live SQLite database without its transaction state.

The native lab backup command creates and verifies a consistent library snapshot:

```sh
sudo -u collagene /opt/collagene/collagene-server backup \
  --storage-root /var/lib/collagene/database --lab-id lab-YOUR-LAB-ID --backup-id before_update
sudo -u collagene /opt/collagene/collagene-server verify-backup \
  --storage-root /var/lib/collagene/database --lab-id lab-YOUR-LAB-ID --backup-id before_update
```

For a full-service filesystem backup, stop the service first and include both
SQLite files and any sidecars, configuration and private provider secrets. Have
IT copy that consistent set to protected backup storage, then restart the
service. This avoids treating the library-only archive as an account backup.
See [library backup and restore](LAB_LIBRARY_BACKUP.md). Test recovery into a
separate directory before relying on backups; do not overwrite a live database.

## Optional AI chat

Users can edit **Your planning instructions** in **Settings → AI**, or reset them
to the default. These personal instructions favour simple practical cloning,
avoid gene synthesis unless requested, reuse suitable primers, and check the
information needed before proposing a design. The current question takes
precedence. Instructions are saved per account on the server (per local profile
in Tauri) and recorded with the actual prompt history.

Use **Settings → AI → My connections** for personal OpenAI, Anthropic,
SciLifeLab or local-model API keys. These connections belong to the authenticated
Collagene account. **Lab connections** are shared and edited by administrators.
Choose a service, enter its API key, save, refresh models and use **Test
connection**. OpenAI and Anthropic fill in their official API endpoints;
**Hugging Face and similar** connects to a running OpenAI-compatible inference
server with tool calling.

**Continue with ChatGPT** uses OpenAI's documented open-source/local-app sign-in
flow. It is available in Tauri and browser installations accessed locally on the
machine running Collagene. Follow the browser sign-in link and approve plan use;
the native host receives and validates the callback. Account selection,
reconnection and sign-out stay in My connections. The host refreshes stored
credentials without sending tokens to the browser. Shared remote web deployments
use API keys for now; a browser on another computer cannot receive the host's
loopback OAuth callback. Claude Pro/Max subscriptions are not API credentials.

API connections use separately billed provider API access. ChatGPT sign-in uses
the eligible account's plan; Collagene never silently switches to API billing
when subscription access is unavailable or limited. Available models depend on
the selected provider and account.

Users choose an
available model in the chat panel; their choice does not change the lab default.
SciLifeLab OpenLLM uses `Qwen3-235B-A22B` by default when it is available. Model
lists are discovered from each connection, and chat remains unavailable when no
models are available. Refresh discovery after starting a local inference server.

Lab API keys are kept in the private `ai-chat.json` file under `storage_root` and
never returned to browsers. A blank key field retains a key only for the same
connection and endpoint. Saved settings survive restarts and take precedence over
startup AI settings.

Account-owned keys and renewable ChatGPT credentials are kept in private
`ai-personal-*.json` files in the same directory. Include these files and the
stable `chatgpt-host` identity in protected backups. They are credentials, not
library documents; do not copy them into public assets or expose them through
library sharing.

To configure initial connections without entering credentials in the GUI:

```json
"chat": {
  "enabled": true,
  "default_connection": "scilifelab",
  "connections": [
    {
      "id": "scilifelab",
      "name": "SciLifeLab",
      "kind": "SciLifeLab",
      "endpoint": "https://openllm.scilifelab.se/api",
      "default_model": "Qwen3-235B-A22B",
      "key_file": "/etc/collagene/scilifelab-api-key",
      "enabled": true
    },
    {
      "id": "lab-gpu",
      "name": "Lab GPU",
      "kind": "OpenAiCompatible",
      "endpoint": "http://127.0.0.1:8000/v1",
      "default_model": "",
      "enabled": true
    }
  ]
}
```

The key file must be readable by the service account, owner-only (mode `0600` on
Unix), and outside the public asset directory. `key_file` is optional for a local
server that does not require authentication. Keys are never borrowed from another
connection or implicitly read from an operator's home directory or environment.
Without configured or saved AI settings, chat starts disabled.

Local inference servers must expose an OpenAI-compatible models and chat API.
Start the inference server separately and enable its model-specific tool-calling
support. Use the connection test in AI settings to check it. In this example,
`127.0.0.1` refers to the Collagene server machine; use an explicitly configured
LAN endpoint for a separate GPU host. Requests pass through Collagene's backend,
so browsers do not contact inference servers directly.

Questions send the current plasmid and selected region to the Collagene server.
The server gives the selected model compact annotation context and lets it
request read-only native sequence analyses. Relevant context and analysis
results are sent to the configured external provider. Chat does not edit
plasmids or save cloning workflows. The initial GUI supports discussion and
sequence questions; workflow editing through chat is separate work.

Include `ai-chat.json` with private configuration backups; the library-only
backup command does not include credentials. Keep reverse-proxy read timeouts at
least 300 seconds as in the nginx example above, since tool-assisted answers can
take longer than a single model request.

### Inspect and export AI conversations

New server conversations are recorded in the separate private
`<storage_root>/ai-history.sqlite` database. Records include questions, actual
model context, tool definitions and results, replies, and interrupted or failed
turns. Connection credentials and HTTP authorization headers are excluded. This
database is not included in library-only backups.

Run the operator commands as the service account, using the same storage root as
the server. List conversations first, then replace `1` with the desired story ID:

```sh
sudo -u collagene /opt/collagene/collagene-server history-list \
  --storage-root /var/lib/collagene/database
sudo -u collagene /opt/collagene/collagene-server history-show \
  --storage-root /var/lib/collagene/database --story 1
sudo -u collagene /opt/collagene/collagene-server history-export \
  --storage-root /var/lib/collagene/database --story 1 --format jsonl \
  --output /var/lib/collagene/story-1.jsonl
sudo -u collagene /opt/collagene/collagene-server history-export \
  --storage-root /var/lib/collagene/database --story 1 --format trl-sft \
  --output /var/lib/collagene/story-1-sft.jsonl
```

JSONL preserves the trace; `trl-sft` derives per-round training examples with the
actual tools and message history. Exported answers are unreviewed unless selected
through an explicit curated round list; completed requests are not necessarily
correct training examples. Export files are private and must not already exist.

There is no automatic age deletion. Remove old conversations explicitly:

```sh
sudo -u collagene /opt/collagene/collagene-server history-prune \
  --storage-root /var/lib/collagene/database --older-than-days 90
```

Active conversations are preserved. Add `--compact` during maintenance with the
server stopped to reclaim SQLite file space. Recorded payload is currently capped
at 1 GiB; recording failures are reported in server logs and partial traces are
marked incomplete. See [AI conversation history](design/AI_CONVERSATION_HISTORY.md)
for filters, limits and export details.

## Update the installation

1. Build the chosen version's server and frontend together.
2. Back up the current service and record its lab ID and configuration.
3. Stop Collagene, replace the binary and the entire static asset directory, then
   start it again. Keep data separate from these replacement files.
4. Check service startup and sign in before reopening access to the lab.

Development versions can reject previous internal encodings. Read the release
notes before updating a database you need to keep; there are no hidden fallback
decoders. Preserve the previous binary, frontend and complete backup for rollback.

Reliable-operation metadata now uses schema 2. Stores and backups containing
schema 1 reliable metadata are rejected; the base library schema is unchanged.

## Troubleshooting

| Symptom | Check |
| --- | --- |
| The hostname cannot be reached | DNS, firewall port 443, reverse proxy and certificate. |
| nginx returns 502 | `systemctl status collagene`; proxy upstream must match `bind`. |
| Login or API requests return 403 | `origin` must match the browser's exact public HTTPS address; proxy must preserve Host. |
| Institutional login rejects the callback | Exact registered callback, provider credentials and the user's registered identity link. |
| Catalogs or analysis fail after updating | Binary and complete frontend must come from the same commit/version. |
| The service cannot open its database | Correct lab ID, owner-only data directory, service-account permissions and supported current schema. |
| Upload or calculation is refused | File/profile bounds, quota and proxy request-size limits; do not simply remove all limits. |

For detailed interfaces and operational constraints, see
[server configuration](SERVER_LIBRARY.md), [accounts](design/ACCOUNT_AUTHENTICATION.md)
and [storage](LAB_LIBRARY_STORAGE.md).
