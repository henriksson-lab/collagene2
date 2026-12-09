<img src="crates/web/assets/branding/collagene-logo.png" alt="Collagene" width="320">

# Collagene 2

This software aims to be a complete package for all purposes of cloning. It can run both on your own computer, and via browser on shared server (lab-wide and university-wide)

A key aim of this rewrite is to integrate agentic AI to plan your clonings (MCP and WebMCP), enabling user to focus on the big picture. And of course, by all means, you can just
fork the repository and have AI add the features you always wanted (LIMS integration or whatever you need). This software is in early days and feedback is incredibly welcome (email or
create an issue on GitHub).

Collagene 2 replaces [the previous version that was written with Java+Qt](https://github.com/mahogny/collagene).

![Gibson workflow with backbone, promoter and gene](docs/images/collagene-assembly.png)

![Virtual digest with a commercial DNA ladder](docs/images/collagene-digest.png)

*Development screenshot, 27 November 2026. Assembly example uses synthetic sequences.*

## Features

These tables summarize implemented capabilities; see the linked profiles for limitations and [implementation status](docs/IMPLEMENTATION_STATUS.md) for remaining acceptance work.

- Sequence editing, annotation merges with source provenance, selected-region translations and synchronized circular/linear maps.
- Restriction-site filtering, virtual digests with commercial DNA ladders and named-outcome screening.
- [Primer chemistry, hairpin/dimer analysis and constrained pair design](docs/PRIMERS.md).
- Bounded pairwise comparison, circular-origin search and conditional design/consensus CDS review.
- Source-bound CRISPR/VCF guide assessment, pegRNA/repeat-array design and degenerate-codon libraries.
- [Structural construct checks, assembly-standard checks and oligo collection binding](docs/DESIGN_CHECKS.md).
- Workflow builder with mixed preparations, editable primers, reusable intermediate products and independent target verification.
- Workflow tabs, autosave, shared folders and [multistage assembly routes](docs/ASSEMBLY_ROUTES.md), [reaction choices](docs/CLONING_REACTION_CONDITIONS.md), primer orders and HTML/PDF protocols.
- Protein properties, [conditional antibody numbering and independently selected regions](docs/ANTIBODY_NUMBERING.md), [sequence-liability screening](docs/PROTEIN_LIABILITIES.md), declared [RNA chemistry](docs/RNA_MODIFICATIONS.md) and imported structure viewing.
- [Protein fusion/coding design, linked nucleotide detail and requested control references](docs/PROTEIN_DESIGN_AND_CONTROLS.md).
- MCP-assisted design, optional WebMCP, shared plasmid folders and offline desktop storage/sync.
- Lab accounts with password login, OIDC/SAML SSO, LDAPS/Active Directory and user administration.

### Cloning methods

| Methods | Capabilities |
| --- | --- |
| Restriction/ligation | Sticky/blunt ends, ordered fragments and alternative products |
| PCR/mutagenesis | Added primer bases, mismatch/inverse PCR, sequential changes and optional DpnI template assessment |
| Gibson/HiFi, In-Fusion | Mixed PCR/restriction/supplied/synthetic preparations, overlap design and method-specific finishing |
| Overlap-extension PCR | Source PCRs, reciprocal extension, outer PCR and reusable products |
| Golden Gate | Type IIS preparation, fusion design and construct libraries |
| Gateway, TOPO | Conditional physical BP/LR, selected MultiSite profiles and explicit strand-transfer chemistry |
| TA/GC, end processing | Tails, phosphate treatment, blunting and oligo annealing |
| Domestication | Checked substitutions with inverse-PCR or overlap-extension preparation |

### File formats

| Formats | Support |
| --- | --- |
| GenBank/ApE, FASTA, EMBL | Import/export |
| GenPept, UniProt | Annotated protein import/export |
| SnapGene DNA/RNA/protein, XDNA v0, GCG | Selected import/export profiles |
| Geneious 10.0.5 DNA/folder containers | Selected import profiles, folder import and exact-original download |
| Benchling API-v2 DNA/RNA responses | Sequence/annotation import, account connection and exact-original download |
| ABIF, SCF | Trace import, original download; SCF regeneration |
| JPEG, PNG, TIFF/BigTIFF | Documentary workspace attachments, previews and exact-original download |
| Original Collagene XML | Import and original download |
| PDB, mmCIF coordinates | Source-preserving import, 3D view and original download |
| Aligned FASTA, CLUSTAL, Stockholm, PHYLIP, MSF, NEXUS, PIR, GDE, SELEX | Alignment import/export; no external aligner |
| FASTQ, GFF3/GTF/BED, primer/oligo CSV/TSV | Quality, annotation and oligo exchange |
| SAM/BAM, VCF/BCF | Bounded alignment and variant evidence exchange |
| SBOL 3.1 JSON-LD | Selected structural, combinatorial and provenance profiles |
| Native Collagene 2 | Documents, workspaces, designs and history |
| HTML/PDF, SVG/PNG | Protocols, maps and predicted gel export |

[Format profiles and limitations](docs/FORMAT_DELIVERY_MATRIX.md) · [NCBI/Addgene URL imports](docs/URL_IMPORT.md)

### Platforms

| Platform | Delivery |
| --- | --- |
| Windows, macOS, Linux browsers | Leptos/WASM web application with WebGL2 |
| Windows, macOS, Linux desktop | Tauri; CI produces portable `.exe`, macOS installer/app and `.deb` ([packages](docs/DESKTOP_PACKAGING.md)); installed GUI review pending |
| Shared lab server | Rust service with authenticated plasmid folders |
| Mobile | Deferred |

## Install and start

Download the Tauri desktop app from [GitHub Releases](https://github.com/henriksson-lab/collagene2/releases/latest):

- **Windows:** double-click the portable `.exe` (WebView2 Runtime required).
- **macOS:** open the `.dmg`, drag Collagene to Applications, then open it.
- **Linux:** install the `.deb`, then launch Collagene from the applications menu.

The app includes its icon, interface and local engine. No server setup is needed.
Desktop downloads are currently unsigned.

### Run a shared lab server from source

With Rust installed:

```sh
rustup target add wasm32-unknown-unknown
cargo install trunk --locked
trunk build
cargo build -p collagene-server
```

Follow [server setup](docs/SERVER_LIBRARY.md#operator-configuration) to initialize a
lab. Copy [server.example.json](server.example.json) to `server.json`, set its lab
ID, storage, assets and public address, then start:

```sh
collagene-server serve --config server.json
```

Development previews add `--development-no-auth` on the command line. Browser
imports and analyses run on the server; Tauri uses its local engine offline.

[Application guide](docs/APPLICATION_GUIDE.md)

[Desktop installation/build](docs/TAURI_DESKTOP.md) · [Lab server setup](docs/LAB_SERVER_SETUP.md)

[Implementation status](docs/IMPLEMENTATION_STATUS.md) · [Product plan](docs/PROJECT_PLAN.md)

## License

[MIT licensed](LICENSE)
