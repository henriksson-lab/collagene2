# Application guide

The application is under active development. See [implementation status](IMPLEMENTATION_STATUS.md) and the [product plan](PROJECT_PLAN.md).

The interface targets desktop use first. Mobile scope and controls will be decided after the finished desktop product has been reviewed and edited; mobile acceptance testing is deferred.

**Analyze → Construct QC…**, **Assembly standards…** and **Oligo collection…**
inspect source-bound structural declarations, the supported RFC10 part
format and collection-wide binding footprints. See [design checks](DESIGN_CHECKS.md)
for controls, coordinate conventions and interpretation limits.

Catalog-pinned digest preparations can retain explicit supplier setups through
assembly, native material ancestry and HTML/PDF output. See [reaction choices in
cloning plans](CLONING_REACTION_CONDITIONS.md) for the controls and interpretation.

Server mode now has a shared plasmid database and folder library, with native
revision storage, binary requests and authenticated access. The Leptos source
includes browsing, search, history, and guarded share/push/import controls.
[Lab server setup](LAB_SERVER_SETUP.md) ·
[Storage](LAB_LIBRARY_STORAGE.md) · [History-preserving sharing](LAB_LIBRARY_SHARING.md).
The native shell provides offline local storage and synchronization to selected
remotes; installed-platform graphical acceptance remains pending.

The native shell now provides an offline local library, explicit database sync
and embedded stdio MCP. Its export controls save exact files under the configured
storage area's `exports` folder and show the actual filename after acknowledgment.
Use `--storage-root DIRECTORY` to choose that area. See [desktop setup](TAURI_DESKTOP.md),
[native exports](DESKTOP_EXPORTS.md) and [unsigned installer builds](DESKTOP_PACKAGING.md).
Installation and graphical offline acceptance remain unfinished.

Sequence viewing/editing, imports and virtual digest remain available beside the cloning workflows. The shared [molecular model](../crates/model/README.md), format adapters, typed native APIs and renderer provide the common foundation.

**Structures** imports PDB/mmCIF coordinates into a separate WebGL view
and retains original files in the workspace. Drag to rotate, Shift-drag to pan,
or use keyboard arrows and plus/minus. Model/chain/alternate filters apply through
the worker; atom picking and the Previous/Next controls show original identities
and coordinates. This does not assign a sequence link. See
[structure import and controls](STRUCTURE_IMPORT.md) for profiles and limits.

Annotated protein exchange supports GenPept and UniProt with explicit identifiers,
source retention and export-loss review. Alignment exchange supports aligned FASTA,
CLUSTAL, Stockholm, strict/relaxed PHYLIP, MSF, NEXUS, PIR/NBRF, GDE flat and SELEX;
these adapters do not run an alignment engine. SBOL3.1 JSON-LD has a separate
component/sequence and topology review before native projection, with original
hierarchy retained. See [protein formats](PROTEIN_FORMATS.md),
[alignment profiles](ALIGNMENT_EXCHANGE.md),
[additional alignment profiles](ALIGNMENT_EXCHANGE_MORE.md), and
[SBOL exchange](SBOL_EXCHANGE.md) for the supported profiles and losses.

## Run the web application

Follow [Install and start](../README.md#install-and-start) to build the browser
assets and native server, initialize a lab and create `server.json`.

```sh
collagene-server serve --config server.json
```

The JSON file sets the database, assets, bind address and public origin. Development
instances add `--development-no-auth` on the command line. The browser connects
to this server for its shared database and native calculations.
[Server configuration](SERVER_LIBRARY.md#operator-configuration).

## Library and synchronization

The left sidebar contains a folder tree for each store. Server mode shows the lab
library. Desktop mode shows **This computer** and a separate tree for every
connected lab. Expand folders to browse; open plasmids and workflows appear in
the tabs above the editor. **Drafts** contains workspace items not yet saved to
the current store. Saving one removes it from Drafts and adds it to its folder.

Use a store's **+** menu to create folders or save the current document. Right-click
an entry for its actions, including sending plasmids to a cloning workflow.
Import remains available from the main **+** menu. Desktop backups are in Settings.

On desktop, **Make local copy** brings a lab item into the local library. Save
editor changes locally before using **Send changes** or **Get latest** under the
connected lab's synchronization controls. Those controls name the local item they
will act on. They preserve native revision links; matching names do not link two
items. Conflicts require a choice and never silently replace local changes.
Pending transfers remain available after an interrupted request. A status of
**Not checked** does not imply the two copies match.

## Cloning workflows

Send a document or selected DNA region to a new workflow from its right-click
menu. Send further components to that workflow, then choose **Add all components**
or add them individually. Arrange their order and orientation using the component
rows and maps.

The builder uses one continuous view. Choose the method below the construct map;
preparation controls and the inspector show the relevant choices. Settings update
the generated protocol automatically. Change them to try another approach;
**Create product** saves the calculated construct as a separate document.
**View protocol** opens its cloning instructions and HTML/PDF downloads. Relative
scale is enabled by default. Manual experimental steps remain available when
needed. Try the [three-fragment Gibson example](examples/GIBSON_SCREENSHOT.md).

Open GenBank, EMBL, GenPept, UniProt, FASTA, supported SnapGene `.dna`/`.prot`, reviewed GCG single-sequence records, ABIF/SCF traces, plain DNA or a saved `.cg2` file, or paste a sequence. The initial plasmid is a labeled synthetic demonstration. Documents and revision history autosave in this browser's IndexedDB. Use **Save workspace file** for a portable `.cg2workspace` archive with all documents, branches, undo/redo, candidates and original evidence; `.cg2` remains a single-document copy. **Restore previous workspace** recovers the workspace retained before the last explicit replacement. Browser storage can be cleared by the browser and is not a backup.

The **Documents** explorer searches names, source labels, molecule types and document IDs, with sorting and pages of up to 100 documents. Tabs follow workspace order and support arrow keys, Home and End. Use the folder button at the top left to toggle the explorer. The **+** menu opens file upload, sequence pasting and URL import. Document organization stays within one simple workspace.

**Sequence tracks** controls scientific overlays and the maximum annotation/primer rows. The viewer packs whole-source annotations into stable rows, collapses empty space and identifies additional annotations available in Features. Joined annotations keep one row across their parts. Display reflow preserves the visible reference position while source data and history stay intact. [Layout and validation](MVP_DESKTOP.md#annotation-display-layout).

In the Sequence pane, select bases or shift-click to select an exact range, and edit with undo/redo. Map feature and restriction-site clicks navigate their annotated coordinates. The right-click **Clipboard** submenu copies biological feature sequences or selected reference bases, reverse-complements copies, cuts, inserts or replaces from clipboard text. Ctrl/Cmd+C/X/V work with keyboard focus on the sequence canvas; form controls keep normal browser behavior. Clipboard operations require browser permission on HTTPS/localhost, and changed document identities, revisions or selections cancel pending edits. Drag the right-hand circular map to rotate its display and use its zoom controls; rotation preserves the sequence origin and exact selected range. Search, digest predictions, PCR and assembly verification run in the native Rust engine. **Inspect both strands** shows restriction overhangs/terminal chemistry; the Plan panel also supports ordered restriction/ligation with orientation, terminal treatment and explicit nick acceptance. SVG reference maps download directly and are embedded in HTML protocols.

**Find** searches the sequence, annotations/qualifiers, saved primer annotations and starter-catalog enzyme sites, with bounded results, source options and pages. Compound/origin-crossing hits highlight every part without fabricating an editable interval. **Sequence tracks** configures features, primers, recognition/cut positions, six-frame translations, reviewed CDS and provisional ORFs. A retained binary worker caches the source once; viewport reports disclose codon mappings and limits. See [search](SEARCH.md), [tracks](VIEW_TRACKS.md) and [worker protocol](WORKER_PROTOCOL.md).

**Features** creates/edits compound annotations and qualifiers. **File → Document settings** changes the document name and topology. Right-click the sequence or map for **Set origin** or **Reverse complement**, with annotation remapping. Selecting a DNA region displays its translation alongside the bases; compact controls choose strand, reading frame and genetic code. Analysis tools also translate frames/CDSs, find ORFs and calculate protein mass/pI/charge/A280. **Compare** runs global, local or query-in-reference affine pairwise alignment. **Primers** calculates condition-bound Tm/GC, checks binding and contiguous self-complementarity, saves/reuses primer annotations and selects anchored primer pairs for PCR. Standalone PCR previews retain mapped annotations and source revisions. See [annotation rules](ANNOTATIONS.md), [translation](TRANSLATION.md), [primers](PRIMERS.md) and [pairwise alignment](PAIRWISE_ALIGNMENT.md) for models and limits.

**Methylation** reviews the active DNA source under explicit Dam/Dcm/CpG assumptions and versioned supplier profiles. It retains context, original strand/base coordinates, unknown rules and resource limits. This planning assessment does not change the separate assumed-cleavage digest model or establish actual modification state. [Scientific profile](METHYLATION.md) · [Web controls](METHYLATION_UI.md).

In **Plan**, choose checked restriction to declare per-source Dam/Dcm/CpG assumptions and pin the positional profile. Review a single digest product or explicitly repair, treat and ligate selected fragments against the separately selected target. Inherited modifications survive cutting and ligation; synthesized bases use declared standard-unmodified models. Unknown cleavage withholds products, and producer metadata cannot restore physical state. [Tracked model](MODIFIED_DUPLEX.md) · [Checked workflow](CHECKED_RESTRICTION_UI.md).

**Golden Gate** enumerates bounded Type IIS assemblies and recutting/background evidence. **Mutagenesis** reconstructs intentional mismatch PCR and designs target-bound inverse-PCR edits with explicit phosphorylation/ligation. Both hand candidates to **Plan** for independent re-verification. **Gel** predicts digest/PCR bands, retains unknown circular mobility, exports vector SVG, and ranks diagnostic digests. See [Golden Gate](GOLDEN_GATE.md), [mutagenesis](MUTAGENESIS.md) and [gel models](GEL_PREDICTION.md) for assumptions and limits.

Use **Analyze → Virtual digest** to choose enzymes and run a digest, then **View predicted gel** beside the run button. Select a commercial NEB or GeneRuler ladder above the gel; fragment sizes appear below it. The band positions use relative log-size migration, not a measured run calibration. Custom calibration remains available.

**Cloning methods** builds explicit digest/PCR → single-base 3′ tail → treatment → ligation candidates for generic TA/GC workflows. It retains both junction bases and distinguishes free 5′ OH, phosphate-dependent closure and allowed nicks. Its oriented Gibson/HiFi/In-Fusion profiles keep exact homology, advisory length guidance and bounded repeat evidence separate; **Plan** independently reconstructs the target. [Tailing](TAILING.md) · [Overlap profiles](OVERLAP_PROFILES.md).

**End repair / annealing** reconstructs restriction-derived ends before explicit 5′ fill-in/3′ removal, and enumerates complementary oligo offsets with declared terminal chemistry. Review a candidate against the independently chosen active target, with optional phosphorylation and sealed circular ligation. Actual strands, alternatives, source revisions and incomplete search stay visible. [Physical models and limits](END_REPAIR.md).

**Recombination** reconstructs defined two-site BP/LR reference exchanges using an explicitly selected, versioned full-context profile. Review all reciprocal components, check the independent target, and hand a selected component to **Plan** for fresh verification and HTML/PDF export. Source annotations and exact source-event history remain available. Matching results stay **Incomplete** because physical chemistry, biological repair and broader Gateway coverage remain unfinished. [Web workflow and example](RECOMBINATION_UI.md) · [Scientific library](../crates/recombination/README.md) · [MCP](RECOMBINATION_MCP.md).

The independent [physical TOPO crate](../crates/topo/README.md) underlies the connected preparation, ordered transfer/flap/sealing, saved whole-graph continuation and explicit physical projection workflows in the web UI and MCP. Every source call, activation, nick and excised component remains evidence. [Streaming SAM/BAM exchange](../crates/read-alignments/README.md) retains original records and reported coordinate evidence; further BAM/BAI work is deferred until the cloning product is complete. Broader chemistry and installed/graphical acceptance remain open.

For an assembly example, open [overlap-demo.fasta](../fixtures/overlap-demo.fasta), select `target`, open **Plan**, choose `left` and `right`, set the overlap to **4**, and reconstruct. Changing the overlap to **3** must fail. Export HTML or use **Export PDF protocol** for a standalone paginated vector PDF generated by the native Rust engine. Both exports re-verify the exact plan; invalid/incomplete drafts remain marked. [PDF details and font notice](PDF_EXPORT.md).

## Formats, traces and sequence URLs

Use **Dot plot** to inspect repeated, inverted and similar windows between open DNA/RNA/protein documents. Pan/zoom uses a retained WebGL point buffer; exact source spans remain available in the hit list and JSON/SVG exports. Sampled and incomplete results are explicit. [Dot-plot model](DOTPLOT.md) · [View controls](DOTPLOT_UI.md).

Use **Read assembly** to build reference-free contigs from linear DNA reads, including retained ABIF/SCF and explicitly encoded FASTQ evidence. Inspect gapped overlaps, branches, original calls and gap support; unresolved consensus stays `N`. Keeping evidence or opening a consensus records exact contributing source events atomically. Historical reports require fresh replay before use. [Scientific model](CONTIGS.md) · [Web controls](CONTIGS_UI.md) · [Native evidence](CONTIG_HISTORY.md).

Use **CRISPR** to inspect SpCas9, declared Cas12a or custom PAM/spacer geometry, then search explicitly selected reference documents with build/accession labels. Mismatch ranges, intended-locus tagging and search limits stay visible. Design a literal homology donor against a separate intended target; an independent source-based checker runs before opening/export. Cuts are nominal, spacers omit RNA scaffolds, and these sequence models do not establish genome-wide specificity or cellular editing. [Guide/search model](CRISPR.md) · [Donor model](EDIT_TEMPLATE.md) · [Web controls](CRISPR_UI.md).

Use **Codon design** with a protein or complete linear coding-DNA document to reverse translate or optimize synonymous DNA under explicit codon preferences, motif, GC and homopolymer constraints. A separate worker checks the candidate against the original required protein before opening/export. Search limits, pruning and optimality remain explicit; this is not a host-expression prediction. [Codon design](CODON_DESIGN.md).

In an assembly fragment’s preparation menu, **Overlap-extension PCR** accepts separate left, right and outer primer pairs. The first two PCRs use the original source; reciprocal extension and the final outer PCR supply the prepared insert. **Overlap-extension PCR → pinned catalog digest** continues from that actual amplicon into explicit fragment selection and optional end repair. Its inspector shows the three PCR stages and retains conditional search or saved-origin findings. One pair is visible at a time, and all six oligos persist in drafts and saved designs. Specify intended edits separately; reconstructed products never define the required target. The intended-construct review can propose six oligos from declared internal edits, with bounded native primer ranking, source-geometry checks and a separate four-step verification. For an overlap construct, the combined proposal plans all contributions together: exact-PCR pairs for unchanged fragments and six-oligo preparations for internally edited fragments, with junction tails derived from literal inserts and the next edited core. Applying a suggestion changes only that fragment’s preparation; the complete assembly must still be verified against the independently declared target. These proposal controls are available in the current web preview. Reference-only overlap products do not establish physical material; the optional strand model described below adds a separate checked reuse path.

After verifying a cloning plan, **Keep reconstructed products** retains its complete step graph with exact source-event parents and a separately bound target. Inspect it from History and replay it with the current verifier; archive recovery restores historical evidence without restoring verification status. [Reconstruction history](RUN_LINEAGE.md).

Use **Genome references** to stream large FASTA or `.cgref` files into separate browser storage, browse bounded global intervals, design guides and run cooperative searches across every imported contig. Source integrity, exhaustive manifest coverage and a complete declared expected build are distinct. Workspace archives retain small reference links; keep the separately exported `.cgref` for transfer and recovery. Saved reports never restore current verification. [Reference format](GENOME_FORMAT.md) · [Search model](GENOME_CRISPR.md) · [Web workflow](GENOME_UI.md).

Use **Import URL** for NCBI nucleotide URLs/accession.version or a direct public HTTPS sequence-file URL. The web adapter streams bounded downloads where CORS permits; the MCP `import_url` tool uses the embedded native Rust client. Source URL, actual accession/version, retrieval time and content hash are retained. A live NCBI import has been tested. [URL import details](URL_IMPORT.md).

Addgene IDs/page URLs use its official authenticated catalog API. Enter an approved API token in **Import URL**, discover records and explicitly choose a deposited/Addgene full/partial sequence. The browser keeps the token only in the dialog; CORS or authenticated redirects may require native/MCP import using `COLLAGENE_ADDGENE_API_TOKEN`. MCP provides `list_source_sequences` and `import_url` with `sequence_id`. Original sequence evidence and selected provider facts are retained. Live authenticated interoperability is still unverified; the adapter and browser flow are tested with published-schema fixtures.

Original Collagene `.collagene`/`.seqfile` XML and the documented XDNA v0 profile can be opened directly. Notes, supported features/primer geometry and original bytes are retained. Original aligned upper/lower rows are inspectable; gaps/mismatches and uninterpreted material fields block intact-duplex assumptions. XDNA overhang evidence is not converted into trusted chemistry. Producer-file interoperability remains unverified; the tests use independent fixtures. [Legacy migration audit and profiles](LEGACY_MIGRATION.md).

Supported SnapGene import covers explicit uncompressed dsDNA and linear protein profiles with original bytes retained. **File → Export SnapGene** writes fresh selected `.dna`/`.prot` reference packets after reviewing unsupported-field loss; native history and physical-state evidence remain separate. **Export GCG** provides explicit ID/date and omission review, while GCG import asks for the sequence alphabet. Original Collagene XML lower-only records require a separate migration review. EMBL imports/export retain supported nucleotide semantics. ABIF/SCF traces keep original attachments in native files; **Show chromatogram** provides a virtualized plot, raw quality evidence and shared selection. Editing calls makes the original trace view stale until undone, while original evidence still downloads unchanged. Text exports report the supported semantics they omit.

See [format delivery matrix](FORMAT_DELIVERY_MATRIX.md), [compatibility controls](SEQUENCE_COMPATIBILITY_CONTROLS.md), [SnapGene profile](SNAPGENE_FORMAT.md), [EMBL adapter](EMBL_FORMAT.md), [trace formats](TRACE_FORMATS.md), and [SVG map export](MAP_EXPORT.md) for tested behavior and remaining limitations.

**Oligo table** imports CSV/TSV with explicit column mapping, retains the original collection once, and opens selected unmodified DNA rows as documents. Modified oligos remain evidence. FASTQ imports require an explicit Phred+33/64 choice. **Read validation** aligns supported SCF/ABIF/FASTQ reads, reports source confidence and coordinate ambiguity, and constructs a support-only consensus with N at uncovered sites. **History** draws exact event branches and merge/parent links, distinguishes equal-content events, and opens source-bound forks; saved candidates remain proposals for separate verification. See [oligo/FASTQ formats](OLIGO_FORMATS.md), [read validation](TRACE_VALIDATION.md) and [workspace archive](WORKSPACE_ARCHIVE.md).

**Feature libraries** builds versioned templates from your own annotations and searches both strands/circular origins, with explicit mismatches, ambiguity and work limits. Review and apply selected proposals; inferred annotations remain marked for review. Libraries are retained in full workspace archives and can be exchanged as JSON. **Annotation files** imports/exports supported GFF3/BED profiles with explicit reference IDs, coordinate/phase/relationship evidence, selected application and original-source downloads after edits/reopening. See [feature libraries](FEATURE_LIBRARY.md) and [annotation formats](ANNOTATION_FORMATS.md).

## Check the scientific core

```sh
cargo test -p collagene-model -p collagene-core -p collagene-mcp -p collagene-sources -p collagene-source-gateway -p collagene-web --locked
cargo test -p collagene-protocol-units -p collagene-enzyme-catalog -p collagene-web-assets --features collagene-protocol-units/serde --locked
cargo check -p collagene-web -p analysis-worker -p collagene-protocol-units -p collagene-enzyme-catalog --features collagene-protocol-units/serde --target wasm32-unknown-unknown --locked
cargo fmt --all -- --check
```

CI sets `CARGO_PROFILE_DEV_DEBUG=0`, `CARGO_PROFILE_TEST_DEBUG=0` and `CARGO_INCREMENTAL=0` to keep generated test files small.

Browser checks are deferred until the in-scope code is complete, per the [implementation workflow](PROJECT_PLAN.md#implementation-workflow--user-instruction-24-november-2026). The following browser commands are for final validation, not intermediate implementation gates.

The optional [browser smoke helper](../scripts/browser_qa.py) exercises an isolated Chrome test profile through local DevTools. It requires Python's `websocket-client` (the dot-plot pixel check also uses `Pillow`), an already running Chrome on loopback port 9224, and a local build on port 8080. It clears IndexedDB for that test origin, so use a dedicated test profile. These are development tools, not application runtime dependencies. Run the full desktop workflow suite with `python3 scripts/desktop_qa.py`; this runner explicitly leaves mobile acceptance deferred. Set `COLLAGENE_QA_ORIGIN=http://127.0.0.1:8081` to test a separate staging preview with the same dedicated QA browser. If its bundle is outside `dist/`, also set `COLLAGENE_QA_DIST` to that exact directory so served worker hashes are checked against the correct files. The machine-specific performance helper remains separate.

[Format/source checks](../scripts/format_browser_qa.py), [annotation/biology/comparison checks](../scripts/biology_browser_qa.py) and [primer/Addgene checks](../scripts/primer_source_browser_qa.py), and [cloning/gel checks](../scripts/cloning_gel_browser_qa.py) use the same isolated profile and local preview. [Workspace recovery checks](../scripts/workspace_browser_qa.py) cover retained branches, exact undo/redo, candidate state and atomic tamper rejection; [read/oligo checks](../scripts/reads_oligos_browser_qa.py) cover explicit FASTQ quality, support-only consensus, result invalidation and exact table recovery. [Annotation/library checks](../scripts/annotation_library_browser_qa.py) verify source coordinate/strand mapping, retained templates, reviewed application, undo/reopening and annotation exports. [Cloning-method checks](../scripts/methods_browser_qa.py) cover literal tailing/ligation products, oriented overlaps, protocol exports and cancellation. [Alignment checks](../scripts/alignment_browser_qa.py), [history graph checks](../scripts/history_graph_browser_qa.py), [retained reconstruction checks](../scripts/run_history_browser_qa.py) and [protein checks](../scripts/protein_browser_qa.py), [codon-design checks](../scripts/codon_browser_qa.py), [dot-plot checks](../scripts/dotplot_browser_qa.py) and [read-assembly checks](../scripts/contig_browser_qa.py) and [methylation checks](../scripts/methylation_browser_qa.py) and [checked-restriction checks](../scripts/checked_restriction_browser_qa.py) and [CRISPR checks](../scripts/crispr_browser_qa.py) and [large-reference checks](../scripts/genome_browser_qa.py) cover the new source-bound workflows. [Search/track checks](../scripts/search_tracks_browser_qa.py) exercise navigation, literal cut/codon coordinates and cached viewport messages. [Physical-operation checks](../scripts/physical_browser_qa.py) cover exact repair/annealing strands, phosphate-dependent closure, independent targets and exported oligos. [Clipboard/legacy checks](../scripts/clipboard_legacy_browser_qa.py) exercise real clipboard permissions/actions/races, keyboard focus, original aligned rows and XDNA bytes. The main suite uses Poppler's `pdftotext` as an independent development check of downloaded embedded PDFs; the application has no Poppler dependency.

The independent [protocol-units](../crates/protocol-units/README.md) library supplies exact dilution, mixture, explicit rounding and declared-model DNA molar-ratio calculations. The [enzyme catalog](../crates/enzyme-catalog/README.md) supplies versioned geometry and formulation-specific documentary evidence, including unknown/conflicting facts. The desktop digest pins the selected catalog edition, content hash, enzyme identities and cut geometry through inspection, export and native history.

## Implementation policy

Application and cloning/verification code is implemented independently. Other cloning projects may be consulted narrowly to understand undocumented file formats; their application/scientific code is not borrowed. Reviewed standalone libraries remain candidates. Scientific processing invokes no external executables or installed scientific tools.

Benchling's sequence workspace is a visual reference, with simpler document organization. No organization/project setup is required to open, edit or export.

OpenGel integration and its format, Primer3, and MAFFT/MUSCLE/Clustal-style engines are deferred. ELN, inventory/freezers, sample/barcode/stock management and instrument/automation/reporting workflows are outside scope.

[Product plan](PROJECT_PLAN.md) · [Implementation status](IMPLEMENTATION_STATUS.md) · [Historical software comparison](OPEN_SOURCE_LANDSCAPE.md) · [MIT license](../LICENSE)

## Run the local MCP server

Build the standalone Rust server with `cargo build -p collagene-mcp --release --locked`. Configure your MCP client to launch the resulting `target/release/collagene-mcp` executable (`collagene-mcp.exe` on Windows) using stdio. The server itself launches no external programs. See [MCP usage and boundaries](MCP.md) for tool contracts and client configuration.

To confine managed native files to an existing safe folder, launch it with `--storage-root /absolute/path/to/CollageneData`, or put those two arguments in your MCP client's configuration. It creates private session storage there, uses directory capabilities and retained handles, and enables no arbitrary path-based file tools. The public web preview has no native filesystem API. [Folder configuration and boundaries](LOCAL_STORAGE.md).

The server keeps immutable documents and candidate plans in memory. In the web **Plan** panel, use **Export for AI** to save an exact `.cg2design` snapshot for `import_workspace`; ask the client to save the binary artifact returned by `export_candidate` as `.cg2plan`. Use **Open candidate** to review it and **Verify candidate** to reconstruct it against current browser revisions. The original planning snapshot exchange supports up to 8 MiB. Full `.cg2workspace` archives also pass through MCP with bounded chunk uploads and immutable workspace references, retaining history, candidates and evidence; imported candidates require explicit rebinding and verification. [Native MCP tools](MCP.md) include exact dilution/mixture/DNA-ratio calculations, read validation, FASTQ/oligo collections, feature libraries and GFF3/BED annotation datasets. Live synchronization, a hosted HTTP endpoint and authorized persistent application remain pending.

Local viewport measurements and remaining browser/hardware gates are documented in [performance measurements](PERFORMANCE.md).

Aligned FASTA, CLUSTAL and Stockholm exchange profiles are available in the Rust core with explicit alphabets, source-byte retention, column mappings and export-loss diagnostics. Use **Alignments** for explicit-alphabet import, virtual column/gap inspection, row extraction, export-loss review and retained workspace collections. Worker/MCP interfaces expose the same source-bound evidence. [Alignment exchange](ALIGNMENT_FORMATS.md).


Optional physical homology processing is now implemented and checked in source.
It reconstructs source strands, explicit 5′ cuts, gap filling and eligible nick
seals so faithfully represented products can be saved and reused through their
original run. Unsealed diagnostic products remain unavailable as material.
[Model and limits](HOMOLOGY_ASSEMBLY.md). These controls await the next public
preview build; existing reference-only overlap behavior remains available.

Explicit 3′ resection and homology annealing are a separate assembly route with
per-source cuts and actual strand/gap/nick review. No filling, sealing or cellular
rescue is inferred; the annealed joined reference remains incomplete. MCP exposes
`preview_annealing_recipe` alongside the existing 5′ physical preview. Draft11
preserves both routes' settings. [3′ processing contract](THREE_PRIME_HOMOLOGY.md).

Native Local library saves retain exact private originals without a sharing review;
opening narrows native history while preserving required original exchange evidence.
Public sharing keeps its separate scope and explicit subset review.
[Private local library](PRIVATE_LOCAL_LIBRARY.md).

TOPO preparation can choose an exact saved insert-template origin, replay it for
new PCR, inspect/declare physical processing and retain a normal verifiable plan.
Source incompleteness remains visible; new ordered PCR oligos can be collected
with outputs. [Saved-template TOPO](TOPO_SAVED_TEMPLATE.md).

Native Databases controls support explicitly reviewed local folder/metadata
publication and SBOL subset pushes. Queue first, then resume the saved durable
job when ready; local originals remain intact. Shared-library operators can use
`backup`, `verify-backup` and `restore-new` without an external SQLite program.
[Publication](REPOSITORY_METADATA_PUBLICATION.md) ·
[Recovery](LAB_LIBRARY_BACKUP.md).


Shared-library revision history now includes comments and human review. Connect
with an individual member credential, open a plasmid's revision history and expand
**Comments and human review** for the exact saved revision. Load all current events
before posting; conflicts retain unacknowledged drafts and require refresh.
Human review remains separate from deterministic scientific verification.
[Discussion controls and scope](LAB_COLLABORATION.md) ·
[Member registry setup](SERVER_LIBRARY.md).


In **Compare**, expand **Search similar sequences in this workspace**, pin a DNA/RNA
query and choose the document scope. Search is read-only and shows one best local
match per subject, with incomplete origin/work searches disclosed. Click a hit to
inspect its exact source coordinates; download the source-bound evidence if needed.
[Search options, bounds and MCP](SEQUENCE_SIMILARITY.md).

## RNA chemistry

With an RNA document open, use **Biology → RNA chemistry**. Pin the active version,
enter a model statement and explicitly choose coverage and termini. Residue,
backbone and imported-annotation controls retain position and provenance. Partial,
unknown or unreviewed chemistry leaves mass unavailable. Calculate in the worker,
inspect unresolved issues and optionally download the full report.

A named saved declaration retains its exact historical source event in workspace
files, autosave and offline storage. Opening a declaration does not restore cached
quantities; calculate again. Selected-document sharing includes declarations only
for source events in that document's retained ancestry. [Model, controls and limits](RNA_MODIFICATIONS.md).

## Protein sequence liability screening

With a protein open, expand **Biology → Sequence liability screening**. Choose a
retained-hit limit and screen. Full-source counts distinguish certain and possible
sequence-pattern matches; these do not predict measured modifications or chemical
risk. Filter/page the retained matches, select exact positions or explicitly add
review-required candidate annotations. Changes invalidate old results.

Optional supplied-CDR controls use one-based inclusive coordinates under your
stated definition/provenance. The context remains pinned to its exact source event;
reset or clear it explicitly when changing source. It is not automatic antibody
numbering or proof of complete CDR coverage. [Profile and limits](PROTEIN_LIABILITIES.md).


## Antibody reference analysis

With a protein open, expand **Biology → Antibody numbering and CDRs**. Review the
human-reference scope and analysis settings, then analyze. Minimum V score, FR4
substitution allowance, maximum CDR3 length and retained-candidate cap are explicit;
zero retained candidates requests counts only. Scoring weights and work limits are
documented in the settings and full downloaded report.

Choose the numbering scheme (IMGT, Kabat 1991 or Chothia 1997 profiles) and the
region definition (IMGT, Kabat 1991 or Chothia canonical charts) independently
before analyzing. Choose a retained candidate to inspect definition-specific CDR sequences and a paged
residue table. The Chothia canonical profile uses its chart-defined kappa/lambda
boundaries and distinguishes plain52 from its insertions in heavy CDR2.
Click a source coordinate to select that exact residue in the sequence. Unresolved residues stay unassigned, unsupported/missing loop boundaries
remain explicit, and an unresolved N terminus receives no invented start. Source,
workspace or settings changes discard prior results; Cancel stops the worker.
Download the complete evidence report for provenance and alternative candidates.
These are conditional human-reference/rule assignments, not calibrated domain/
species classification or independently certified numbering. Unsupported published
profiles remain unresolved; North region definitions remain under development. [Scientific contract](ANTIBODY_NUMBERING.md).


**Show selected candidate in sequence** colors conditional CDR1/2/3 regions in the
protein viewer and adds sparse labels under the selected numbering scheme below the letters. Hover a residue for
its exact position and evidence; grey underlines and `?` mark unresolved rows.
The viewer readout describes the first selected residue. Use the inspector table
or downloaded report for all labels. Uncheck the control to hide the overlay; it
can remain visible when the inspector closes, but it cannot move to another
document/event or survive a changed source version. No annotations are installed.


## Antibody analysis in protein alignments

Open a protein alignment and focus a row by clicking a cell or using the arrow
keys. Expand **Antibody analysis of focused row**, review the heuristic settings
and analyze. Choose a retained candidate to color its conditional CDRs on that
row. Numbering and region-definition controls match the protein inspector. Grey
underlines mark unresolved numbering or region membership. Focus a cell to read its exact
position under the selected numbering scheme, independently selected region and
reference/rule origin; gaps have no residue label.
Moving between columns keeps the row analysis. Changing rows, alignment, settings
or workspace cancels/discards old output. Download the full row report for all
numbering assignments, loop diagnostics, alternatives and provenance. Original
rows, imported annotations and exported alignment files are unchanged. These are
conditional human-reference assignments, not calibrated classification or
independently certified biological numbering.
