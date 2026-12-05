# Product capability scope

P0 is the foundation and first usable cloning release. P1 supplies everyday molecular biology workflows. P2 extends scale, specialized workflows, collaboration, and desktop delivery. P3 covers advanced molecular analysis. These rows define product scope, not the current implementation queue or a claim that every capability is complete. Current progress belongs in IMPLEMENTATION_STATUS.md; current work belongs in PROJECT_PLAN.md. Feature IDs are retained when rows are removed.

| ID | Priority | Expected capability | Acceptance evidence |
| --- | --- | --- | --- |
| F01 | P0 | DNA/RNA/protein documents; circular/linear topology; IUPAC ambiguity; strand identity | Alphabet validation; ambiguity is retained; topology survives save/reopen |
| F02 | P0 | Sequence editor with insertion/deletion/replacement, reverse complement, undo/redo and clipboard | Editing remaps features and selections correctly; operation history replays |
| F03 | P0 | Circular map, linear map and virtualized sequence view with synchronized selection | Rotation, scrolling, zoom and selection remain responsive on benchmark fixtures |
| F04 | P0 | Features, primers, enzymes, translations and ORFs as configurable tracks | Origin-crossing and compound features select and render correctly on both strands |
| F05 | P0 | Search by sequence, reverse complement, ambiguity, annotation, enzyme and primer | Both strands and circular origin are searched; results give stable coordinates |
| F06 | P0 | Restriction analysis, single/double digests, end structures and fragment sizes | Independent small examples confirm cut coordinates, ends and fragment lengths |
| F07 | P0 | PCR simulation and primer collection with tails and intentional mismatches | Products include introduced sequence; alternative binding sites are reported |
| F08 | P0 | Restriction/ligation and Gibson-style overlap assembly with an inspectable intermediate graph | Exact reconstructed products, junctions, topology and alternatives are available |
| F09 | P0 | MCP tools for reading documents, proposing plans and running deterministic checks | An external MCP client can propose, inspect and verify without bypassing checks |
| F10 | P0 | HTML protocol export and browser print-to-PDF | Every step and product links to the same plan revision and verification report |
| F11 | P0 | Native project save/load, import/export, autosave and recovery | Reload preserves all supported semantics; format loss produces an explicit report |
| F12 | P1 | Primer selection/reuse, single/pair/pool analysis and constrained design | Extend the existing thermodynamics owner with explicit chemistry, admitted structure models and supplied-reference scope; original MIT Rust, no external Primer3 runtime/port |
| F13 | P1 | Golden Gate/Type IIS and combinatorial assembly libraries | Cleavage outside recognition sites, overhang orientation and recutting are checked |
| F14 | P1 | Site-directed, inverse-PCR and overlap-extension mutagenesis | Intended substitutions/indels and junction translations match the target |
| F15 | P1 | Gateway, In-Fusion cloning, Gibson/HiFi-style overlaps, TA/GC, TOPO and end repair | Each method has explicit rules, test fixtures and unsupported-state diagnostics; In-Fusion has its own preparation/annealing/host-rescue interpretation |
| F16 | P1 | Sanger chromatograms, quality trimming, reference alignment and consensus | Trace peaks and quality align to calls; low-quality and uncovered regions stay visible |
| F17 | P1 | Pairwise alignments, whole-plasmid verification and sequence differences | Rotation and reverse-complement equivalence are handled; coverage gaps are reported |
| F18 | P1 | Translation, alternative genetic codes, fusion frames and protein properties | CDS phase, stop codons and compound locations are respected |
| F19 | P1 | Automatic annotation and reusable feature/part libraries | Explicit append/skip/attribution preserves existing features and DNA; matches retain source, identity, coverage and uncertainty |
| F20 | P1 | Gel simulation, diagnostic digest selection, ladders and predicted PCR bands | Band sizes derive from products; co-migration and topology assumptions are visible |
| F21 | P1 | Enzyme catalog, supplier sets, methylation sensitivity and digest compatibility | Versioned data supports unknown methylation and supplier-condition provenance |
| F22 | P1 | Graphical cloning history, branching designs and sequence/plan comparison | Any retained product can be traced to inputs, edits and transformations |
| F23 | P1 | Deterministic PDF generation and publication-quality map exports | Pagination, vector maps, fonts and report contents pass export fixtures |
| F24 | P2 | Sanger contig assembly and dot plots using embedded algorithms | Algorithm/version/options and consensus evidence are retained; multiple alignment engines remain deferred |
| F25 | P2 | CRISPR guide design, nuclease rules, off-target search and editing templates | Reference genome/build, search completeness and scoring model are explicit |
| F26 | P2 | Codon optimization, reverse translation and synthesis constraints | Optimized DNA translates to the required protein and satisfies declared constraints |
| F27 | P2 | Bulk cloning, batch analysis, plate layouts and combinatorial libraries | Jobs are cancellable; stable identifiers connect designs, oligos and outputs |
| F28 | P2 | Whole-plasmid/NGS/long-read validation and large reference browsing | Coverage, variants and structural discrepancies are distinguishable from consensus |
| F29 | P1 | Searchable sequence library; server mode joint lab database with plasmid folders; local standalone documents | Lab members browse/open/save the same persisted folders and plasmid revisions across browsers; restart persistence and explicit concurrent-save conflicts; no mandatory project creation |
| F30 | P2 | Sharing, permissions, comments, review and concurrent editing | Revision conflicts are explicit; scientific verification survives only valid revisions |
| F31 | P2 | Tauri desktop with full offline local plasmid library, embedded compute/MCP, and git-like pull/push to chosen database remotes on Windows/macOS/Linux | Offline startup/design/export; explicit per-remote ancestry and divergence; interrupted-sync recovery; native/WASM parity and all three OS delivery; no external executables |
| F33 | P2 | Remote/local sequence sources, embedded sequence similarity search and data connectors | Accession/version, source and retrieval time accompany imports; search uses embedded algorithms |
| F34 | P3 | RNA modifications, antibody/protein analysis and structure visualization | Specialized semantics and imported structure data have explicit provenance; computation uses embedded code |
| F36 | P2 | Construct QC panel: basic expression-readiness checks (CDS integrity and frame, fusion/tag register, junction-induced frame changes, promoter/terminator presence and orientation, required plasmid parts) plus declared vector-class profiles for rAAV and SIN lentiviral transfer plasmids | Per-check verdicts bind to the exact current document revision, the current annotations and pinned reference elements; missing or unverified annotation yields an explicit indeterminate verdict, never a pass; empirical size ranges carry their source; findings carry selectable coordinates; no expression, packaging or titre claim is produced |
| F37 | P2 | Declarative assembly-standard grammars (MoClo/YTK/EMMA/PhytoBricks, SEVA, BioBrick RFC 10 and iGEM Type IIS RFC 1000) driving slot typing, legal-successor hints and rejection of ungrammatical assemblies | Each standard is data, not code: slot name, flank overhangs, enzyme, additions and extra forbidden sites, with captured source and revision. Grammar violations are explicit; unverified standard details are refused rather than guessed |
| F38 | P2 | Mismatch-aware binding sweep of a whole primer/oligo collection against a construct | Every binding site reports position, strand, annealing footprint, mismatch count, bound-stretch and whole-oligo Tm with stated conditions. Scored extension replaces naive 3′-anchored greedy matching; oligos binding nowhere, and off-target sites, remain visible |
| F39 | P1 | Agent-native verification contract: structured design intent separable from route, deterministic replay to byte-identical products, typed verdicts carrying each rule's citation, and all independent blocking errors reported together | An external agent receives machine-checkable per-check verdicts, not prose; a retained route replays to identical intermediates and product; a failed design identifies which named check fired. Verdicts never originate from a language model |
| F40 | P3 | mRNA/IVT template validation: cap-initiator compatibility, T7 start context, linearization-site selection and poly(A) encoding | Declared cap chemistry and transcription start are checked as hard template requirements with explicit conflicts surfaced; linearization candidates reuse the restriction catalogue and report cut geometry; poly(A) encodings carry their measured recombination evidence. Yield and immunogenicity are not predicted |
| F41 | P3 | Editing design beyond cut sites: base-editor windows with bystander enumeration, published pegRNA geometry rules, donor and ssODN geometry, multiplex array repeats | Deterministic window, frame and codon-consequence results are separated from any licensed empirical model; library coverage distinguishes exact finite-library arithmetic from approximations under an explicit sampling model; uncalibrated efficiency models are absent or explicitly labelled and separately licensed |
| F35 | P1 | Import by Addgene plasmid URL/ID, NCBI nucleotide/GenBank URL or accession.version, and direct sequence-file URLs through source adapters | Imported sequence/topology/features are validated by the same parsers; canonical source, accession/version, retrieval timestamp and evidence hash survive save/export; missing authentication, multiple sequence choices and fetch failures remain explicit |

Accessibility is a cross-cutting requirement: keyboard navigation, readable labels, a DOM representation of selected sequence/features, high contrast, and reduced motion. Browser storage limitations, interrupted tasks and unsaved changes need clear recovery behavior.


The active plan is [PROJECT_PLAN.md](PROJECT_PLAN.md). File-format dialects and
actual import/export coverage are maintained in [FORMAT_DELIVERY_MATRIX.md](FORMAT_DELIVERY_MATRIX.md).
Historical implementation evidence lives in docs/audits and Git history, not in
additional active execution plans.
