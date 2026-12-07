# Geneious sequence and folder import profiles

The current importer admits bounded Geneious10.0.5 DNA sequence XML containers,
multiple XML members, and nested `.geneious` files within folder ZIP exports.
The official `Restriction_cloning.zip` tutorial is an independently observed
example of the nested-document layout. ZIP members are never extracted to disk.
Relative member paths preserve folder destinations in file/folder migration.

The original archive remains exact. When it contains several sequence records,
each mapped molecule refers to the same pooled original archive; an
original download is not a regenerated single-record Geneious export.

Foreign object identity comes from the observed `fields/cache_urn` and revision
from `revisionNumber`. Literal `referenced_documents` records remain source
references. Migration receipts map exact URN/version matches to all imported
occurrences, preserve unresolved references and keep duplicate occurrences
separate. These links never become native history parents, verified operations
or physical-material authority. Foreign operation/reference-only objects remain
in the bounded source object inventory and original archive.

Folder publication is an explicit choice in file/folder review. It sends selected
document closures to one atomic library tree operation, rooted at the selected
library folder. Exact directory names are reused; conflicting document names
never overwrite existing records. Aggregate payload, member/depth, catalogue CAS
and native scope checks apply to hosted and reliable offline writes.

## Admitted representation

The measured sequence XML has a positive `<geneious version="10.0.5">` marker. Document version `1.3-11`, producer `10.0.5` and `isReferenceOnly="false"` are required for these two observed sequence classes:

- `com.biomatters.plugins.ncbi.documents.GenBankNucleotideSequence`
- `com.biomatters.geneious.publicapi.implementations.sequence.DefaultNucleotideSequence`

Only the direct `originalElement/XMLSerialisableRootElement/charSequence` supplies sequence calls. Its exact stored ungapped DNA length must match the direct document `fields/sequence_length`; explicit `fields/topology` supplies linear/circular topology. The observed `fields/sequence_residues` is only a 500-character cache and is never imported as the full sequence. Embedded INSD source records, repositories and excluded/reference-only documents are not alternative sequence sources. Unsupported classes are counted in the loss warning and retained in the original attachment; a container without an admitted sequence is refused.

The [published interval API](https://assets.geneious.com/developer/geneious/javadoc/latest/com/biomatters/geneious/publicapi/documents/sequence/SequenceAnnotationInterval.html) specifies inclusive, normally 1-based endpoints and an explicit direction. Literal `minimumIndex`/`maximumIndex` become zero-based half-open native ranges; `rightToLeft` becomes a native complement. The [annotation API](https://assets.geneious.com/developer/geneious/javadoc/latest/com/biomatters/geneious/publicapi/documents/sequence/SequenceAnnotation.html#getIntervals()) specifies that the listed CDS intervals follow translation order, so ordered joins retain the listed individually directed parts. No sorting, reversal of the part roster or translation-based repair is performed. The current API consulted is 2027.0.1: it corroborates these public semantics, rather than establishing other unobserved 10.0.5 serialization fields.

The observed `beginsBeforeMinimumIndex`/`endsAfterMaximumIndex` flags retain fuzzy native range boundaries. Observed gap-restoration truncation flags are validated as booleans but do not modify the ungapped stored axis. The original source retains those flags. Undirected intervals, out-of-bounds endpoints, unobserved interval fields and between-base forms are retained as unresolved feature locations requiring review; no strand, clipping or origin wrap is guessed. Repeated qualifier values remain repeated. Reserved native attribution/source qualifier namespaces are prefixed as Geneious source assertions rather than accepted as native ledgers.

The File menu exposes **Original .geneious** when an attachment is present; the click rechecks its checksum and bounded ZIP/XML profile. It downloads the original container, including after edits, and does not encode a new Geneious file. MCP `import_sequence_file` selects this same importer with `format: "Geneious"` and exact file bytes in `data_base64` (8 MiB decoded limit).

The original compressed container is retained once in `ImportReport.sources`; imported molecules carry its hash, format and record index. `formats::geneious::original_geneious_bytes(molecule, sources)` checks that package; it returns the unmodified source even after sequence edits, not a Geneious serialization of the current document. Text exports disclose the omitted history/link/repository details. The existing general import and atomic migration owners call the same parser; no new worker/tool or alternate workspace decoder is introduced.

## Bounds and failure behavior

Input and normalized aggregate report: 32 MiB. Single expanded XML member: 16 MiB. At most 1,000 imported sequence documents, 100,000 XML nodes, 64 element levels, 10,000 annotations per sequence, 64 intervals and 128 source qualifiers per annotation. Names/types/qualifier keys are bounded to 4 KiB and other mapped scalar strings to 1 MiB. These are declared admission bounds, not assertions about all Geneious releases.

Borrowed ZIP admission checks local/central agreement, member count/name, encryption/flags, expanded size, directory closure, data descriptor and exact compressed stream closure. CRC is checked after bounded decoding. No path is extracted or opened. ZIP64, unrecognized members/extra fields, archive comments, links, duplicate/traversing names, hidden/trailing data and unsupported compression refuse. Member count is capped at1000 across at most three nested levels; aggregate expanded member bytes are capped at32MiB, with16MiB per XML member. XML depth/elements and DTD/entity declarations are checked before constructing the bounded DOM. Aggregate admission counts the original container once as binary bytes plus normalized models and bounded metadata. Container-wide object inventories stay in the original; per-record metadata retains only the selected object's facts and references. Final native model/report bounds are checked again.

An unrelated ZIP is not a Geneious profile and never falls back to a superseded native workspace decoder. A positively named but malformed or unsupported Geneious candidate fails explicitly.

## Independent corpus check

The research-only originals reside outside the repository under `/big/temp/collagene2-source-recovery/native-format-corpus/geneious-official/members/`. Static observations establish:

| Original | Full DNA | Topology | Annotations | Expanded XML SHA256 |
| --- | ---: | --- | ---: | --- |
| pET26B.geneious | 5,360 | circular | 20 | `cb6c39ab5e7ce30985e83910c628ef125f1bee83ea55ad87f35810212599d909` |
| xynA_PCR_Product.geneious | 987 | linear | 17 | `6f81b6044bdbf77403922a306df6f73ace35193d9eda9aced5bf94f3619797c7` |

After the coherent native harness is built, the ignored `official_research_only_geneious_observations` case can be executed with `COLLAGENE_GENEIOUS_RESEARCH` set to that directory. It checks the independently recorded full-length/topology/annotation facts through the actual parser and confirms original-byte recovery. It is not a vendor/application acceptance test. No compiler or execution result is claimed by this source-only implementation note.
