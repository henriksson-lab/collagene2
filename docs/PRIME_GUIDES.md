# Prime-guide reference sequence design

In the CRISPR panel, select a guide and an independent intended edited target. Enter the literal edit in source coordinates, then expand **Prime-guide sequence design**. Select the installed source-backed profile and declare PBS, RTT and post-edit homology lengths. These choices have no recipe defaults.

The native assessment shows the declared nick geometry and spacer → scaffold → RTT → PBS RNA components. Review the individual PBS, reverse-transcription, edit-coverage, homology and independent-target checks. A target mismatch remains visible; the target never changes the proposed sequence. Source-position links refer to the captured event. Changing the guide, edit, target, profile or lengths invalidates the result and pending exports.

Export full JSON, RNA FASTA, DNA encoding FASTA, SequenceDesign CSV/TSV, HTML or PDF. RNA retains U. DNA encoding tables do not claim primer annealing or create a physical product. Exact profile/scaffold provenance and component origins remain in the native evidence.

The supported profile declares literal SpCas9/H840A reference geometry and a version-pinned scaffold. It does not establish activity, cellular repair, efficiency, PE3 behavior or experimental success. No sampling model is used.

Implementation is source-only pending the combined compiler and execution checks; no graphical acceptance is claimed.
