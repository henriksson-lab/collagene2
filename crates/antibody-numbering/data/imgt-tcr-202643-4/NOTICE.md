# IMGT TCR release 202643-4 — source attribution and scope

Source: IMGT, the international ImMunoGeneTics information system, Université de Montpellier and CNRS. Reference-directory release 202643-4, 22 October 2026; captured 29 November 2026. Exact static source URLs, byte lengths and SHA256 are in capture.json. The complete selected human/mouse TRA/TRB/TRG/TRD V/J FASTA inputs are retained for reproducible offline curation, not a broader IMGT collection.

IMGT data and metadata are published under CC BY 4.0, separately from IMGT tools and trademarks: https://www.imgt.org/about/termsofuse.php and https://creativecommons.org/licenses/by/4.0/ . Attribution and license remain attached to these derived reference data. Collagene's independently written code is MIT; this does not relicense upstream data, papers, figures, software or logos. No IMGT analysis-service software/model, figure or primary-image asset is included.

License review, 29 November 2026: the download directory's older
https://www.imgt.org/download/V-QUEST/README.txt combines software and data under
an academic-use notice and carries a 1995–2019 copyright footer. We rely on the
current Terms of Use's explicit CC BY 4.0 grant for data and metadata to public
and private users, associated there with the July 2026 policy, for this October
2026 data release. The reference-directory page links those current terms. This
records the competing notice; it does not assert that the old README expressly
revokes itself or grant permission to reuse IMGT tools. Upstream attribution and
dataset terms remain distinct from the MIT software license.

Primary metadata definitions: https://www.imgt.org/IMGTindex/Fasta.php ; directory https://www.imgt.org/vquest/refseqh.html ; numbering https://www.imgt.org/IMGTScientificChart/Numbering/IMGTIGVLsuperfamily.html ; region extents https://www.imgt.org/IMGTScientificChart/Nomenclature/IMGT-FRCDRdefinition.html . For mouse TRA/TRD, named insertion columns 8A and 84A follow the reference-directory release note 201145-2, 10 November 2011: https://www.imgt.org/IMGT_vquest/data_releases . Exact accession+allele record identity is retained; source functionality and species/strain text remain exact in each retained header and the observations ledger; they are not expression/activity assertions.

Independent transformations: concrete full V-prefix coding columns through IMGT104 are normalized to uppercase and translated under ordinary code1. Every aligned column carries its actual named IMGT position; mouse TRA/TRD 8A and 84A are retained, including residues where occupied. Complete named104 prefixes may remain usable despite later3-prime partial metadata; missing5-prime/corrected/nonconcrete/stop-containing required prefixes receive explicit reasons, with their raw records retained. F/ORF or parenthesized labels alone do not determine retention. Atypical conserved-anchor facts remain explicit and can be omitted from model training separately.

J references use the explicit source codon-start phase and a unique in-frame J-PHE/FGxG anchor. Only actual complete source codons are labeled conditionally118 through at most129; partial terminal bases remain unnumbered. This is reference correspondence, not inferred rearrangement history, productivity, receptor function or clonotype. Other source tails remain explicit exclusions; no motif repair, synthetic extension or shortening is performed. The raw header retains accession source coordinates; compact J gene_start/gene_end index the retained extracted sequence, never a fabricated genomic contig.

Shared TRAV/DV source sequences remain eligible in each separately declared source locus. Their equality does not distinguish alpha from delta. The mouse corpus is explicitly mixed-strain; a BALB/c or Std:ddY J record is not a C57BL/6J reference. Germline data do not establish source identity for a query. All V/J results retain their mathematical alignment, ambiguity, retention and work limitations. TCR support admits IMGT only; antibody Kabat/Chothia/Martin/North rules are not projected onto TR chains.

The SourcePolicy gapped_sha256 is the SHA256 of exact raw files concatenated within the species in this explicit order: TRA V/J, TRB V/J, TRG V/J, TRD V/J. Each individual source also retains its own raw-byte SHA256 and URL. It is an acquisition identity, not an analysis result or upstream signature.

Current maintainer regeneration uses the one source owner (no external scientific program):

```sh
python3 scripts/build_imgt_references.py --scope tcr --source-directory crates/antibody-numbering/data/imgt-tcr-202643-4/raw --crate-directory crates/antibody-numbering
```

The former dedicated TCR entrypoint is removed; no old CLI alias or wrapper remains. Both TCR corpus byte streams and the complete observations ledger are unchanged by that owner regrouping.
