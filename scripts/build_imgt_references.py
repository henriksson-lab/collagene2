#!/usr/bin/env python3
"""One maintainer-only pinned IMGT V/J reference curator; no runtime dependency.

No network, scientific executable, trained model or query matcher is invoked.
TCR and IG source policies are explicit; unsupported raw evidence is retained.
"""
from dataclasses import dataclass
from pathlib import Path
import argparse
import collections
import hashlib
import json

SOURCE_PINS = {'Homo_sapiens-TRAJ.fasta': 'b48e8adbcb5c73b4f52ac5879575e82d6924d15c6f2aeb81d99163b2f95b20db',
 'Homo_sapiens-TRAV.fasta': '948eaea3ad9723a1fa841416b27e04f6742877e633c0ecbeab8dd0a8a57fd95e',
 'Homo_sapiens-TRBJ.fasta': '7dd9f95f184952aca7fa50bf60770331f5d40ef68257d5caf51c4f5195c08edc',
 'Homo_sapiens-TRBV.fasta': '2e5419c00898f403be31ad67d0c6ee17b3d9f259b49f57fee20efb78cc23a74a',
 'Homo_sapiens-TRDJ.fasta': '528a60fff5902252c0502822fb84679e6be58577a04612e73f1ebb88a2198b05',
 'Homo_sapiens-TRDV.fasta': 'c0bcded1d267bb7b30b171e953232e535702c36c7b0a2c66047fefea7c7156a8',
 'Homo_sapiens-TRGJ.fasta': 'c5102996f27eecdbb3b706f048be3d3b34c0ff3c43713f795e9782bd8f37af5f',
 'Homo_sapiens-TRGV.fasta': 'e20c8d117d2b0ec01a032cd98b51ac0f3768617b2737f7f5ddefa2d49a3c4adf',
 'Mus_musculus-TRAJ.fasta': '039b58c75a693f5db2aa7fbfb4687400f27a7d66d5910b2dfe6e9db53809985a',
 'Mus_musculus-TRAV.fasta': 'aa65e66c0e1fa764443ea7a8dd00033a8dd84b6e5c7e7d50d2288421da1b9324',
 'Mus_musculus-TRBJ.fasta': 'ce2cbf1bca98fd6c44bdc1c1fef6f9b4017af6deabe3f02751020217f9cea1e5',
 'Mus_musculus-TRBV.fasta': '593f742e79beff3d7db9bd80297a7c56a07a4291512dbf3bf73541db3c2c9c7d',
 'Mus_musculus-TRDJ.fasta': '6276c6ea88f4f248fa5c37886a6194a5d6b1b47f1f0927828b4b497e8401ca34',
 'Mus_musculus-TRDV.fasta': '41956333b48e440e2adeaf7b9546a2fe1f60ba7853b2027fb4e1b5067729c49c',
 'Mus_musculus-TRGJ.fasta': 'f94fdc2e01408624ea68f6c805ebb0bb14e1fea7689bdf925c6a384289f68661',
 'Mus_musculus-TRGV.fasta': '842160d7eb875dbd036faeb013d94e595a7bf429a153be54ee400681b7fd6b53',
 'Rattus_norvegicus-IGLV.fasta': '7f77ff12590434645c6f221da9f20fda89c319a60b75d740f943994397a87ed7',
 'Rattus_norvegicus-IGLJ.fasta': '4c8664189c9a991ba74c3a4d6871860508d3ba7bd4edb62882e4fcbf3fba1a39',
 'Oryctolagus_cuniculus-IGLV.fasta': '5229d2749198e296865b5d12bc2f3b835e1a7bf444506636ebbb685170c5d5e8',
 'Oryctolagus_cuniculus-IGLJ.fasta': 'e79862d9569e26b4359eb49b4da9a423e45f7caaca603e5a4ed8be52648b069b',
 'Sus_scrofa-IGLV.fasta': 'cae0a09bab1432b22835522b0557fd59ea2942e45262b9588d7576ea708d1a89',
 'Sus_scrofa-IGLJ.fasta': '2b95582c2630473485ea3a011a8cfbb2c2b84b64e757696637eb33b2e4452169',
 'Rattus_norvegicus-IGHV.fasta': '7adbd32a935b924972539fa682b36cf0ae9665f10176c10b518ec8ac655f0d99',
 'Rattus_norvegicus-IGHJ.fasta': '71c9a290d69f7fbf20f50e380f1d4fbf2f4e652b4a8172d5502654e108c8d76f',
 'Rattus_norvegicus-IGKV.fasta': '0a6f0506fcdfb8b04c541ff1baeb889081fcc1a32598ecbc67117ce014b74bc0',
 'Rattus_norvegicus-IGKJ.fasta': '0edab676c73974096cf51e7c45b77da5760fa0df2493da40294f08d438a162ef',
 'Oryctolagus_cuniculus-IGHV.fasta': 'd5a4a43d67520699671dc0a5dffa0c49830fa2a772ddbbd40eac04b75666ac1c',
 'Oryctolagus_cuniculus-IGHJ.fasta': '70a629ce846c095ae05376cc16538dbdf711b0f53fa276aaa4f9018afa0df28c',
 'Oryctolagus_cuniculus-IGKV.fasta': '3b8a7525e7bdafe9e9693f4874cf94e687aca5f553e83de051795bab33466a52',
 'Oryctolagus_cuniculus-IGKJ.fasta': '6e754119a10109c55d928733ab896989d63fabe1402a01fbddcec684548b9b51',
 'Sus_scrofa-IGHV.fasta': '8178b643e16af53f39286d99f57f6695a9a456b7bf1ac6e58ec4c848713cbce3',
 'Sus_scrofa-IGHJ.fasta': '158fe9447833c1c16490f644edfb007d460a66e82f0d12130fe9fe79f70e6096',
 'Sus_scrofa-IGKV.fasta': '3900956987ed37ba61388ab7d5f36970a9039883193f10c59098c1fb30382357',
 'Sus_scrofa-IGKJ.fasta': '916bdcad12b9ffe1674a2e2512bcef15fb58683dab8a3ae9a40f9a823d476613',
 'Mus_musculus-IGHV.fasta': '1749a66a79a762ed6331d330033f39e121afd9bc50a959204e6efae03f52af3d',
 'Mus_musculus-IGHJ.fasta': 'fc0fe0250ad00a8d13e9234301842e1d8cbc0aa96cfb2e2ae358a89cdf225cd8',
 'Mus_musculus-IGKV.fasta': '30b0903bfc88675a5ac80778beffaaaa53bfbd4baec53a70e021695a24254a6a',
 'Mus_musculus-IGKJ.fasta': '8d57fd67223d5198890dfc44f79b08a47a14e2673ff5bb2a0f6485e82b1e5745',
 'Mus_musculus-IGLV.fasta': '8d129225a0c75b4374353197185823caa9e5216e883c20be49d0191dd3299624',
 'Mus_musculus-IGLJ.fasta': '0feca596f9308dafc40f84bb5ce38a3a7dbb6d85349131e315da95e40c825bdd',
 'Vicugna_pacos-IGHV.fasta': '1008c346a4c3f8c646b843598059d7f2d9a631727014f82b3c9a710b5e403453',
 'Vicugna_pacos-IGHJ.fasta': 'bfbfe40904f033eb82b3efd1ee907ac311af86e9b020cfdf0f72263e9ff50145',
 'Macaca_mulatta-IGHV.fasta': 'a8a2b14784d670176130fb660ddfa72f4932e8949adf3ef3310a8e5b699cc5d1',
 'Macaca_mulatta-IGHJ.fasta': '6eecc74c88696075b4f2d2ca81e26fc42143b0a80a03bd51e111bf68fe5d9fd5',
 'Macaca_mulatta-IGKV.fasta': '5a0f00a8dfb2996b191561877a26ed7fd5eea289fe94a97ebe2d31f12998c8c8',
 'Macaca_mulatta-IGKJ.fasta': 'aa0553fbb527132399ea448f9d8f2238db743537b79387b0897dff6989ea54fe',
 'Macaca_mulatta-IGLV.fasta': '79f93801ef4fe58d06d7e8b644afb328f7673f39ec13729852dffd028b55bc73',
 'Macaca_mulatta-IGLJ.fasta': '8d270a16409a34fae4809bc99dd2d1fa9b6fa05ccc50d0ea5448df23445fbe72'}

PROFILES = [{'version': 5,
  'id': 'imgt-human-tcr-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Homo sapiens', 'taxonomy_id': 'NCBITAXON:9606'},
  'cohort': 'Provider human TCR reference sets',
  'source_policy': {'PinnedColumns': {'gapped_sha256': '17ad15dd2e83b749960c518c2f1bbfd554279c4238de8e20b4297ac6b9fa6ae9',
                                      'column_policy': 'Provider IMGT-gapped V coding grid through '
                                                       '104; exact ordered named labels 1..104. '
                                                       'Mouse TRA/TRD additionally retain 8A and '
                                                       '84A, following IMGT release 201145-2 (10 '
                                                       'November 2011). Raw triplet ordinals never '
                                                       'substitute for these labels. Source '
                                                       'headers retain functionality, strain, '
                                                       'genomic interval and corrections; no '
                                                       'chain/activity inference. A partial3-prime '
                                                       'record is retained only when its complete '
                                                       'source grid through actual104 remains '
                                                       'concrete/codon-consistent; partial5-prime '
                                                       'occupancy is not inferred. Exact '
                                                       'accession+allele identifies each record; '
                                                       'raw foreign taxa are retained as explicit '
                                                       'exclusions, never silently merged by gene '
                                                       'label.',
                                      'j_phase_policy': 'IMGT FASTA codon-start phase; unique '
                                                        'in-frame J-PHE FGxG, actual complete '
                                                        'codons 118 through at most 129; terminal '
                                                        'partial bases stay unnumbered. This is '
                                                        'conditional reference correspondence, not '
                                                        'evidence of rearrangement, expression or '
                                                        'function. Exact accession+allele '
                                                        'identifies each record; raw foreign taxa '
                                                        'are retained as explicit exclusions, '
                                                        'never silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'human TRA/TRB/TRG/TRD source-scoped V-prefix and J-FR4 reference facts; no '
           'D/rearrangement/productivity classification',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'tcr',
  'provider_species': 'Homo_sapiens',
  'title': 'human',
  'groups': ['TRA', 'TRB', 'TRG', 'TRD'],
  'v_insertions': {}},
 {'version': 5,
  'id': 'imgt-mouse-tcr-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Mus musculus', 'taxonomy_id': 'NCBITAXON:10090'},
  'cohort': 'Provider mixed mouse strain/hybrid reference sets; source headers retain actual '
            'strain, no C57BL/6J substitution',
  'source_policy': {'PinnedColumns': {'gapped_sha256': '7209b510c56e8dd82cae1a8d424b93a85d2a4f685819839df93cbf8c4191b10a',
                                      'column_policy': 'Provider IMGT-gapped V coding grid through '
                                                       '104; exact ordered named labels 1..104. '
                                                       'Mouse TRA/TRD additionally retain 8A and '
                                                       '84A, following IMGT release 201145-2 (10 '
                                                       'November 2011). Raw triplet ordinals never '
                                                       'substitute for these labels. Source '
                                                       'headers retain functionality, strain, '
                                                       'genomic interval and corrections; no '
                                                       'chain/activity inference. A partial3-prime '
                                                       'record is retained only when its complete '
                                                       'source grid through actual104 remains '
                                                       'concrete/codon-consistent; partial5-prime '
                                                       'occupancy is not inferred. Exact '
                                                       'accession+allele identifies each record; '
                                                       'raw foreign taxa are retained as explicit '
                                                       'exclusions, never silently merged by gene '
                                                       'label.',
                                      'j_phase_policy': 'IMGT FASTA codon-start phase; unique '
                                                        'in-frame J-PHE FGxG, actual complete '
                                                        'codons 118 through at most 129; terminal '
                                                        'partial bases stay unnumbered. This is '
                                                        'conditional reference correspondence, not '
                                                        'evidence of rearrangement, expression or '
                                                        'function. Exact accession+allele '
                                                        'identifies each record; raw foreign taxa '
                                                        'are retained as explicit exclusions, '
                                                        'never silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'mouse TRA/TRB/TRG/TRD source-scoped V-prefix and J-FR4 reference facts; no '
           'D/rearrangement/productivity classification',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'tcr',
  'provider_species': 'Mus_musculus',
  'title': 'mouse',
  'groups': ['TRA', 'TRB', 'TRG', 'TRD'],
  'v_insertions': {'TRA': [[8, 'A'], [84, 'A']], 'TRD': [[8, 'A'], [84, 'A']]}},
 {'version': 5,
  'id': 'imgt-rat-ig-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Rattus norvegicus', 'taxonomy_id': 'NCBITAXON:10116'},
  'cohort': 'Provider Rattus norvegicus IGH/IGK/IGL source records; actual accession/strain '
            'markers remain per-header. Mixed sources are not a phased individual or uniform '
            'strain/cohort.',
  'source_policy': {'PinnedColumns': {'gapped_sha256': '70543f90aa9b53fa07af0a78b9c181b4086f793f5d177477655e18a2c2b442a1',
                                      'column_policy': 'Exact IMGT/V-QUEST release202643-4 source '
                                                       'V-REGION gapped coding grid, named1..104; '
                                                       'concrete stop-free complete prefix codons. '
                                                       'F/ORF/P categories are documentary, not '
                                                       'sole inclusion/exclusion or function '
                                                       'verdicts. Observed atypical anchors remain '
                                                       'source facts and the native '
                                                       'canonical-anchor model gate remains '
                                                       'explicit. Raw accession rev-compl denotes '
                                                       'extraction orientation; IMGT reference '
                                                       'output is already coding5-prime to3-prime. '
                                                       'No raw header is repaired or replaced. '
                                                       'Only the exact8 IGLV headers leave '
                                                       'phase/coordinates blank. Their exact '
                                                       'separately pinned primary gene table and '
                                                       'allele-specific numbered data establish '
                                                       'this register; no generic blank-phase '
                                                       'default. All8 IGLV primary pages mark '
                                                       'position1 leader/V cleavage uncertain. Rat '
                                                       'register evidence SHA256 '
                                                       '7c401a9fe0539db2600ffc6ba904e35032023d88c6debf817c19a464606a90fb. '
                                                       'Partial3-prime V records are usable only '
                                                       'when their full declared prefix through '
                                                       'actual named104 is '
                                                       'complete/concrete/codon-consistent. The '
                                                       'retained partial marker does not establish '
                                                       'a full V-region/domain or downstream tail. '
                                                       'Partial5-prime occupancy is not inferred. '
                                                       'Rat IGH exact106columns include CDR1 '
                                                       'decimal32.1 (V-QUEST release201631-4 '
                                                       'replaces35.1) and FR3 102A from primary '
                                                       'named register; reference storage is not a '
                                                       'universal13residue loop rule. Exact '
                                                       'accession+allele identifies each record; '
                                                       'raw foreign taxa are retained as explicit '
                                                       'exclusions, never silently merged by gene '
                                                       'label.',
                                      'j_phase_policy': 'Exact IMGT FASTA codon-start phase and '
                                                        'unique in-frame heavy J-TRP/WGxG or light '
                                                        'J-PHE/FGxG reference anchor; only actual '
                                                        'complete codons receive '
                                                        'conditional118..129 labels. Terminal '
                                                        'partial calls stay unnumbered. Native J '
                                                        'gene_start/end refer to the extracted '
                                                        'sequence, not a genomic projection. No '
                                                        'motif repair, function or expression '
                                                        'claim. IGLJ3*01 raw genomic '
                                                        'header178078..178117 spans40 while '
                                                        'sequence/header length is38; the '
                                                        'disagreement is retained, not repaired. '
                                                        'Native extracted interval1..38 and '
                                                        'actual10 complete codons remain '
                                                        'supported; genomic association is '
                                                        'unverified. Exact accession+allele '
                                                        'identifies each record; raw foreign taxa '
                                                        'are retained as explicit exclusions, '
                                                        'never silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'rat IGH/IGK/IGL reference-directory release202643-4 V-prefix and conditional J-FR4 '
           'coding facts; no D/rearrangement, source identity or receptor activity inference',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'ig',
  'provider_species': 'Rattus_norvegicus',
  'title': 'rat',
  'groups': ['IGH', 'IGK', 'IGL'],
  'v_insertions': {'IGH': [[32, 1], [102, 'A']]}},
 {'version': 5,
  'id': 'imgt-rabbit-ig-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Oryctolagus cuniculus', 'taxonomy_id': 'NCBITAXON:9986'},
  'cohort': 'Provider Oryctolagus cuniculus IGH/IGK/IGL source records; actual accession/strain '
            'markers remain per-header. Mixed sources are not a phased individual or uniform '
            'strain/cohort.',
  'source_policy': {'PinnedColumns': {'gapped_sha256': '11d4796d3345307c9ba6ad03f06cd3a6282bf0618d8279e757c5dd0329c6fd0a',
                                      'column_policy': 'Exact IMGT/V-QUEST release202643-4 source '
                                                       'V-REGION gapped coding grid, named1..104; '
                                                       'concrete stop-free complete prefix codons. '
                                                       'F/ORF/P categories are documentary, not '
                                                       'sole inclusion/exclusion or function '
                                                       'verdicts. Observed atypical anchors remain '
                                                       'source facts and the native '
                                                       'canonical-anchor model gate remains '
                                                       'explicit. Raw accession rev-compl denotes '
                                                       'extraction orientation; IMGT reference '
                                                       'output is already coding5-prime to3-prime. '
                                                       'No raw header is repaired or replaced. '
                                                       'Partial3-prime V records are usable only '
                                                       'when their full declared prefix through '
                                                       'actual named104 is '
                                                       'complete/concrete/codon-consistent. The '
                                                       'retained partial marker does not establish '
                                                       'a full V-region/domain or downstream tail. '
                                                       'Partial5-prime occupancy is not inferred. '
                                                       'Exact accession+allele identifies each '
                                                       'record; raw foreign taxa are retained as '
                                                       'explicit exclusions, never silently merged '
                                                       'by gene label.',
                                      'j_phase_policy': 'Exact IMGT FASTA codon-start phase and '
                                                        'unique in-frame heavy J-TRP/WGxG or light '
                                                        'J-PHE/FGxG reference anchor; only actual '
                                                        'complete codons receive '
                                                        'conditional118..129 labels. Terminal '
                                                        'partial calls stay unnumbered. Native J '
                                                        'gene_start/end refer to the extracted '
                                                        'sequence, not a genomic projection. No '
                                                        'motif repair, function or expression '
                                                        'claim. Exact accession+allele identifies '
                                                        'each record; raw foreign taxa are '
                                                        'retained as explicit exclusions, never '
                                                        'silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'rabbit IGH/IGK/IGL reference-directory release202643-4 V-prefix and conditional J-FR4 '
           'coding facts; no D/rearrangement, source identity or receptor activity inference',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'ig',
  'provider_species': 'Oryctolagus_cuniculus',
  'title': 'rabbit',
  'groups': ['IGH', 'IGK', 'IGL'],
  'v_insertions': {}},
 {'version': 5,
  'id': 'imgt-pig-ig-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Sus scrofa', 'taxonomy_id': 'NCBITAXON:9823'},
  'cohort': 'Provider Sus scrofa IGH/IGK/IGL source records; actual accession/strain markers '
            'remain per-header. Mixed sources are not a phased individual or uniform '
            'strain/cohort.',
  'source_policy': {'PinnedColumns': {'gapped_sha256': 'd435b3b1274798290ff37a744a854a2c6bf585edcf9fe4bb22726ad3c3e8722a',
                                      'column_policy': 'Exact IMGT/V-QUEST release202643-4 source '
                                                       'V-REGION gapped coding grid, named1..104; '
                                                       'concrete stop-free complete prefix codons. '
                                                       'F/ORF/P categories are documentary, not '
                                                       'sole inclusion/exclusion or function '
                                                       'verdicts. Observed atypical anchors remain '
                                                       'source facts and the native '
                                                       'canonical-anchor model gate remains '
                                                       'explicit. Raw accession rev-compl denotes '
                                                       'extraction orientation; IMGT reference '
                                                       'output is already coding5-prime to3-prime. '
                                                       'No raw header is repaired or replaced. '
                                                       'Partial3-prime V records are usable only '
                                                       'when their full declared prefix through '
                                                       'actual named104 is '
                                                       'complete/concrete/codon-consistent. The '
                                                       'retained partial marker does not establish '
                                                       'a full V-region/domain or downstream tail. '
                                                       'Partial5-prime occupancy is not inferred. '
                                                       'Exact accession+allele identifies each '
                                                       'record; raw foreign taxa are retained as '
                                                       'explicit exclusions, never silently merged '
                                                       'by gene label.',
                                      'j_phase_policy': 'Exact IMGT FASTA codon-start phase and '
                                                        'unique in-frame heavy J-TRP/WGxG or light '
                                                        'J-PHE/FGxG reference anchor; only actual '
                                                        'complete codons receive '
                                                        'conditional118..129 labels. Terminal '
                                                        'partial calls stay unnumbered. Native J '
                                                        'gene_start/end refer to the extracted '
                                                        'sequence, not a genomic projection. No '
                                                        'motif repair, function or expression '
                                                        'claim. Exact accession+allele identifies '
                                                        'each record; raw foreign taxa are '
                                                        'retained as explicit exclusions, never '
                                                        'silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'pig IGH/IGK/IGL reference-directory release202643-4 V-prefix and conditional J-FR4 '
           'coding facts; no D/rearrangement, source identity or receptor activity inference',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'ig',
  'provider_species': 'Sus_scrofa',
  'title': 'pig',
  'groups': ['IGH', 'IGK', 'IGL'],
  'v_insertions': {}},
 {'version': 5,
  'id': 'imgt-mouse-ig-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Mus musculus', 'taxonomy_id': 'NCBITAXON:10090'},
  'cohort': 'Provider Mus_musculus directory, restricted to actual Mus musculus raw species '
            'declarations; mixed strains/hybrids retain exact source headers. Foreign Mus spretus '
            'records remain explicit exclusions; no C57BL/6J substitution.',
  'source_policy': {'PinnedColumns': {'gapped_sha256': 'ec5a0470d9be6875131a8048ded73d9cf5c769dd813e51cad431a722e4c1a6b9',
                                      'column_policy': 'Exact phase1 IMGT-gapped source V coding '
                                                       'grid through named104, including only '
                                                       'explicitly pinned additional columns. '
                                                       'Complete stop-free concrete prefix remains '
                                                       'scoped evidence even if source is '
                                                       'partial3prime after104; missing5prime, '
                                                       'ambiguous/splitgap/correction evidence '
                                                       'refused. No raw triplet ordinal '
                                                       'substitution. Source reference already '
                                                       'coding5prime->3prime; rev-compl refers '
                                                       'accession orientation. Named source '
                                                       'positions, not human reference '
                                                       'substitution. Exact accession+allele '
                                                       'identifies each record; raw foreign taxa '
                                                       'are retained as explicit exclusions, never '
                                                       'silently merged by gene label.',
                                      'j_phase_policy': 'Exact source codon-start1..3 and unique '
                                                        'phase-matched heavyWGxG or lightFGxG '
                                                        'anchor. Complete actual tail codons '
                                                        'receive conditional118..129 labels; no '
                                                        'residue invented from trailing partial '
                                                        'DNA and no arbitrary '
                                                        'extension/truncation. Unresolved anchors '
                                                        'remain omitted with exact raw source '
                                                        'evidence; no functionality label alone '
                                                        'grants admission. Exact accession+allele '
                                                        'identifies each record; raw foreign taxa '
                                                        'are retained as explicit exclusions, '
                                                        'never silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'Mus musculus IGH/IGK/IGL exact source V-prefix and J/FR4 facts, including admitted '
           'finite Kabat/Chothia correspondence and North regions; no inferred source identity, '
           'rearrangement or activity. Raw foreign mouse taxa are explicitly excluded, not '
           'substituted.',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'ig',
  'provider_species': 'Mus_musculus',
  'title': 'mouse',
  'groups': ['IGH', 'IGK', 'IGL'],
  'v_insertions': {}},
 {'version': 5,
  'id': 'imgt-alpaca-igh-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Vicugna pacos', 'taxonomy_id': 'NCBITAXON:30538'},
  'cohort': 'Alpaca source IGH germline alleles, including source records associated with '
            'conventional VH/VHH research; no sequence-hallmark classification or '
            'VHH/function/HCAb identity assertion',
  'source_policy': {'PinnedColumns': {'gapped_sha256': 'ac2b6d3a59681f355cf98e020cd3a7e59aa47ee9be85845c263003f99ca9d307',
                                      'column_policy': 'Exact phase1 IMGT-gapped source V coding '
                                                       'grid through named104, including only '
                                                       'explicitly pinned additional columns. '
                                                       'Complete stop-free concrete prefix remains '
                                                       'scoped evidence even if source is '
                                                       'partial3prime after104; missing5prime, '
                                                       'ambiguous/splitgap/correction evidence '
                                                       'refused. No raw triplet ordinal '
                                                       'substitution. Source reference already '
                                                       'coding5prime->3prime; rev-compl refers '
                                                       'accession orientation. Named source '
                                                       'positions, not human reference '
                                                       'substitution. Exact accession+allele '
                                                       'identifies each record; raw foreign taxa '
                                                       'are retained as explicit exclusions, never '
                                                       'silently merged by gene label.',
                                      'j_phase_policy': 'Exact source codon-start1..3 and unique '
                                                        'phase-matched heavyWGxG or lightFGxG '
                                                        'anchor. Complete actual tail codons '
                                                        'receive conditional118..129 labels; no '
                                                        'residue invented from trailing partial '
                                                        'DNA and no arbitrary '
                                                        'extension/truncation. Unresolved anchors '
                                                        'remain omitted with exact raw source '
                                                        'evidence; no functionality label alone '
                                                        'grants admission. Exact accession+allele '
                                                        'identifies each record; raw foreign taxa '
                                                        'are retained as explicit exclusions, '
                                                        'never silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'alpaca IGH exact source V-prefix and J/FR4 facts; no rearrangement, VHH status, '
           'expression, physical function or non-IMGT alternate scheme admission',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'ig',
  'provider_species': 'Vicugna_pacos',
  'title': 'alpaca',
  'groups': ['IGH'],
  'v_insertions': {}},
 {'version': 5,
  'id': 'imgt-rhesus-ig-202643-4',
  'edition': '202643-4',
  'taxonomy': {'scientific_name': 'Macaca mulatta', 'taxonomy_id': 'NCBITAXON:9544'},
  'cohort': 'Provider rhesus mixed genomic source releases/individuals; raw source labels retain '
            'actual cohort/strain, no OGRDB release or phased-individual substitution',
  'source_policy': {'PinnedColumns': {'gapped_sha256': '36d78fe655f55a23b4e0a7d81156f813ce63d6ba1ecb7a318d39524a10a970c0',
                                      'column_policy': 'Exact phase1 IMGT-gapped source V coding '
                                                       'grid through named104, including only '
                                                       'explicitly pinned additional columns. '
                                                       'Complete stop-free concrete prefix remains '
                                                       'scoped evidence even if source is '
                                                       'partial3prime after104; missing5prime, '
                                                       'ambiguous/splitgap/correction evidence '
                                                       'refused. No raw triplet ordinal '
                                                       'substitution. Source reference already '
                                                       'coding5prime->3prime; rev-compl refers '
                                                       'accession orientation. Named source '
                                                       'positions, not human reference '
                                                       'substitution. IGH15A/26A from primary '
                                                       'release202113-2,30March2021; IGK20A and '
                                                       'IGL20A/50A/50B from fixed primary labeled '
                                                       'reference displays; exact URLs/hashes in '
                                                       'named-column-facts.json. Exact '
                                                       'accession+allele identifies each record; '
                                                       'raw foreign taxa are retained as explicit '
                                                       'exclusions, never silently merged by gene '
                                                       'label.',
                                      'j_phase_policy': 'Exact source codon-start1..3 and unique '
                                                        'phase-matched heavyWGxG or lightFGxG '
                                                        'anchor. Complete actual tail codons '
                                                        'receive conditional118..129 labels; no '
                                                        'residue invented from trailing partial '
                                                        'DNA and no arbitrary '
                                                        'extension/truncation. Unresolved anchors '
                                                        'remain omitted with exact raw source '
                                                        'evidence; no functionality label alone '
                                                        'grants admission. Exact accession+allele '
                                                        'identifies each record; raw foreign taxa '
                                                        'are retained as explicit exclusions, '
                                                        'never silently merged by gene label.'}},
  'license': 'CC-BY-4.0',
  'license_url': 'https://creativecommons.org/licenses/by/4.0/',
  'scope': 'rhesus IGH/IGK/IGL exact source V-prefix and J/FR4 facts; no rearrangement, VHH '
           'status, expression, physical function or non-IMGT alternate scheme admission',
  'j_label_rule': 'IMGT-118-source-complete-J-codons',
  'kind': 'ig',
  'provider_species': 'Macaca_mulatta',
  'title': 'rhesus',
  'groups': ['IGH', 'IGK', 'IGL'],
  'v_insertions': {'IGH': [[15, 'A'], [26, 'A']],
                   'IGK': [[20, 'A']],
                   'IGL': [[20, 'A'], [50, 'A'], [50, 'B']]}}]

RAT_GRID_SHA256 = '7c401a9fe0539db2600ffc6ba904e35032023d88c6debf817c19a464606a90fb'


MAX_SOURCE_BYTES = 512 * 1024
MAX_INPUT_BYTES = 2 * 1024 * 1024
MAX_CORPUS_BYTES = 4 * 1024 * 1024
TABLE = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def pos(number, insertion=None):
    return {'number': number, 'insertion': 'None' if insertion is None else {
        'Decimal' if isinstance(insertion, int) else 'Letters': insertion}}


def translate(dna):
    require(len(dna) % 3 == 0 and set(dna) <= set('ACGT'), 'complete concrete codons')
    residues = []
    for offset in range(0, len(dna), 3):
        index = 0
        for base in dna[offset:offset + 3]:
            index = index * 4 + 'TCAG'.index(base)
        residues.append(TABLE[index])
    return ''.join(residues)


@dataclass(frozen=True)
class SourceData:
    filename: str
    sha256: str
    maximum_bytes: int = MAX_SOURCE_BYTES

    def read(self, directory):
        # Admission precedes JSON/FASTA decoding or unbounded source copying.
        with (directory / self.filename).open('rb') as handle:
            raw = handle.read(self.maximum_bytes + 1)
        require(len(raw) <= self.maximum_bytes, f'{self.filename}: source byte bound')
        require(hashlib.sha256(raw).hexdigest() == self.sha256,
                f'{self.filename}: exact pinned source bytes')
        return raw

    def records(self, raw):
        result = []
        for block in raw.decode('utf-8').split('>')[1:]:
            header, *lines = block.splitlines()
            sequence = ''.join(lines).upper()
            require(len(header) <= 4096 and len(sequence) <= 4096, 'source header/sequence bound')
            require(len(result) < 1024, 'source record bound')
            fields = header.split('|')
            if fields[-1] == '':
                fields.pop()
            require(len(fields) == 15, 'exact IMGT 15-field source header')
            result.append((header, fields, sequence))
        require(result, 'nonempty source records')
        require(len({(fields[0], fields[1]) for _, fields, _ in result}) == len(result),
                'unique exact accession/allele source records')
        return result


def v_labels(profile, locus):
    # Explicit primary source-grid facts only, never a correction inferred from
    # anchor offsets, total array length, taxonomy or another reference sequence.
    additions = profile['v_insertions'].get(locus, [])
    require(len(additions) <= 24 and len({(n, str(s)) for n, s in additions}) == len(additions),
            'bounded unique named source insertions')
    require(all(1 <= n <= 104 and (isinstance(s, int) and s == 1
                or isinstance(s, str) and s in ['A', 'B']) for n, s in additions),
            'explicit primary source insertion syntax')
    labels = []
    for number in range(1, 105):
        labels.append(pos(number))
        labels.extend(pos(number, suffix) for n, suffix in additions if n == number)
    return labels


def rat_grid_proof(fields, protein, sequence, evidence):
    # This is the exact eight-reference primary numbered-data policy. It never
    # supplies a default for an arbitrary missing phase or unknown source.
    record = evidence.get(fields[1])
    if record is None or fields[0] != record['accession']:
        return False
    if fields[5].strip() or fields[7].strip():
        return False
    if not record['position1_leader_cleavage_uncertain']:
        return False
    start, end = record['accession_interval_one_based_inclusive']
    if len(sequence.replace('.', '')) != end - start + 1:
        return False
    return all(protein[p['position'] - 1] == p['residue']
               for p in record['observed_named_positions'])


def derive_v(profile, locus, header, fields, sequence, source, reference, evidence):
    labels = v_labels(profile, locus)
    dna = sequence[:len(labels) * 3]
    rat_blank = profile['provider_species'] == 'Rattus_norvegicus' and not fields[7].strip()
    if fields[7] != '1' and not rat_blank:
        return None, 'Non-1 V codon start requires source-specific aligned-label evidence.', {}
    if len(dna) != len(labels) * 3:
        return None, 'Reference does not supply the complete source-declared V grid through C104.', {}
    if any(base not in 'ACGT.' for base in dna):
        return None, 'Ambiguous V coding calls do not establish concrete reference residues.', {}
    codons = [dna[n:n + 3] for n in range(0, len(dna), 3)]
    if any('.' in codon and codon != '...' for codon in codons):
        return None, 'Split-gap source codon requires explicit nucleotide-to-label curation.', {}
    protein = ''.join('-' if codon == '...' else translate(codon) for codon in codons)
    if rat_blank and not rat_grid_proof(fields, protein, sequence, evidence):
        return None, 'Exact primary rat numbered-register evidence is missing; no blank-phase fallback.', {}
    if fields[13].strip() == "partial in 3'" and codons[-1] == '...':
        return None, 'A partial3-prime source does not establish actual named104 occupancy.', {}
    if '*' in protein:
        return None, 'A stop codon prevents a complete stop-free V-prefix reference model; raw functionality label retained.', {}
    occupied = [label for label, residue in zip(labels, protein) if residue != '-']
    cdrs = []
    for kind, low, high in [(1, 27, 38), (2, 56, 65)]:
        selected = [index for index, label in enumerate(occupied) if low <= label['number'] <= high]
        if not selected:
            return None, 'No occupied source CDR interval in the complete V-prefix grid.', {}
        cdrs.append({'kind': kind, 'start': selected[0], 'end': selected[-1] + 1})
    anchors = {number: labels.index(pos(number)) for number in [23, 41, 104]}
    entry = {
        'source': source, 'allele_ref': reference, 'allele_id': fields[0] + ':' + fields[1],
        'label': fields[1], 'release_version': 2026434, 'source_header': header,
        'aligned_nucleotides': dna, 'aligned_protein': protein, 'alignment_labels': labels,
        'cdrs': cdrs, 'non_cysteine_anchors': [number for number in [23, 104]
                                           if protein[anchors[number]] != 'C'],
    }
    observation = {
        'named_column_count': len(labels),
        'anchor_codons': {str(number): dna[index * 3:index * 3 + 3]
                         for number, index in anchors.items()},
    }
    return entry, None, observation


def derive_j(locus, header, fields, sequence, source, reference):
    if fields[7] not in ['1', '2', '3']:
        return None, 'J codon start is not concrete 1..3.', {}
    if any(base not in 'ACGT' for base in sequence):
        return None, 'Ambiguous or gapped J calls do not establish a concrete complete-codon tail.', {}
    phase = int(fields[7]) - 1
    end = phase + (len(sequence) - phase) // 3 * 3
    protein = translate(sequence[phase:end])
    anchor_residue = 'W' if locus == 'IGH' else 'F'
    anchors = [index for index in range(len(protein) - 3)
               if protein[index] == anchor_residue and protein[index + 1] == 'G' and protein[index + 3] == 'G']
    if len(anchors) != 1:
        return None, 'A unique in-frame source heavy WGxG / light FGxG reference anchor is not established.', {}
    offset = phase + anchors[0] * 3
    tail = protein[anchors[0]:]
    if '*' in tail or not 10 <= len(tail) <= 12:
        return None, 'Source complete J-anchor tail lies outside admitted 10..12 stop-free codons; no truncation or synthetic extension.', {}
    entry = {
        'source': source, 'allele_ref': reference, 'allele_id': fields[0] + ':' + fields[1],
        'label': fields[1], 'release_version': 2026434, 'source_header': header,
        'original_sequence': sequence, 'coding_nucleotides': sequence,
        'gene_start': 1, 'gene_end': len(sequence), 'provider_codon_frame': int(fields[7]),
        'provider_j_cdr3_end': offset + 1, 'anchor_offset': offset,
        'fr4_nucleotides': sequence[offset:end], 'fr4_protein': tail,
        'fr4_positions': [pos(n) for n in range(118, 118 + len(tail))],
        'trailing_nucleotides': sequence[end:],
    }
    return entry, None, {'anchor_offset': offset, 'complete_tail': tail,
                         'trailing_partial': sequence[end:]}


def build(profile, source_directory, evidence):
    sources, vs, js, observations = [], [], [], []
    source_bytes = bytearray()
    for locus in profile['groups']:
        for region in ['V', 'J']:
            group = locus + region
            species = profile['provider_species']
            filename = species + '-' + group + '.fasta'
            data = SourceData(filename, SOURCE_PINS[filename])
            raw = data.read(source_directory)
            require(len(raw) <= MAX_INPUT_BYTES - len(source_bytes), 'aggregate source bytes')
            source_bytes.extend(raw)
            records = data.records(raw)
            index = len(sources)
            source = {
                'set_id': f'IMGT:{species}:{group}:202643-4',
                'set_ref': f'IMGT/V-QUEST {species} {group} release202643-4',
                'release_version': 2026434, 'release_date': '2026-10-22',
                'species': species.replace('_', ' '),
                'taxonomy_id': profile['taxonomy']['taxonomy_id'], 'locus': locus,
                'author': 'IMGT, Université de Montpellier and CNRS',
                'url': f'https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory/{species}/{"TR" if profile["kind"] == "tcr" else "IG"}/{group}.fasta',
                'sha256': SOURCE_PINS[filename], 'original_records': len(records),
                'v_records': 0, 'j_records': 0, 'excluded': [],
            }
            for header, fields, sequence in records:
                reference = f'IMGT:{species}:{group}:{fields[0]}:{fields[1]}'
                observation = {'file': filename, 'header': header, 'allele_ref': reference,
                               'raw_characters': len(sequence), 'functionality': fields[3]}
                reason = None
                partial = fields[13].strip()
                actual_taxon = fields[2].split('_', 1)[0].strip()
                if actual_taxon != profile['taxonomy']['scientific_name']:
                    reason = ('Raw source taxon ' + actual_taxon + ' differs from this explicitly selected ' +
                              profile['taxonomy']['scientific_name'] + ' corpus; no taxonomy substitution.')
                elif partial and not (region == 'V' and partial == "partial in 3'"):
                    reason = 'Source partial5-prime or unsupported partial interval cannot establish the complete named coding prefix.'
                elif fields[8].strip() or fields[9].strip() or fields[10].strip():
                    reason = 'Source additions/removals/corrections require separate pinned coordinate curation; raw header retained.'
                elif fields[14].strip() not in ['', 'rev-compl']:
                    reason = 'Source accession orientation marker is unsupported; raw header retained.'
                if reason is None:
                    if region == 'V':
                        entry, reason, facts = derive_v(profile, locus, header, fields, sequence, index, reference, evidence)
                    else:
                        entry, reason, facts = derive_j(locus, header, fields, sequence, index, reference)
                    if entry is not None:
                        (vs if region == 'V' else js).append(entry)
                        source['v_records' if region == 'V' else 'j_records'] += 1
                        observation.update(facts)
                if reason is not None:
                    source['excluded'].append({'allele_ref': reference, 'reason': reason, 'sequence_type': region})
                observation['omission_reason'] = reason
                observations.append(observation)
            require(len(source['excluded']) <= 256, 'bounded source exclusions')
            sources.append(source)
    metadata = {key: value for key, value in profile.items()
                if key not in ['kind', 'provider_species', 'title', 'groups', 'v_insertions']}
    require(metadata['source_policy']['PinnedColumns']['gapped_sha256'] == hashlib.sha256(source_bytes).hexdigest(),
            'exact combined source policy pin')
    result = dict(metadata, sources=sources, v_entries=vs, j_entries=js)
    return result, observations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scope', choices=['tcr', 'ig'], required=True)
    parser.add_argument('--source-directory', type=Path, required=True)
    parser.add_argument('--crate-directory', type=Path, required=True)
    parser.add_argument('--rat-evidence', type=Path)
    args = parser.parse_args()
    evidence = {}
    if args.scope == 'ig':
        require(args.rat_evidence is not None, 'explicit pinned rat source-register evidence required')
        raw = SourceData(args.rat_evidence.name, RAT_GRID_SHA256).read(args.rat_evidence.parent)
        records = json.loads(raw)['records']
        require(len(records) == 8, 'exact rat register roster')
        evidence = {record['allele']: record for record in records}
        require(len(evidence) == 8, 'unique rat register source bindings')
    observations = {}
    for profile in PROFILES:
        if profile['kind'] != args.scope:
            continue
        corpus, rows = build(profile, args.source_directory, evidence)
        raw = (json.dumps(corpus, separators=(',', ':'), ensure_ascii=False) + '\n').encode()
        require(len(raw) <= MAX_CORPUS_BYTES, 'compact corpus byte bound')
        directory = args.crate_directory / 'data' / corpus['id']
        directory.mkdir(parents=True, exist_ok=True)
        (directory / 'references.json').write_bytes(raw)
        observations[profile['title']] = rows
        print(profile['title'], 'V', len(corpus['v_entries']), 'J', len(corpus['j_entries']),
              'omitted', sum(len(source['excluded']) for source in corpus['sources']), 'bytes', len(raw),
              'FR4lengths', dict(collections.Counter(len(entry['fr4_protein']) for entry in corpus['j_entries'])))
    target = args.crate_directory / 'data' / ('imgt-tcr-202643-4' if args.scope == 'tcr' else 'imgt-ig-202643-4')
    target.mkdir(parents=True, exist_ok=True)
    (target / 'record-observations.json').write_text(json.dumps(observations, indent=2) + '\n')


if __name__ == '__main__':
    main()
