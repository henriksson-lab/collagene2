# SnapGene documentary fixture provenance

`gibson_assembly.dna` and its independently supplied `gibson_assembly.fasta` are public synthetic DATA fixtures from sgffp commit `0c613c48d3bcab8ac9020f2bca8d95422cb2c775`, under the accompanying MIT license. Author provenance explicitly describes all collected files as synthetic and separately excludes a proprietary SnapGene vendor example; that proprietary example is not included here.

Source data: https://github.com/merv1n34k/sgffp/tree/0c613c48d3bcab8ac9020f2bca8d95422cb2c775/tests/data

No application or third-party parser code was copied or run. Original format observations independently found product10558, linearized_vector8355 and fragment2283 bases; actual compressed snapshot1/5 match the separate FASTA records case-exactly. Cookie sequence-type/export/import=(1,15,20) identifies the observed on-disk profile, not an established application version or vendor acceptance.

`authored_history.xz` and `authored_large_dictionary.xz` contain original two-node literal XML authored by Collagene, compressed using Python standard-library XZ (presets1 and8 respectively) solely for integrity/resource fixtures. No biological history is asserted. Other packet/XML literals in the Rust tests are independently authored from measured field-layout facts; literal wrap primer intervals have independently computed sequence expectations.

Factual layout references: Damien Goutte-Gattat, Binary sequence formats (2019-08-20, CC-BY-SA3.0), https://incenp.org/dvlpt/docs/binary-sequence-formats/binary-sequence-formats.pdf ; sgffp author format notes https://merv1n34k.github.io/sgffp/format-spec . No publication assets or parser implementation were redistributed.

`rna_source.rna` is the synthetic `tests/data/test.rna` from the same pinned
sgffp commit `0c613c48d3bcab8ac9020f2bca8d95422cb2c775`, under the included MIT
license. Cookie type7/export15/import19 and packet32 were independently observed.
The literal primary sequence has154 characters and18 T characters; the native
RNA reference maps those18 characters to U while preserving the original file.
No particular vendor application producer or acceptance run is asserted.
