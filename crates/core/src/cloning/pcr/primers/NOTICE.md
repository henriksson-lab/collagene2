# Primer salt-correction facts

This directory contains an original Rust implementation under the repository's
MIT license. It does not contain Primer3 code, configuration tables, publisher
figures, supplementary files, or a copied scientific software implementation.

The small independently encoded mathematical parameter set is attributed to:

- SantaLucia J. (1998), DOI https://doi.org/10.1073/pnas.95.4.1460:
  the existing canonical DNA nearest-neighbor model and sodium entropy correction.
- Owczarzy R. et al. (2004), DOI https://doi.org/10.1021/bi034621r:
  sequence-dependent monovalent correction, reproduced as Eq 4 in the 2008 paper.
- Owczarzy R. et al. (2008), DOI https://doi.org/10.1021/bi702363u:
  Eqs 3/4/16–20 and Table 2. Supporting information DOI
  https://doi.org/10.1021/bi702363u.s001 supplies the attributed few validation
  observations in the independently written arithmetic fixtures.

Publisher supplementary metadata identifies the full supplementary work as
CC BY-NC 4.0; the main article is copyright ACS 2008 with ACS AuthorChoice terms.
Those notices do not relicense publisher assets under MIT. No full experimental
table or supplementary asset is distributed here. Our implementation and minimal
factual parameter/observation encoding are independently authored and attributed;
this notice does not claim an unrestricted license over the upstream works.

The parameter revision seals the explicit coefficient facts and our declared
branch equality convention: R < 0.22 is monovalent; 0.22 <= R < 6 is competition;
R >= 6 is magnesium dominant. These empirical branch transitions are not a
physical discontinuity or a calibrated success threshold.

Concentrations are mol/L, logs natural, and temperature corrections reciprocal
kelvin. Effective monovalent is sodium plus potassium plus **protonated** Tris.
No hidden half-Tris or magnesium-to-sodium conversion is performed. The optional
1:1 free-Mg estimate uses Ka = 30000 M^-1 only for declared 50 mM KCl and 5 mM
protonated Tris, the source's approximate 10 mM total-Tris condition. It does not
solve other chelators or changing composition during PCR. Total dNTP is the sum
of all four components. Supplied free Mg remains a declaration, not a measurement
performed by this software.

Mixed-ion computational admission is concrete non-self-complementary paired DNA,
9–60 bases and GC fraction 0.2–0.8; outside fitted length/GC/ion ranges the result
is explicitly extrapolated. The Mg fit used non-self-complementary 10–30 base
blunt duplexes; competition measurements used 15–30 base duplexes and 30–73% GC.
The monovalent fit covered 69 mM–1.02 M sodium. Range membership does not mean
that every combination was measured. Above about 130 mM Mg, the primary work
notes secondary-structure changes; a reported Tm never establishes DNA structure,
physical compatibility, polymerase activity or reaction success. Equal-strand
concentration is an equilibrium-model convention, not inferred template abundance.

Only reference nearest-neighbor DeltaH/DeltaS and explicit temperature-correction
evidence are retained. Mixed-ion correction does not manufacture an entropy or
free-energy estimate. Mismatches, RNA, modified oligos, hairpins/dimers, additives
and proprietary buffer effects are not admitted by this perfect-duplex extension.
The separately admitted isolated internal mismatch family remains sodium-only.
