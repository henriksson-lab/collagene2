# Common PCR mixes: manufacturer facts

Reviewed 2026-12-04. These facts identify the selected formulation; they do not
replace the user's template, primer-stock concentrations or chosen reaction volume.
A 25 µL recipe scaled from a published 50 µL recipe is an application calculation.

| Mix | Primary manufacturer instructions | Standard mixture | Cycling and product |
| --- | --- | --- | --- |
| Thermo Phusion HF, F-531S/L | [MAN0012771, Rev C.00, 2018-06-27](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012771_Phusion_HiFi_PCR_MasterMix_100rxn_UG.pdf) | 50 µL: 25 µL 2X mix; each primer 0.5 µM (range 0.2–1 µM). Plasmid 1 pg–10 ng; genomic DNA 50–250 ng. | 98°C 30 s; 25–35 cycles: 98°C 5–10 s, annealing 10–30 s, 72°C 15 s/kb for plasmids or 30 s/kb for complex DNA; 72°C 5–10 min. Blunt product. Annealing temperature uses the manufacturer's calculator or a gradient; this is **not Phusion Plus** with universal 60°C annealing. |
| Thermo Platinum SuperFi II, 12368010/050/250 | [MAN0018860, Rev B.0](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018860_Platinum_SuperFi_II_PCR_MM_UG.pdf) | 50 µL: 25 µL 2X mix; each primer 0.5 µM (0.2 µM for >5 kb genomic/multiplex targets). Plasmid 0.1–10 ng; genomic DNA 5–100 ng. | 98°C 30 s; 25–35 cycles: 98°C 5–10 s, 60°C 10 s, 72°C 15–30 s/kb; 72°C 5 min. Blunt product. For plasmid templates the extension guidance is 15 s/kb. |
| Thermo DreamTaq, K1071/2 | [MAN0012702, Rev B.00, 2016-12-23](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012702_DreamTaq_K1071_UG.pdf) | 50 µL: 25 µL 2X mix; each primer 0.1–1 µM; template 10 pg–1 µg. | 95°C 1–3 min; 25–40 cycles: 95°C 30 s, primer Tm−5°C 30 s, 72°C extension; 72°C 5–15 min. The detailed extension guidance is 1 min/kb; >6 kb uses 68°C. TA-compatible dA-ended products; the manual allows a longer final extension for A-tailing. Do not silently substitute for a declared blunt PCR product. |
| Roche KAPA HiFi HotStart ReadyMix, KK2601/2 / 07958927001 / 07958935001 | [KR0370 v14.22, April 2022](https://rochesequencingstore.com/wp-content/uploads/2023/02/KAPA-HiFi-HotStart-ReadyMix-PCR-Kit-Technical-Data-Sheet_v14-22.pdf); current eLabDoc KR0370 v16.25 (May 2025), document ID `20bd78d2-bc2e-f011-2f91-005056a71a5d`, also reviewed | 25 µL: 12.5 µL 2X mix; 0.75 µL each 10 µM primer (0.3 µM final). Standard-table template starting range: plasmid 0.1–1 ng; genomic 10–100 ng. General guidance also describes 1–10 ng plasmid. | 95°C 3 min (5 min for >70% GC); 15–35 cycles: 98°C 20 s, 60–75°C 15 s, 72°C 15–60 s/kb; 72°C 1 min/kb final. Prefer ≤25 cycles. Manufacturer starting annealing temperature without a gradient: 65°C. Use 15 s extension for ≤1 kb, 30–60 s/kb for longer targets. Blunt product. |

KAPA's current eLabDoc delivery URL contains temporary signed access parameters;
those are intentionally excluded from stored references. The stable manufacturer
PDF above provides the same core mixture and cycling rules. Phusion and KAPA
manuals require removal of proofreading polymerase before a separate A-tailing
reaction. Primer Tm and the thermocycler annealing setting are separate quantities.


Annealing defaults in Collagene use the current template-bound primer domains.
The generic Tm remains the existing SantaLucia nearest-neighbor calculation with
its declared default salt/concentration model. Q5 and classic Phusion use an
independent starting estimate: add 6°C to each primer Tm for domains up to 20 nt,
or 9°C for longer domains; take the lower result and cap it at 72°C. This combines
[SnapGene's published +6–12°C guidance](https://support.snapgene.com/hc/en-us/articles/10242720499220-Can-I-configure-SnapGene-to-show-primer-Tm-values-suitable-for-PCR-polymerases-such-as-Phusion-Phire-and-Q5)
with NEB's short/long primer distinction. It does not reproduce NEB's proprietary
calculator. The interface labels this as an estimate on hover and links to the
[NEB calculator](https://tmcalculator.neb.com/) for independent checking.
DreamTaq uses lower template-binding Tm−5°C; SuperFi II defaults to 60°C and KAPA
to 65°C. Users can override each PCR's temperature. Overrides bind to the template,
full oligos, inferred binding domains and selected polymerase, so a changed design
does not silently reuse the old setting. Unavailable Tm requires an explicit
setting for enzymes without a fixed manufacturer starting temperature.
