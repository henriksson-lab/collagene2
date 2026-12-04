# Common cloning kit recipe profiles

Reviewed 4 December 2026 for native HTML/PDF instructions. These are independently
written numeric profiles and concise instructions, not copied vendor protocols.
Source documents and trademarks retain their own rights. DNA stock concentrations
are not inferred. Molecular reconstruction and laboratory instructions remain
separate checks over the same declared workflow.

| Profile | Primary source and admitted facts |
| --- | --- |
| Gibson E2611 | [NEB manual](https://www.neb.com/en-au/-/media/nebus/files/manuals/manuale2611.pdf): 20 µL reaction, 10 µL 2× mix, 50 °C; ordinary two-/three-fragment and four–six-fragment conditions. The one-fragment recircularization preset uses 0.05 pmol in the same 1×/50 °C chemistry; it is a Collagene preset, not a separately claimed vendor-optimized experiment. |
| NEBuilder HiFi E2621 | [NEB manual](https://www.neb.com/-/media/nebus/files/manuals/manuale2621_e5520.pdf): 1× mix, 50 °C; 15 min for small assemblies, 60 min for four or more fragments. The manufacturer's FAQ reports up to eleven inserts. Seven–twelve-fragment presets keep total DNA at 0.5 pmol, distributed equally. |
| In-Fusion Snap 638947 | Manufacturer user manual 071320, pp7–8; [official manual index](https://catalog.takara-bio.co.jp/com/manual_info.php?unitid=U100009465) links [manual](https://www.takarabio.com/resourcedocument/x111002) and [multiple-insert sheet](https://www.takarabio.com/resourcedocument/x111003). The official document endpoint returned403 during review; the manufacturer's dated manual was readable in a [published mirror](https://static.igem.wiki/teams/5363/protocol/in-fusion-snap-assembly-user-manual.pdf). Admitted chemistry: 2 µL 5× mix in10 µL, 50 °C/15 min, followed by transformation/rescue. Preset backbone50 ng; ordinary inserts2× molar, larger-than-vector inserts1×, 150–350 bp inserts3×, 50–150 bp inserts10×. Source-specific optimality is not asserted. |
| Golden Gate M1100 | [NEB NEBridge protocol](https://www.neb.com/protocols/protocol-for-nebridge-ligase-master-mix-neb-m1100): all current BsaI/BsmBI/BbsI/SapI choices use the same explicitly named3× ligase mix profile. 15 µL for two–six fragments,30 µL for seven or more;0.05 pmol each. Restriction enzyme volumes, high-concentration BbsI-HF R3539M, temperature groups, cycle-count groups and terminal60 °C soak follow its tables. No BsaI/BsmBI premix is substituted for BbsI/SapI. |
| TOPO TA | [Thermo Fisher TA protocol](https://www.thermofisher.com/us/en/home/references/protocols/nucleic-acid-amplification-and-expression-profiling/pcr-protocol/cloning-of-taq-polymerase-amplified-pcr-products.html): six-µL chemical-transformation setup, supplied activated vector/salt, five minutes at room temperature. |
| Directional TOPO | [Thermo Fisher MAN0000245,29 March2012](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/pentr_dtopo_man.pdf): six-µL chemical-transformation setup, CACC/blunt PCR insert,0.5:1–2:1 insert:vector, five minutes at room temperature. Preparatory PCR and optional A-tailing are taken from fresh native TOPO material evidence and use the shared PCR/tailing recipe owners. No PCR product length is inferred from the final TOPO contour. |
| Gateway BP/LR | [Thermo Fisher Gateway protocols](https://www.thermofisher.com/us/en/home/life-science/cloning/gateway-cloning/protocols.html): ten-µL reaction,2 µL BP/LR Clonase II, TE diluent,25 °C/1 h, then Proteinase K and37 °C/10 min. Source roles come from the declared reaction. |
| MultiSite Gateway LR | [Thermo Fisher MAN0001087 A.0,26 January2022](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0001087_GatewayLR_ClonaseIIPlusEnzymeMix_UG.pdf): LR Clonase II Plus,10 fmol per entry clone/20 fmol destination,25 °C/16 h, then Proteinase K. The actual destination is identified from the selected fresh attR graph, not source order or sequence length. |

Backbone selection is component-identity based. Automatic selection means the unique
longest prepared fragment and is identified in the protocol; equal longest fragments
require an explicit choice. An enabled overlap builder supplies the exact
component-to-fragment correspondence even when pieces share an original plasmid.

Deliberate profile boundaries remain: arbitrary custom TOPO processing graphs,
simultaneous multi-parent BP reactions, and unsupported fragment counts need their
actual custom procedure. An unavailable recipe never establishes laboratory success.
