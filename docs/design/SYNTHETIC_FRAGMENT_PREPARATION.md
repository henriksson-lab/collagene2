# Synthetic fragments in the Workflow builder

Research and recommendation, 2 December 2026. This is planned work, not an
implemented capability. It extends the mixed PCR/restriction preparation design.

## Recommendation

Support **Use supplied fragment** and **Design for synthesis** alongside PCR and
restriction preparation, independently for each component. Default an identified
synthetic linear fragment to direct use when its actual sequence and ends fit the
chosen method. A construct can therefore combine a digested backbone, a supplied
synthetic insert and PCR-prepared fragments without forcing every part through PCR.

Avoid unnecessary PCR of standard gBlocks, particularly longer fragments, but do
not prohibit amplification of every synthetic product. Supplier/product guidance
belongs to the particular source profile, not to the assembly method or the word
“synthetic”.

## What the manufacturers say

IDT advises against amplifying standard gBlocks longer than1 kb: smaller synthesis
byproducts can be preferentially amplified. It says supplied material normally
suffices for direct cloning and recommends including required flanks in the
synthesized sequence rather than adding them by PCR. Its separate overlap FAQ also
discourages that extra PCR. [Standard gBlocks amplification FAQ](https://www.idtdna.com/pages/support/faqs/should-i-amplify-my-gblocks-gene-fragments-when-i-receive-them-),
[adding overlap sequences FAQ](https://www.idtdna.com/pages/support/faqs/how-can-I-use-PCR-to-add-overlapping-regions-to-my-gBlocks-Gene-Fragments-that-I-will-use-in-a-seamless-cloning-reaction).

IDT distinguishes gBlocks HiFi: these use a clonal product/intermediate and may be
amplified when necessary, although direct cloning is usually sufficient and
synthesizing the required flanks is still preferred. This supports a recommendation,
not an unconditional PCR ban. [gBlocks HiFi amplification FAQ](https://www.eu.idtdna.com/pages/support/faqs/should-i-amplify-my-gblocks-hifi-gene-fragments-when-i-receive-them).

Twist explicitly allows adapter-free fragments to contain designed homology or to
receive it by PCR. Adapter-bearing fragments may need adapter removal; their
published guidance includes PCR for that purpose. Its guidance also describes
restriction/Golden Gate, Gateway, blunt and TA routes. Treat adapters and product
format as actual sequence/preparation inputs. [Twist cloning guidelines, revision4](https://www.twistbioscience.com/content/dam/twistbioscience/resources/2024-07/FRM-001257_CloningGuidelines_REV4%20singles.pdf).

Do not derive batch purity, actual sequence verification or experimental success
from a supplier label. The software reconstructs the declared full-length molecule;
physical clone validation remains separate. These sources do not justify adding
failure probabilities or automatic colony-screening estimates.

## Methods to support

| Method | Synthetic-fragment preparation |
| --- | --- |
| Gibson / HiFi | Direct supplied linear dsDNA when homology is already present; otherwise design the fragment with homology, or explicitly select PCR. Mix with digested/PCR backbone preparations. |
| In-Fusion | Direct compatible synthetic fragments with the chosen profile's terminal homology and chemistry. Do not insert a compulsory PCR or invent a sealed physical product; retain the native downstream rescue path. |
| Golden Gate | Synthesize Type IIS sites, cutting spacers, fusion bases and needed external flanks into the fragment; digest the actual supplied sequence. PCR is optional preparation, not mandatory. |
| Restriction + ligation | Use actual restriction sites and selected digest fragments. Include recognition sites and cleavage flanks in a synthesis design; retain the actual cloning-site residues in the construct. |
| Gateway BP | Synthesize the appropriate attB sites; the existing physical recombination owner still checks the exact sites, partner and selected reciprocal product. |
| Blunt / TA | Direct blunt input requires explicit termini/phosphorylation appropriate to the selected ligation chemistry. TA needs actual A-tailing when the supplied input is blunt. |
| TOPO | Later integration through the existing TOPO material/activation owner; a “synthetic” label does not establish a TOPO-activated reagent or compatible end chemistry. |

NEB explicitly lists synthetic DNA alongside PCR and restriction digestion as HiFi
input preparation options. [NEB synthetic-biology brochure, page3](https://www.neb.com/en-us/-/media/nebus/files/brochures/synthetic_biology_brochure.pdf#page=3).
IDT lists Gibson, Golden Gate, Gateway, blunt and TOPO/TA among compatible cloning
methods; its product ordering page makes5′ phosphorylation an explicit option.
[IDT product overview](https://www.idtdna.com/pages/products/genes-and-gene-fragments/double-stranded-dna-fragments/gblocks-gene-fragments),
[IDT terminal modification option](https://www.idtdna.com/site/order/gblockentry).

In-Fusion compatibility is not merely inferred from Gibson: IDT names it directly
for gBlocks. Takara separately confirms synthetic oligonucleotides with terminal
homology can be used and identifies terminal3′ OH as necessary for its processing.
The latter is end-chemistry evidence, not proof that every synthetic product or
arbitrary fragment is compatible. [IDT gBlocks applications flyer](https://idtdevblob.blob.core.windows.net/sitefinity/docs/default-source/flyer/gblocks-gene-fragments-flyer.pdf),
[Takara synthetic oligonucleotide FAQ](https://help.takarabio.com/36168/kb/article/109875/can-i-clone-an-oligonucleotideshrna-oligonucleotide-using-infusion-cloning).

## Representation and verification

Keep acquisition/provenance separate from preparation:

- **Supplied fragment:** freeze the exact provided molecule, optional supplier and
  product identity, full fragment span and explicit source-chemistry declarations.
  Direct use contributes no PCR operation or invented primer pair.
- **Design for synthesis:** declare the complete proposed fragment independently
  of reconstructed products: intended core, actual homology arms, cloning sites,
  adapters/flanks, orientation and terminal assumptions. Add that exact molecule
  as a planned starting input with typed synthesis acquisition information. Its
  protocol says to obtain this fragment and can export its sequence; it does not
  claim DNA has already been manufactured or measured.
- **Preparation:** direct use, PCR, digest and applicable end treatments refer to
  these same declared inputs and use the existing native scientific owners.
  Synthesis is not a new assembly chemistry or a second workflow representation.

Supplier names must not silently set methylation,5′ phosphorylation,3′ OH,
activation, topology or verified physical state. Use explicit declarations within
existing material owners. `DeclareSourceTermini` is an assumption on an original
intact input; it must never be repurposed as a synthesis/manufacturing operation.
`DeclareSourceModifications` likewise cannot infer chemistry from documentary
host/supplier metadata.

Distinguish the intended component core from its complete prepared fragment.
Homology is consumed once across an assembly junction; adapters outside the core
remain real sequence until an actual preparation removes them. Keep source/span
maps so reversed fragments, retained scars and intended/alternative products remain
extractable. A missing overlap on a supplied fragment requires a different declared
preparation or synthesis design; never append it invisibly.

The native builder derives designed arms from declared neighbouring components
and intended junctions, then the native executor independently reconstructs and
compares the product. It must not read the generated product back as the synthesis
specification or intended target. A synthesis design is a planning hypothesis,
not experimentally verified DNA.

## Implementation order

1. Extend the single current per-component preparation model to include supplied
   linear fragments, with explicit core/full-fragment geometry and source chemistry.
   Refactor overlap generation, which currently unconditionally calls `default_pcr`
   for every component, to consume the actual per-component prepared material.
2. Add synthesis acquisition/design to the same input/preparation owners. Generate
   complete sequence exports and protocol acquisition instructions from that exact
   declaration. Preserve independent target verification and workflow-only authoring.
3. Reuse prepared-source paths in Golden Gate, restriction/ligation and Gateway;
   avoid separate provider-specific pipelines. Native fragment preparation and UI
   component maps may be implemented in parallel against one typed response.
4. In the component UI show a compact preparation selector and mark supplied vs
   planned synthetic DNA. Show the complete synthesized span and distinguish arms,
   core and removable flanks. Allow an explicit PCR override; place product-specific
   guidance beside that choice only, rather than adding persistent help paragraphs.
5. Focus verification on direct-use fragments producing no PCR steps, mixed
   preparations, reverse orientation, homology counted once, invalid/missing arms,
   adapter removal, real terminal chemistry, exact fragment exports and independence
   of synthesis declaration, intended target and calculated result.

Initial scope excludes supplier ordering APIs, pricing, manufacturability claims,
shipment tracking, stocks/inventory, fragment pools and changing supplier product
limits encoded as scientific invariants. Standard concrete linear dsDNA fragments
come first; degenerate libraries and synthetic single-strand preparation require
separate explicit models already supported by their own scientific owners.
