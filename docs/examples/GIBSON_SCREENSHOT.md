# Three-fragment Gibson example

Import `gibson-three-fragments.gb` to assemble a circular construct from three
annotated sources:

| Source | Length | Topology | Annotations |
| --- | ---: | --- | --- |
| Backbone | 2,400 bp | Circular | Origin region; reverse-oriented marker CDS |
| Promoter | 240 bp | Linear | Promoter; RBS |
| Gene | 900 bp | Linear | Forward-oriented CDS |

These are illustrative synthetic sequences, not characterized biological parts
or a functional expression vector. The marker and gene contain synthetic open
reading frames. The example uses the repository's MIT license.

1. Choose **+ → Upload sequence files…** and open `gibson-three-fragments.gb`.
2. Right-click **Backbone** in Documents and choose **New cloning workflow…**.
   Send **Promoter**, then **Gene**, to the same workflow using their right-click
   menus.
3. Click **Add all components**. Keep the order Backbone → Promoter → Gene and
   leave **Circular product** selected.
4. Choose **Gibson** and keep the 20 bp overlap. Standard PCR preparation adds
   the overlaps; the sources do not already carry shared ends. The longest
   fragment is selected automatically as the backbone.
5. Inspect the 3,540 bp construct and component preparations. Calculations update
   automatically as settings change. **View protocol** opens the generated
   protocol; **Create product** opens the assembled sequence as a document.

The [example screenshot](../images/collagene-assembly.png) shows this builder
with all three PCR-prepared components, 20 bp overlaps and the circular
3,540 bp construct.
