# Alternative GUI designs (proposal)

Status: exploratory. The current shell is Benchling-like; this collects alternatives.

Immediate scope agreed on 29 November: finish the current integration batch,
then review a broader design. Small foldable annotation/inspector sections and
copy cleanup can proceed now. The workspace, rail and shell proposals below are
candidates for discussion, not approved implementation work.
The user also requested one shared selection context menu for sequence and map.
All cloning workflows must ultimately use one GUI. An inspectable workflow graph
is a candidate presentation; the exact design remains for later review. Finish
the current implementation batch before starting that redesign.

## What's going wrong now

1. **Too many header rows.** There are six rows above the first base: app header, tabs, document title, toolbar, Split/Sequence/Map switch, and the pane header. Together they take about 250 px.
2. **The "…" menu mixes different kinds of things.** It holds about 35 items (`crates/web/src/platform/desktop_shell.rs`, `TOOLS`):
   - Things you look at on the current sequence: ORFs, methylation, CRISPR, protein liabilities.
   - Multi-step procedures that create new documents: PCR, Golden Gate, TOPO, Gateway, mutagenesis.
   - Comparisons against other data: reads, alignments, dot plot, genome references.
   - Libraries and resources: oligo collection, feature libraries, assembly standards.
   - File operations: import URL, history.

   One flat menu can't serve all of these well.
3. **Assembly is a bottom drawer.** The most complex workflow competes with the viewer for height and gets about 380 px.
   The assembly design view itself also needs a substantial redesign, including
   its controls and review flow; giving the existing view more space is not enough.

## Option A: Basic redesign with a full-height inspector

The smallest change that clearly helps.

```
┌──────┬───────────────────────────────────────────────┬────┬──────────────┐
│ ◎    │ pCG_demo ×  synthetic_insert ×        ⌘K Find │    │ Restriction  │
│ Docs ├───────────────────────────────────────────────┤ ✎  │ sites      × │
│      │ pCG_demo · 4800 bp circ  ↶↷  [Seq|Split|Map]  │ ✂  │──────────────│
│ pCG… │───────────────────────────────────────────────│ ⚗  │ EcoRI   1×   │
│ syn… │                        │                      │ ⇄  │ BamHI   3×   │
│      │   sequence             │     map              │ ✓  │ ...          │
│      │                        │                      │ ⋯  │              │
└──────┴───────────────────────────────────────────────┴────┴──────────────┘
```

- Fold the app header into the tab row and put title, undo/redo, view switch and Find on one row. That saves about 150 px.
- The inspector runs from top to bottom and can be resized. Give it about 360 px instead of squeezing it under the toolbar.
- Use six rail icons, one per category, instead of five tools plus "…". Each category opens with tabs or a searchable list inside it.
- Add a **⌘K command palette** that searches all tools by name, so nothing has to be found by browsing.

## Option B: Workflow stages (workspaces)

This fits the feature set best. Like DaVinci Resolve's "pages" or Fusion 360's workspaces, each stage of the cloning lifecycle gets its own layout:

```
 [ Library ]  [ Sequence ]  [ Build ]  [ Verify ]  [ Order & Protocol ]
```

| Stage | Layout | Tools that move here |
|---|---|---|
| **Library** | Full-width document table, folders, sync | Oligo collection/table, feature libraries, annotation files, import URL, assembly standards |
| **Sequence** | Today's viewer and inspector | Annotations, restriction sites, ORFs/translate, methylation, CRISPR, codon design, protein/antibody, RNA chemistry, structures |
| **Build** | Full screen: fragment lane at top, junction detail, product preview | Assembly, plan, cloning methods, PCR, Golden Gate, TOPO, recombination, mutagenesis, remove sites, end repair, IVT, primers |
| **Verify** | Reference and evidence in parallel tracks | Construct QC, screening, virtual digest, gel, read validation/assembly, compare, dot plot, alignments, genome references |
| **Order & Protocol** | Checklist and output | Primer orders, HTML/PDF protocols, history |

Build mode, for example, stops being a drawer:

```
┌─ Build: Reporter insertion · HiFi · circular ─────────────────────────────┐
│ [1 Backbone pCG_demo 1–4800 →]──[2 Insert synthetic_insert 1–600 →]──[+]  │
├──────────────────────────────────────┬────────────────────────────────────┤
│ Junction 1/2 overlap detail          │ Product preview (map)              │
│ source picker, primers, Tm           │ checks ✓ 3  ⚠ 1                    │
└──────────────────────────────────────┴────────────────────────────────────┘
```

## Option C: Analyses as layers, inspector shows the selection

Many tools are really overlays: sites, ORFs, guides, methylation, liabilities and primer binding.

- Put them in a **Layers** popover with toggles and drawn tracks on both the map and the sequence.
- The right panel then shows details for whatever is selected: a feature, a site, a primer or a range.
- This removes about 8 to 10 panels outright.

## Option D: One guided "New construct…" flow

PCR, Golden Gate, TOPO, Gateway, mutagenesis, domestication, end repair and "Cloning methods" are ten entry points into the same idea. Replace them with one flow: choose the method, then sources, then a review step. That flow opens in Build.

## Recommendation

Use B, A, C and D together, since they fix different layers of the problem:

- **B** gives the top-level structure.
- **A** is the chrome inside the Sequence stage.
- **C** makes Sequence less dependent on panels.
- **D** is how you enter Build.
- The **⌘K palette** covers every stage, so expert users never browse menus.

Suggested order: A first (low risk, immediate space gain), then pull Assembly out into a Build stage, then the others.

## Next design phase

The broader layout needs to unify how tools work together, rather than just move
the same panels into more menus. The current secondary-tool registry has 35
entries across four groups; it mixes views, analyses, procedures and resources.

### Establish the common interaction model

| User task | Shared interaction |
|---|---|
| Inspect a sequence | A document viewer, visible layers and details for the current selection |
| Analyze a sequence or collection | Choose inputs/settings, run, review a result bound to those inputs |
| Design a construct | Sources, method, preparation/junctions, intended product and alternatives |
| Validate a construct | Reference and observed evidence together, with mismatches easy to locate |
| Use saved sequences/resources | A shared source picker with folders/search, available wherever needed |
| Order or export | Outputs from the current primers/design/results, without rebuilding their context |

These are interaction patterns, not a decision to add six top-level pages.
History and source selection should remain available in the context where they
are useful. Primers should be accessible from PCR and assembly preparation as
well as from independent primer analysis.

### Compare two concrete layouts before choosing

1. **Workspace-led:** Sequence, Design and Validate get layouts suited to their
   tasks; assembly gets enough room for sources, junctions and product review.
   Resources and outputs remain accessible from each relevant task.
2. **Document/task-led:** keep documents central and open larger design or
   comparison tasks in persistent task tabs, with a compact selection inspector.

Use the same three walkthroughs to compare them: inspect/edit a plasmid and
digest it; prepare an insert with tailed primers and assemble it; compare reads
against the intended construct and export a protocol. Show how switching tasks
preserves the open documents, map rotation, selection and unfinished settings.
Wireframes and the user's review should decide the layout before implementation.

The source audit also found a state issue to solve: several panels own local
drafts/results and are disposed when another tool opens. Moving those panels
into new navigation would still lose work. Define persistent task ownership for
unfinished inputs and source-bound results, while the document retains its own
selection, search and viewport. Reuse existing request/plan types in that state;
the GUI must not acquire a second scientific model.

### Unify controls and terminology

- Use one shared source picker and consistent run/review/apply actions.
- Keep one action identity across toolbar shortcuts, navigation and context
  menus. For example, Golden Gate already presets the shared method controls;
  the redesign should reuse that method flow rather than create another editor.
- Provide one right-click menu for sequence and map, centered on the current
  selection. Include feature creation/editing and removal of unwanted restriction
  sites, with other selection-relevant actions from the same shared action list.
  Actions open the existing right-hand panel with the selected sequence/range
  and applicable settings filled in. Operations needing further choices remain
  editable there; opening a panel does not immediately alter sequence.
  Both views use the same selection and action handlers. Preserve precise ranges
  chosen in the sequence view, show only applicable actions and discard a menu's
  captured context if its document or selection changes. Support keyboard access
  and normal Escape/outside-click dismissal.
- Treat annotations, restriction sites and similar visual results as candidate
  layers; a layer's visibility is separate from which result is selected.
- Keep larger procedures in a coherent design flow, with method-specific
  controls where needed. For example, removal of unwanted restriction sites
  belongs naturally in Golden Gate preparation.
  This flow must cover every cloning method through one interface, potentially
  showing the existing native plan as an inspectable graph of sources,
  preparations, reactions and products. Method-specific options belong to the
  selected step rather than separate competing cloning GUIs.
- Consolidate recombination entry points: the current sidebar handles two-parent
  BP/LR, while assembly also offers recombination/MultiSite. Both use the same
  native plan/verifier. The proposed design workspace owns the reaction flow;
  its inspector shows settings for the selected reaction/stage.
- Present enzyme properties as table values beside relevant choices. Remove
  internal evidence/provenance workflows from ordinary interaction.
- Use concise labels. Standard molecular-biology conventions need no tutorial;
  warnings describe actual errors, unusual assumptions or incomplete results.

### Implement after the layout review

Agree the layout and tool mapping first, then update the navigation metadata,
shared source/result controls and shell together. Move one complete workflow at
a time, updating its existing callers directly and deleting superseded panels.
Retain the current scientific models, native plan executor, binary transport and
MCP/WebMCP contracts. Desktop/web share the design; mobile remains deferred.

The current small foldable-section change does not commit to either layout.
