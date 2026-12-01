# Cloning workflow tab — current proof of principle

The workflow document has an optional **Workflow builder** and one native
experimental workflow. New documents start in the builder. Sequence documents
and workflows share the main tabs and Documents list.

## Builder ownership

Collect captured DNA sequences/ranges, arrange components and spacers, choose
orientation and topology, then choose a method. The current prototype supports
PCR preparation followed by HiFi overlap assembly. Selecting that method writes
the native workflow; subsequent builder edits regenerate it automatically.
Incomplete drafts keep their components and method selection but clear derived
steps rather than retain an outdated workflow. Current file validation rejects
steps that disagree with the enabled builder.

A successful manual step edit disables the builder and preserves both the edited
workflow and the saved builder configuration. A failed edit leaves both unchanged. Builder disable/re-enable controls
are hidden. A workflow created or loaded without builder data opens directly in
**Workflow**; its builder tab is hidden. AI/MCP authoring remains outside this
prototype, but the same workflow-only document representation is available.

## GUI

- **+ → New cloning workflow** creates a document. **Collect here** chooses the
  destination for additions from sequence tabs.
- **Send selection to** and the shared sequence/map context menu list each
  workflow once and one **New cloning workflow…** action.
- Collected components move into the arrangement when added. Hide the collection
  when all components are placed. Reverse, reorder, remove using trash icons, or
  add literal spacer DNA.
- Compact linear maps show captured annotations for each component and the
  combined construct. Orientation mirrors coordinates and strand arrows; spacer
  lengths contribute to the combined map. Labels fit the available feature width.
- The **Workflow** tab exposes the supported native operations and dependencies.
  No graph editor is included yet.
- The sequence document's name, File menu, Undo/Redo, Edit selection, Send selection
  to, Analyze, Find, view toggles and RE controls share one row. **Sequence** and
  **Map** are independent toggles, with at least one selected. **Create** is in
  the sequence/map context menu.

## Verification

The native executor reconstructs the experimental product. Builder documents
compare it with the requested sequence/topology, allowing circular rotation.
Workflow-only documents calculate the product without claiming a builder match.
Checks run automatically after committed edits; cancel superseded jobs and
ignore stale replies. The shared status bar shows results.

Use focused native cases for capture, orientation, spacer offsets, generation,
builder ownership, save/reopen and invalid data. Compile the actual preview once
per coherent batch. Browser acceptance belongs to the user; avoid broad suites
and browser automation.

## Persistence and bounds

The `.cg2workflow` internal encoding is **3**, including the builder's enabled state and selected
method. Other internal versions are unsupported; there are no fallback decoders
or migrations. Captured parents remain immutable snapshots. Switching tabs
preserves work; local file save/reopen is supported. Shared-database persistence
of workflow documents is deferred.

## Deferred

Additional cloning methods in the builder, graph editing, richer primer and
restriction-enzyme design, protocol rendering in this tab, MCP authoring and
workflow synchronization. Existing scientific panels and the assembly wizard
remain available. Native execution and the current plan types remain the single
scientific implementation.
