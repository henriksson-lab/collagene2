# Cloning workflow tabs — design options

Discussion proposal, 30 November 2026. This records design options and a
recommendation; it is not an approved implementation specification.

The cloning workflow should be a document tab, alongside sequence tabs. The
wizard would be one way of editing that document, rather than a separate object
that must be converted back and forth.

The important distinction is between **what the user wants to build** and **how
they will build it**. A workflow must support both, without requiring the second
before the first is settled.

For example, an initial workflow might contain:

- A backbone from plasmid A.
- A promoter selected from plasmid B.
- A coding sequence.
- A desired order and orientation.
- No chosen cloning method, enzymes or primers yet.

That is useful work and should be saveable. Later, it becomes a complete
experimental design.

## Layout options

| Option | How it works | Advantages | Problems |
| --- | --- | --- | --- |
| **1. Wizard and workflow are separate tab types** | A wizard produces a detailed workflow tab. | Familiar guided construction; detailed workflow gets its own space. | Two objects can diverge. Editing the detailed workflow may make the original wizard misleading. Multiple tabs represent essentially the same design. |
| **2. One workflow tab with Design / Steps / Protocol views** | Design provides guided component and junction editing; Steps exposes the detailed operations; Protocol presents instructions. | One saved object; details stay hidden until needed; users can move between levels. | We must define how detailed edits affect the guided view. |
| **3. One workflow canvas with expandable operations** | Initially shows components and intended product. Expanding a connection reveals PCR, digestion, end treatment and assembly. | A continuously updating workflow is visible throughout construction; supports complex branching designs. | Graph layout can become crowded. Building a good canvas is substantial work. |
| **4. Wizard inside a workflow tab, with a live workflow preview** | Guided controls occupy most of the tab; a compact graph or step list updates beside or below them. | Makes consequences visible without forcing users to edit a graph. Good transition from the existing wizard. | Permanent split views consume space, especially when editing sequences or primers. |

## Recommendation

Use **option 2, with selected parts of 3 and 4**: one workflow tab, opening in a
simple **Design** view. A detailed **Steps** view is available, and a compact live
summary can be expanded when useful. A sophisticated graph editor need not be
implemented immediately.

## Initial construction

The Design view starts with a component collection. Sending a selection to it
adds a component with its source, exact range and orientation. Users can collect
parts before placing them into an intended construct.

**Adding a component should not automatically mean inserting it into the final
product.** Someone might collect two alternative promoters, a donor plasmid and
a backbone before deciding which to use.

Once parts are arranged, the user can specify junctions, preserved sequence,
desired changes and topology. Method selection comes afterward—or earlier, if
the user already knows what they want.

The view progressively exposes:

1. **Components and intended construct**
2. **Method and fragment preparation**
3. **Primers, enzymes and junction details**
4. **Checks and experimental steps**

These are revisitable sections, rather than a rigid Next/Back sequence.

An early product preview can show the intended sequence. It must remain
distinguishable from a product that the selected experimental steps actually
reconstruct. Unspecified junction bases must not be invented merely to display
a complete circle.

## Deriving the wizard backward from a detailed workflow

This is possible in part, but **not uniquely**.

A particular PCR–digest–ligation workflow might express several different
original intentions. A complex workflow might reuse an intermediate, combine
methods or produce several intended constructs. There may be no sensible
single-method wizard equivalent.

Avoid treating “wizard → workflow → wizard” as a general conversion. Instead:

- Both views edit the **same workflow document**.
- Guided actions retain their component and junction intent.
- Concrete operations retain their relationship to that intent.
- Detailed changes update the relevant guided controls where that relationship
  remains clear.
- A custom branch appears as a collapsed **custom preparation** or subworkflow
  when it cannot be expressed by the guided controls.

Switching views must never discard operations. Changing the method should show
which preparations and primers need replacement, while preserving choices the
user explicitly fixed.

The existing implementation has a useful starting separation: an editable
assembly draft and a concrete executable plan. The draft currently includes
method settings. Evolve it to allow genuinely undecided preparation, while
retaining the existing plan and scientific executor for resolved operations.

## Current workflow and saved workflows

“Current” means **the workflow designated to receive components**, rather than
one special disposable workflow:

- Right-click → **Send selection to → Current workflow / another workflow / New workflow**
- Show the current destination’s name.
- Permit several open workflow tabs.
- Autosave unfinished workflows; saved workflows can still be edited.
- Closing a tab does not delete the workflow.

This supports quick component collection and several designs in parallel.
Primers and enzyme selection can arrive later, and final experimental detail can
remain folded away until the user wants to inspect it.
