# SBOL 3.1 design exchange

This independent MIT implementation supports bounded typed JSON-LD exchange using
one current `Object`/`Kind` graph. Existing structural Components, Sequences,
Features, Locations, Constraints and Collections remain supported. The selected
profile now also types CombinatorialDerivation, VariableFeature, Implementation
and a bounded PROV-O subset. No remote contexts or referenced documents are fetched.

The normative term/cardinality sources are the official
[SBOL 3.1 specification](https://sbolstandard.org/docs/SBOL3.1.0.pdf), sections 6.5,
6.6 and Appendix A.1, and [PROV-O](https://www.w3.org/TR/prov-o/). No upstream
software, figures, prose assets or biological sequence collections are included.
The MIT licence covers this independently written implementation and fixtures.

`graph::export(&[Object])` exports the same typed records the importer produces;
it reparses the generated document and requires exact typed-field agreement.
`Document::expanded_bytes` and `original_bytes` retain their existing external
format roles. Opaque unsupported objects use those original/expanded exports;
typed authoring refuses a payload/class mismatch. There is no second internal plan.

VariableFeature supports the four declared cardinalities and Component, Collection
and CombinatorialDerivation choices. Template ownership, duplicate variables,
reference types and derivation cycles are checked. Unresolved external references
remain explicit unverified issues; the library never fetches or executes them.
Collection expansion and reference admission use bounded iterative walks.

PROV Entity, Activity, Agent, Plan, Usage and Association are documentary records.
Common wasDerivedFrom/wasGeneratedBy edges remain typed and visible. A PROV Plan
is not a native executable plan, and an Implementation is a declaration of physical
material, not a simulated result or an imported certificate. Optional built remains
absent when not declared. Generic sequence projection and structural-only subset
publication require explicit loss/refusal when they cannot retain these meanings.

Existing ceilings remain 16 MiB encoded graph, 10,000 objects, 200,000 JSON values
and 8 MiB aggregate Sequence elements. Typed export admits borrowed retained-value
shape and aggregate bytes before cloning graph nodes; native source export also
charges cumulative original/selected DNA before coordinate extraction. These are
bounded format operations, not laboratory feasibility or success estimates.

The native core adapter in `formats::sbol` exports either a Design's actual Cartesian
source-choice domain or separate singleton derivations for a SelectedMatrix's exact
authored tuples. It never widens a correlated selection. Original-reference windows
retain their exact source event, strand and multipart source locations. Preparation,
material-strand, paired-oligo, treatment/generation and saved-origin intent that cannot
be faithfully expressed refuses. Method, independent target and native standard
obligations are explicit unencoded limitations, not claims of physical equivalence.
Equivalent whole-linear original-reference declarations may carry their explicit
neutral row overrides. A selected row gets its own topology-pinned template. The
reference selector defines contribution orientation; physical preparation_reverse
is not applied a second time. Method/preparation/target limitations and the exact
native context travel inside a documentary PROV export-policy record in the graph.
Only a separate explicit retained-event physical statement emits Implementation.

This scratch batch has not been compiled or executed. Native/WASM and consumer
integration checks remain root integration work.
