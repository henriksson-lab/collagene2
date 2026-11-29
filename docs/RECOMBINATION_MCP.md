# BP/LR tools

Three session-scoped MCP tools expose the bounded reciprocal reference engine. They accept exactly two ordered `{role, document: {id, revision}}` sources and a mandatory full adapter `Request`: explicit `ProfileSnapshot`, reaction (`BP` or `LR`), engine limits and annotation limits. Role identity remains distinct even for identical DNA. All three tools optionally accept `plan_sources: [Source; 2]`; when supplied, the adapter derives the exact typed-plan slot roles and returns the slots alongside its result. Supply those same slots, request and returned selection to `propose_plan` with `RecombineReference`. Clients do not compute internal role hashes. Omitting the field retains standalone caller role behavior. Rich sources and the independent target are checked while borrowed before copying them.

The read-only resource `collagene://recombination/profile/manufacturer-context-v1` supplies an explicitly chosen manufacturer-context snapshot. Its complete profile, citations and revision must be supplied in the request. It defines particular sourced full-site contexts; it does not define all possible minimal sites, biochemical activity, reaction conditions or MultiSite rules. A caller can instead supply another fully pinned, validated profile as a declared hypothesis.

- `inspect_recombination` returns a bounded candidate page (`offset`, `limit` 1–25, default 10) and a complete immutable JSON artifact. Every candidate and reciprocal component remains in that artifact. No documents are installed and no alternative is selected automatically.
- `check_recombination_target` reconstructs all reference alternatives and compares an independently supplied immutable `target` under an explicit `TargetPolicy`. The response retains possible sites, ambiguity, unsupported geometry, incomplete search and model-scoped no-match evidence. A target is a requirement, never source DNA.
- `select_recombination_component` requires the adapter `Selection` (`batch_revision`, `candidate_id`, `component_id`), independent target and target policy. It reconstructs and checks again; only the specifically selected fully specified matching component becomes an immutable session document. Artifact and document publish atomically after capacity checks. Reciprocal component identities and annotation projection evidence remain available. A foreign/stale batch, mismatched component or wrong target cannot install a document.

Artifacts are read through bounded `read_artifact` chunks. Reference products carry explicit reference-only/chemistry-unmapped metadata. Imported metadata and saved positive JSON do not grant authority. Native causal history is recorded through a typed `RecombineReference` plan and the existing fresh verify/record workflow. The target is not a causal source-event parent. Reference ancestry remains chemically incomplete; it cannot be converted into physical PCR, annealing or other substrate authority by importing or re-exporting a document.

Current formats are worker147, candidate40, plan38 and science44. Reference requests 73–75/results 66–68 and physical geometry request219/result209 use the ordinary bounded envelope with exact context binding. Canonical combinatorial compilation uses request220/result210. Unsupported internal versions are rejected before owned payload decoding; no historical internal decoder is retained.

The tools do not accept paths, shell commands, credentials, remote profile URLs or permissions, and perform no runtime network fetch or external scientific execution. Source annotations and names are untrusted data. Full evidence can contain source annotations and sequences; clients should treat artifacts as private sequence data. Tool errors and resource limits never become absence or successful-reaction claims.

## Conditional physical exchange

`inspect_physical_recombination` accepts an exact `workspace`, two to five ordered
`sources` and a required `action`. Each source binds its input ID and actual event,
with an explicit saved-material selection or original generation declaration when
applicable. It never accepts imported physical report bytes as source authority.

1. Send `Discover { exchange }` to reconstruct the actual bound sources and obtain
   canonical geometry selections. Choose a returned candidate/component explicitly.
2. Send `Inspect { request }` with that selection, the exact exchange settings,
   capture limits and `Hypothesis::completed` activity rationale. Inspection checks
   actual strand admissibility and retains every reciprocal component, inherited
   modifications, source-strand intervals and newly sealed exchange bonds.
3. Submit the typed `PhysicalRecombine` operation through `propose_plan` with the
   actual source preparations and an independent target. Ordinary fresh plan
   verification reconstructs the product; neither discovery nor inspection
   publishes product documents or isolated stock.

Geometry pins bind ordered roles, Top DNA, topology and exchange settings. Native
source references, original events, saved origins and strand-state pins remain
separate. Only installed exact profile contexts are admitted to physical exchange;
caller-edited profiles remain available solely to the reference engine. Activity
is an explicit hypothesis, not measured tolerance, yield, purification or success.
See the [scientific admission and limits](audits/physical-exchange-admission-current.md).
