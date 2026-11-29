# Restriction setup quantities

Verified source, 2026-11-29. The F21 batch connects explicit setup quantities to
the existing formulation-specific reaction review and protocol output. Native and
WASM compilation pass. There are 329 distinct effective passing focused cases:
311 in the final selection plus 18 unchanged earlier catalogue cases. Identical
passing binaries were reused. The final memory-only MCP stdio check passes all
230 tools. [Exact source and execution evidence](restriction-setup-current-integration.json)
and [case index](restriction-setup-cases.tsv) record corrected failures, scope and
source/binary hashes. No GUI acceptance is claimed.

The catalogue has eight additional formulations: HindIII, HindIII-HF, XbaI, XhoI,
NotI-HF, BbsI-HF, Esp3I and SapI. Required-nullable setup evidence retains exact
unit-assay substrate, mass, volume, temperature, buffer and duration, plus sourced
storage glycerol. Source-fact seals include these records. This is catalogue
schema 4, edition 2026-11-28.3, with 16 formulations and 128 ordinary observations.
Supplier stock values are not copied into user quantity declarations.

The native context uses the existing exact rational volume/mass arithmetic.
Component volumes, glycerol fractions and formulation-bound enzyme strengths
remain explicit inputs. Missing operands, incomplete contributor lists and
unaccounted volume cannot become complete concentrations. Enzyme units per
microgram require a complete declared dose and positive declared substrate mass.
Star activity remains Unknown; exact SapI duration guidance is separate from
compatibility, kinetics and experimental success.

The optional shared editor retains disabled/incomplete inputs and stable component
IDs. Stock choices follow exact enzyme/formulation identities. Quantity documents
can explicitly copy the saved digest's declared volumes, then compare those IDs,
actual computed dilution/rounded/fill volumes and final total against the setup.
Mismatches and missing declarations stay separate from arithmetic completeness
and molecular verification. HTML/PDF output retains the comparisons and native
setup arithmetic.

Reopening current-format evidence verifies its exact saved plan/operation/event
association without requiring that catalogue edition to remain installed. Fresh
assessment still requires current catalogue membership. Historical integrity is
not fresh scientific authority. Standalone protocol text recomputes comparison
statuses from retained operands before printing them. Portable candidates and
retained receipts check declaration structure; fresh verifier admission separately
requires installed catalogue association. This removes the pre-existing catalogue
gate from workspace retention without allowing old declarations to authorize a
new molecular product.

Independent integration review corrected the initial catalogue gate on reopening,
standalone status validation, and the maximum comparison union: 128 declared
components plus 128 independently named quantity components and an explicit fill
can require 257 comparison rows. These corrections are included in the final
shared source snapshot, with focused regression fixtures.

Current versions are plan 35, candidate 37, worker 142, verifier science-41,
assembly draft 26 and quantity kind/schema 2. Superseded internal versions are
refused directly. No browser, screenshots, application HTTP, live providers or
installation checks have been run. The full implementation goal remains active.

The published F21 baseline above covers `CatalogDigest`. The current follow-up
source also connects `CheckedDigest` through the same extraction/binding owner;
its [verification](phyto-checked-current-integration.json) passes in the
PhytoBrick/checked-quantity integration batch, including real SDK HTML/PDF output.
The broader feature goal is unchanged.
The three existing assembly-standard profiles were repinned only after comparing
all ten literal enzyme geometries with the updated catalogue; their scientific
rules and source publication records are unchanged.
