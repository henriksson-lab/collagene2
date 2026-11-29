# Additional source-scoped restriction formulations

Reviewed 2026-11-29. Source-only curation; no compiler, scientific test, application,
provider or experimental checks were run by this worker. The existing native
seal and byte-hashing utilities were used only for development data integrity.

The current source gap is formulation coverage, not missing recognition geometries
or a missing reaction editor. The prior catalogue had 41 identities but only 17
product formulations covering 13 identities. This independently curated subset
adds 12 products for 10 uncovered identities: 29 formulations now cover 23 of
41 identities. All 41 geometry/requirement records, eight host records, 31 older
sources and 17 older formulation records are value-identical to the baseline.

## Exact product evidence

Each source below was the official product properties page. Buffer tuple order is
NEBuffer r1.1, r2.1, r3.1, rCutSmart; all activities are approximate percentages
under the product's 37 C unit-assay context. They are not expected yield, cleavage
probability, mixture compatibility or a substrate-independent ranking.

All 12 source unit definitions use 1 unit, 1000 ng substrate, 50000 nL and 60 min
at 37000 milli-C. The named substrates/buffers remain distinct. Each storage
record explicitly documents 50% glycerol. These quantities describe the supplier
assay, not a recommended dose for arbitrary submitted DNA.

| Exact product/source | Albumin lot scope | Activity tuple | Assay substrate / buffer | Heat documentation | CpG category |
|---|---|---|---|---|---|
| [NheI-HF R3131](https://www.neb.com/en-us/products/r3131-nhei-hf) | 10211230 | 100 / 25 / 10 / 100 | lambda DNA (HindIII digest); rCutSmart | 80 C, 20 min | Some overlapping combinations blocked |
| [SpeI-HF R3133](https://www.neb.com/en-us/products/r3133-spei-hf) | 10192521 | 25 / 50 / 10 / 100 | pXba-XbaI DNA; rCutSmart | 80 C, 20 min | Not sensitive |
| [PstI-HF R3140](https://www.neb.com/en/products/r3140-psti-hf) | 10227210 | 10 / 75 / 50 / 100 | lambda DNA; rCutSmart | Unavailable in source | Not sensitive |
| [KpnI R0142](https://www.neb.com/en/products/r0142-kpni) | Archived; no lot transition asserted | 100 / 75 / <10 / 50 | pXba DNA; NEBuffer r1.1 | Unavailable in source | Not sensitive |
| [KpnI-HF R3142](https://www.neb.com/en-us/products/r3142-kpni-hf) | 10133988 | 100 / 25 / <10 / 100 | pXba DNA; rCutSmart | Unavailable in source | Not sensitive |
| [SacI-HF R3156](https://www.neb.com/en-us/products/r3156-saci-hf) | 10166195 | 10 / 50 / <10 / 100 | lambda DNA (HindIII digest); rCutSmart | 65 C, 20 min | Some overlapping combinations blocked |
| [SalI-HF R3138](https://www.neb.com/en/products/r3138-sali-hf) | 10223617 | 10 / 100 / 100 / 100 | lambda DNA (HindIII digest); rCutSmart | 65 C, 20 min | Blocked |
| [EcoRV R0195](https://www.neb.com/en/products/r0195-ecorv) | 10223596 | 10 / 50 / 100 / 10 | lambda DNA; NEBuffer r3.1 | 80 C, 20 min | Some overlapping combinations impaired |
| [EcoRV-HF R3195](https://www.neb.com/en/products/r3195-ecorv-hf) | 10328360 | 25 / 100 / 100 / 100 | lambda DNA; rCutSmart | 65 C, 20 min | Some overlapping combinations impaired |
| [NcoI-HF R3193](https://www.neb.com/en-us/products/r3193-ncoi-hf) | 10177934 | 50 / 100 / 10 / 100 | lambda DNA; rCutSmart | 80 C, 20 min | Not sensitive |
| [NdeI R0111](https://www.neb.com/en-us/products/r0111-ndei) | 10133989 | 75 / 100 / 100 / 100 | lambda DNA; rCutSmart | 65 C, 20 min | Not sensitive |
| [BglII R0144](https://www.neb.com/en-us/products/r0144-bglii) | 10237497 | 10 / 10 / 100 / <10 | lambda DNA; NEBuffer r3.1 | Unavailable in source | Not sensitive |

Dam and Dcm categories are not-sensitive in these exact product sources. This is
documentary sensitivity information, not proof of actual methylation occupancy,
hemimethylated behaviour or a new positional cleavage model. Product descriptions
with overlapping CpG categories do not identify every causal overlap geometry.
Those site-specific or mixed-modification combinations remain outside this curation.

## Scope decisions and unknowns

- R0142 KpnI is explicitly archived/discontinued documentation (2021-12-15), not a
  present-day availability or inventory claim. Its rendered reaction table names
  recombinant albumin, while its storage table names BSA. No unreviewed lot
  transition is manufactured. It remains separate from R3142 KpnI-HF.
- Ordinary EcoRV R0195 recommends r3.1 and has 10% relative activity in rCutSmart;
  EcoRV-HF R3195 recommends rCutSmart and documents 100% there. Their heat entries
  are 80 C/20 min versus 65 C/20 min. No ordinary/HF inheritance is allowed.
- Values reported as less than 10% remain `LessThanPercent(10)`, not zero or an
  invented exact measurement. Buffer values are not extrapolated to 55 C, mixed
  buffers, Golden Gate cycles, ligase mixtures or an unreviewed assay context.
- HF source descriptions report reduced star activity; they do not establish zero
  star activity or a universal enzyme-dose/glycerol/incubation cutoff. The archived
  KpnI source specifically flags possible star activity in rCutSmart; that warning
  accompanies its 50% activity observation. Other absent quantitative star facts
  remain unadmitted, not safe conditions.
- Existing schema 5 has no typed heat-inactivation or general star predicate. Heat
  and star source facts therefore remain cited documentary qualifiers. Unit-assay
  time is not a new duration-success rule; all added `setup.duration` lists stay empty.
- No ordinary NheI, SpeI, PstI, SacI, SalI or NcoI formulation is inferred from an HF
  entry. Eighteen other identities still lack formulation facts: AatII, Acc65I,
  AluI, AvaI, BstEII, ClaI, HaeIII, HinfI, HpaI, HpaII, MspI, PvuI, PvuII,
  RsaI, SacII, ScaI, SphI and SspI.

## Integrity, direct callers and rights

The sealed `2026-11-29.2` schema 5 catalogue has 41 enzymes, 29 formulations,
232 typed observations, 43 sources and eight hosts. Its canonical content BLAKE3
is `a9da28832df23ad3f9f7611c505fb12a5b8de1d3883c3529b4b0ff7ebde3df98`;
compact JSON SHA256 is
`5b6c3ed8ba41aaeadb0ffe5a51125de4a2ead261bfd7b8131424f40c836a4f05`.
No source assertion seal is zero or missing. These are integrity pins for our
independently encoded assertions, not authenticated upstream document hashes.
All new raw-snapshot fields remain absent because exact supplier payloads were not
captured. Citation section locators and product/lot scopes are retained.

The direct catalogue/date/count fixtures and source-host current-edition fixture
are updated. All 60 existing standard definitions are repinned to the current
catalogue through the unchanged `assembly-standard-profile-4` hash domain; 1357
Installed producer references are updated in three dependency layers. Baseline
byte reconstruction matched every old Installed pin before modification, and an
inverse comparison proves constraints and factual source records unchanged after
removing the explicit binding/revision updates. No profile, phase, predicate,
source geometry, runtime protocol or compatibility branch is introduced.

The source subset was selected and encoded independently. No vendor prose,
figures, HTML, bulk database, product assets or third-party software is shipped.
[NEB Terms of Use](https://www.neb.com/en-us/terms-of-use), last revised 2023-08-02,
does not supply a blanket redistribution licence for those materials. Our MIT
licence applies to our code/independent encoding and does not sublicense supplier
documents, trademarks or other upstream assets. No broader grant is claimed.

Five new native catalogue fixtures cover independent literal matrices, censored
values, assay substrates, ordinary/HF/archive distinctions, source-specific unknown
conditions and tamper-resistant assertion pins. They are authored but unrun;
parent integration owns the coherent native/WASM checks.
