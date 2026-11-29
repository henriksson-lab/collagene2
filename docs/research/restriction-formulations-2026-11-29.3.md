# Remaining installed enzyme formulation coverage

Reviewed 2026-11-29. This is an independently authored data-only schema 5 extension;
no recognition/cleavage geometry, requirement, host, runtime scientific model,
protocol representation or compatibility branch changes. It adds one exact
formulation for each of the 18 remaining identities in the preceding edition.
The new 2026-11-29.3 catalogue has 41 identities, 47 formulations, 376 observations,
61 sources and 8 hosts. All 41 known identities now have at least one cited product;
this does not claim all suppliers, all ordinary/HF variants, substrates or conditions.

## Exact primary product facts

Each source is the supplier's exact product page, retrieved 2026-11-29. The four
activity columns are NEBuffer r1.1/r2.1/r3.1/rCutSmart, approximate relative unit-assay
activity at 37 C. All 18 exact unit definitions use 1 unit, 1000 ng substrate, 50000 nL,
37 C and 60 min; substrate and recommended buffer remain product-specific. All 18
storage tables explicitly list 50% glycerol. These are supplier assay facts, not
recommended dose, expected yield or a star-safe reaction mixture. Censored values
stay LessThanPercent(10), never 0.

| Exact product/source | rAlbumin lot onward | Activity r1.1/r2.1/r3.1/rCutSmart | Assay substrate / buffer | Heat documentation | Dam / Dcm / CpG category |
|---|---|---|---|---|---|
| [AatII R0117](https://www.neb.com/en-us/products/r0117-aatii) | 10268404 | <10 / 50 / 50 / 100 | lambda DNA / rCutSmart | 80 C for 20 min | not_sensitive / not_sensitive / blocked |
| [Acc65I R0599](https://www.neb.com/en-us/products/r0599-acc65i) | 10361157 | 10 / 75 / 100 / 25 | pBC4 DNA / NEBuffer r3.1 | 65 C for 20 min | not_sensitive / blocked_some_overlapping_combinations / blocked_some_overlapping_combinations |
| [AluI R0137](https://www.neb.com/en-us/products/r0137-alui) | 10159521 | 25 / 100 / 50 / 100 | lambda DNA / rCutSmart | 80 C for 20 min | not_sensitive / not_sensitive / not_sensitive |
| [AvaI R0152](https://www.neb.com/en-us/products/r0152-avai) | 10137108 | <10 / 100 / 25 / 100 | lambda DNA / rCutSmart | 80 C for 20 min | not_sensitive / not_sensitive / blocked |
| [BstEII-HF R3162](https://www.neb.com/en-us/products/r3162-bsteii-hf) | not stated | <10 / 10 / <10 / 100 | lambda DNA / rCutSmart | No | not_sensitive / not_sensitive / not_sensitive |
| [ClaI R0197](https://www.neb.com/en-us/products/r0197-clai) | 10119493 | 10 / 50 / 50 / 100 | lambda DNA (dam-negative) / rCutSmart | 65 C for 20 min | blocked_overlapping / not_sensitive / blocked |
| [HaeIII R0108](https://www.neb.com/en-us/products/r0108-haeiii) | 10177932 | 50 / 100 / 25 / 100 | lambda DNA / rCutSmart | 80 C for 20 min | not_sensitive / not_sensitive / not_sensitive |
| [HinfI R0155](https://www.neb.com/en-us/products/r0155-hinfi) | 10180740 | 50 / 100 / 100 / 100 | lambda DNA / rCutSmart | 80 C for 20 min | not_sensitive / not_sensitive / blocked_some_overlapping_combinations |
| [HpaI R0105](https://www.neb.com/en-us/products/r0105-hpai) | 10128074 | <10 / 75 / 25 / 100 | lambda DNA / rCutSmart | No | not_sensitive / not_sensitive / blocked_some_overlapping_combinations |
| [HpaII R0171](https://www.neb.com/en-us/products/r0171-hpaii) | 10232250 | 100 / 50 / <10 / 100 | lambda DNA / rCutSmart | 80 C for 20 min | not_sensitive / not_sensitive / blocked_overlapping |
| [MspI R0106](https://www.neb.com/en-us/products/r0106-mspi) | 10192517 | 75 / 100 / 50 / 100 | lambda DNA / rCutSmart | No | not_sensitive / not_sensitive / not_sensitive |
| [PvuI-HF R3150](https://www.neb.com/en-us/products/r3150-pvui-hf) | 10128368 | 25 / 100 / 100 / 100 | pXba DNA / rCutSmart | No | not_sensitive / not_sensitive / blocked |
| [PvuII-HF R3151](https://www.neb.com/en-us/products/r3151-pvuii-hf) | 10133992 | <10 / <10 / <10 / 100 | lambda DNA / rCutSmart | No | not_sensitive / not_sensitive / not_sensitive |
| [RsaI R0167](https://www.neb.com/en-us/products/r0167-rsai) | 10137112 | 25 / 50 / <10 / 100 | lambda DNA / rCutSmart | No | not_sensitive / not_sensitive / blocked_some_overlapping_combinations |
| [SacII R0157](https://www.neb.com/en-us/products/r0157-sacii) | 10180741 | 10 / 100 / 10 / 100 | pXba DNA / rCutSmart | 65 C for 20 min | not_sensitive / not_sensitive / blocked |
| [ScaI-HF R3122](https://www.neb.com/en-us/products/r3122-scai-hf) | 10141300 | 100 / 100 / 10 / 100 | lambda DNA / rCutSmart | 80 C for 20 min | not_sensitive / not_sensitive / not_sensitive |
| [SphI-HF R3182](https://www.neb.com/en-us/products/r3182-sphi-hf) | 10141297 | 50 / 25 / 10 / 100 | lambda DNA / rCutSmart | 65 C for 20 min | not_sensitive / not_sensitive / not_sensitive |
| [SspI-HF R3132](https://www.neb.com/en-us/products/r3132-sspi-hf) | 10141296 | 25 / 100 / <10 / 100 | lambda DNA / rCutSmart | 65 C for 20 min | not_sensitive / not_sensitive / not_sensitive |

## Scope, qualifications and unknowns

- Ordinary and HF products are distinct. In particular BstEII-HF R3162 explicitly
  specifies 37 C. No ordinary BstEII temperature or product behaviour is inherited.
  Its reviewed page documents rAlbumin reaction/storage tables but no lot-transition
  banner was established; the scope records that unknown rather than inventing a lot.
- ClaI's unit substrate is explicitly dam-negative lambda DNA. SacII and PvuI-HF
  use pXba, and Acc65I uses pBC4. No arbitrary submitted plasmid is assumed to have
  the same dose/cleavage properties. AvaI/ClaI sources warn about some supercoiled
  plasmids; SacII describes interaction with two recognition sites, slower single-site
  cleavage and resistant sites whose cause is unclear. These remain documentary
  qualifications; the geometry-only kernel gains no new multi-site kinetic rule.
- HpaII and MspI share recognition geometry but retain different exact CpG categories.
  MspI's not-sensitive CpG category does not imply tolerance of outer-C methylation
  in CCGG; that separate supplier qualification is retained. No positional or hemi-
  methylation result is inferred from a general supplier category.
- HpaI's supplier warns about extended incubation, high enzyme concentration and
  glycerol above 5%, and flags star activity in r2.1. AatII/Acc65I also have cited
  buffer-specific warnings. Absence of such a warning is not safe specificity.
  No universal dose/time/glycerol star threshold or success probability is added.
- PvuII-HF and SphI-HF Product Notes state no further improvement beyond 1 h unless
  additional enzyme is added. These exact 37 C/rCutSmart records use the already
  existing NoAdditionalBenefitBeyond 60 predicate; the qualification and citations
  remain. Other added duration lists are empty. This is not a safe time or complete-
  digestion prediction, and adding enzyme changes the stated premise.
- The source Heat Inactivation entry No is retained as that exact documentary entry,
  not a new universal impossibility theorem. The existing schema has no typed heat
  or general star predicate. No heat-based material pass or stock authority is minted.
- Sources are properties pages only; no application/provider APIs were called. No
  supplier HTML, prose paragraphs, figures, table layouts, programs or bulk collection
  is redistributed. NEB's Terms of Use https://www.neb.com/en-us/terms-of-use is not
  a blanket redistribution license. MIT applies to our independent encoding/code,
  not to supplier assets/trademarks; citations do not relicense those assets.

## Integrity and integration

All previous 43 sources and 29 formulations are value-identical, as are 41 enzyme
geometry/requirement records and 8 hosts. The existing already-built offline sealer
computed genuine assertion checksums; no compiler/Cargo/scientific execution was
invoked. The checksums bind our curated facts, not authenticated supplier documents.
Raw upstream snapshot fields remain null because the review used rendered pages,
not exact payload captures. Every source has an exact URL/retrieval date/section
locator and source-assertion seal; no zero/placeholder digest is shipped.

Canonical new catalogue BLAKE3: `b043e4fa8268326202be0c7be685b91de280ef279dc6104fe396bc0222d07777`.
Compact catalogue SHA256: `468156c9f467fcb958e666364bef95a37b8ffe77066cd44930732d49490686d0`.
All 60 standard definitions remain under the current assembly-standard-profile-4
hash domain; only catalogue binding/edition-bearing revision and 1357 Installed
producer references change in three dependency layers. Byte reconstruction matched
all 60 previous current identities before repinning; reversing the binding changes
proves all scientific rules, sources, geometry and producer-path choices unchanged.
The same source-format/byte/work guards remain. No standard predicate/profile is added.

Direct current count/hash/edition fixtures are updated. Five new catalogue fixtures
cover all 18 literal matrices, distinct assays/products/methylation qualifications,
scoped duration/unknown contexts and assertion tampering. They are authored but
unrun; parent integration owns coherent compiler/native/WASM checks.
