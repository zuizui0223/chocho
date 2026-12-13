# 2026-12-13: Stage-specific resource geography — verified first comparison

## Completed
- Original 224-species current GBIF stage coverage: 70 queries, 171 species with both adult and larva records, 98 with at least 20 each, 57 with at least 100 each. The downloaded ZIP SHA256 and all five aggregate columns were independently checked. Larval records are concentrated: the five most represented species account for 59.23% of larval counts, versus 24.56% for adult counts.
- EuPPollNet final interaction CSV v1.3.0: DOI 10.1111/geb.70000, data archive DOI 10.5281/zenodo.15183272, exact source commit and blob in VERIFIED_ADULT_PARTNER_MAP.json. This source version has 623,476 rows (not the weighted interaction total reported in the paper). Exact overlap: 50 butterflies, 3,998 focal interaction rows, 285 named plant binomials, 240 unambiguously resolved WCVP plants, 638 resolved butterfly–plant pairs and 49 butterflies with mapped partners. 
- Independent downloaded artifact verification: 224 species, no duplicate resource cells, species native/current counts match saved resource cells. Original larval bit matrix hash, totals and geographic roster checked by CI.

## Main descriptive matched-species panel (≥5 resolved plants, ≥2 studies; 25 butterflies)
| Geography | Adult native | Adult current | Adult introduced-only share | Larval native | Larval current | Larval introduced-only share |
|---|---:|---:|---:|---:|---:|---:|
| Islands (126) | 507 | 1,199 | 57.71% | 730 | 1,537 | 52.50% |
| Mainland (237) | 2,847 | 4,135 | 31.15% | 3,312 | 4,491 | 26.25% |
| Global (369) | 3,441 | 5,426 | 36.58% | 4,134 | 6,133 | 32.59% |

Both adult visitation partner and larval host maps have a larger introduced-only share on islands. This is a descriptive resource-map result, not an intrinsic difference between adult and larval biology. Adult partners are recorded in European flower-visitation networks, not a complete global adult nectar list. Different source coverage and partner richness are major confounders. In the four fixed inclusion variants the adult introduced-only share on islands is 54.83%, 54.51%, 57.71%, 59.75%, and the larval share 51.30%, 51.78%, 52.50%, 54.45%.

The primary 25-species cohort has 939 island species–region cells with both mapped adult and larval resources, 260 adult-mapped / larval-unmapped cells, and 598 larval-mapped / adult-unmapped cells. Unmapped does NOT mean resources absent. Of those 25 butterflies, 24 have both life stages recorded globally, 19 have ≥20 each and 14 have ≥100 each.

## Next inference gate
The 126-island footprint job is still a separate acquisition. On fixed successfully queried regions, first summarize species-equal stage support by resource category; compare larval reporting conditional on adult records and use same-provider/period controls. Do not reinterpret unannotated records as adult. Avoid treating GBIF counts as abundance or stage-specific detection-corrected occupancy. Adult resource coverage should enter a separately labelled European-source subset; do not generalize to tropical or endemic butterflies without broader resource data. No manuscript changes or new causal claims.

Artifacts: [global stage coverage](https://github.com/zuizui0223/chocho/actions/runs/49054193727/artifacts/16650472380), [adult resource map](https://github.com/zuizui0223/chocho/actions/runs/49055378750/artifacts/16651785287).
