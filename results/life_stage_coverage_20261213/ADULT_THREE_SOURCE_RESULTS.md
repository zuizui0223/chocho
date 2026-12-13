# Adult partner expansion: 3 catalogues, map-level union

2026-12-13. DoPI direct archive run 49067222375 succeeded; MD5 and SHA256 verified. 676,900 source rows, 14,919 exact-panel rows for 64 species; 869 rows explicitly reporting nectar with named species and source, 24 species, 413 raw pairs, 13 original source references. WCVP map for 24 species. Original North American Dryad metadata was retrieved but both file downloads returned HTTP401; no records counted from them. Source paper/data DOI 10.5281/zenodo.22876365; Dryad DOIs 10.5061/dryad.2547d7wvp, 10.5061/dryad.tb2rbp0cg. Direct archive artifact 16656387057 SHA256 1753fbcb5a8245058f226bb4128a1cb6658e82475c2072d3e37888998f38be19.

GloBI semantic repair run 49067222374 succeeded. 35/36 queries complete; Danaus plexippus visitsFlowersOf hit 12,000-row page cap, excluded in entirety. Colobura dirce returned zero hits; not absence. 16 focal species with 3,144 unique raw visiting pairs, 2,670 resolved distributed WCVP pairs, 1,453 distributed plant IDs. 4,326 visit edge rows (unique species, plant, namespace, stage label), 18 namespaces. Explicit immature excluded, unlabeled stage retained as unknown. 624 visit edge rows from explicit EuPPollNet/DoPI namespace labels; 2,388 iNaturalist rows; 1,314 others with overlap unverified. All 1,923 explicit-adult visit edge rows came from iNaturalist. GloBI overlaps data sources; do not sum visits and pollination or call source namespaces independent studies. Artifact 16656342296 SHA256 24cf74f96d538d4222362c5885a80e485ceee83b2e70b614da1b414be3325111.

Local replay verified all five archive hashes and row keys, deduplicated species-region mapped cells only:

| Catalogue | Species | Global mapped cells | 119 island footprints mapped cells | Focal 18 species | Focal 42 larval-positive I cells with adult map |
|---|---:|---:|---:|---:|---:|
| EuPPollNet | 49 | 8,147 | 1,476 | 5 | 5 |
| DoPI nectar | 24 | 3,916 | 727 | 5 | 5 |
| EU + DoPI | 52 | 9,468 | 1,795 | 5 | 5 |
| GloBI visits | 16 | 4,647 | 1,430 | 16 | 25 |
| All three | 63 | 12,885 | 2,974 | 16 | 25 |

DoPI adds 1,321 global mapped cells (319 in the 119-region panel) and three species. GloBI adds 3,417 mapped cells beyond EU+DoPI (1,179 in islands) and 11 species. Original 25-species better-documented EU roster expanded to 26 only by within-source >=5 plants and >=2 studies in either EU or DoPI. No namespace-based criterion substituted.

Importantly, expanded maps saturate the contrast: among 16 mapped focal butterflies, 192/194 adult-recorded N/I cells have mapped adult partners, with only 2 within-species contrasts and 1 region with both conditions. Broader 63-species roster: 364 adult-recorded N/I cells; mapped 107/322 larval-positive, unmapped 6/42; only 6 within-species contrast taxa. Fixed 26 roster: 52/166 vs 1/24, only 2 taxa with contrast. Same iNaturalist late cohort broad roster: 84/302 vs 3/35, 6 contrast taxa. All fail the earlier support gate. Exploratory species/region FE, log adult count and host-category estimate for 63-species all-source roster -9.504 pp (two-way cluster normal descriptive 95% -36.102,+17.095); iNat late -3.232 pp (-28.859,+22.394). Not identified as biological resource effect. Focal LPM extremely unstable and outside plausible probability bounds; deliberately not promoted. More mapped opportunity is not necessarily more statistical identification.

The next source-exclusion remap is locked to these same archives: omit GloBI namespaces with iNaturalist, EuPPollNet or DoPI labels, keep other source labels as *unverified overlap*, and re-map the subset via original WCVP. No direct evidence of abundance/availability or local observed feeding from map union. Current manuscript remains frozen.
