# What accounts for the larval partner-coverage increment? (2026-12-13)

Both corrected quantity workflows passed: official replay 49070005904 (artifact 16658160021, SHA256 7e141a77735eed965b4d6124e4450b7a8a94df1b9556ece95a579b40ac229050) and full raw reconstruction 49070005794 (artifact 16658061829, SHA256 cfe3f3080a33e2a20121987430d0c3a7f9cd3430b856e61d9e473c6992d8ce51). The downloaded successful raw count CSV is byte-for-byte identical to the earlier failed-final-check count CSV (member SHA256 e9dbca1b660271bb49317b757d7711cc34abeeb2c89d9b4256e0861ca136a335). All 88,191 original larval binary cells reproduced; official 369 adult map gates passed.

## Exact factorization, fixed 26 butterflies

For each species and stage, C is mean current mapped partner-list fraction across 119 island regions; Q is added/current plant-region incidences; D=C*Q is added fraction of the full documented partner list. Compare L minus A, with the symmetric identity (C_L-C_A)*(Q_L+Q_A)/2 + (Q_L-Q_A)*(C_L+C_A)/2. This is algebraic accounting, not causal mediation; C is contemporary, not pre-introduction. 20,000 paired species bootstrap replicates, same fixed geography, post hoc descriptive.

| Adult catalogue | Total L-A pp | Current geographical coverage component | Introduced composition component |
|---|---:|---:|---:|
| EU+DoPI | 3.316 [1.674,4.932] | 2.816 [1.493,4.166] | 0.500 [-0.183,1.211] |
| Restricted union | 2.970 [1.350,4.589] | 2.623 [1.283,4.015] | 0.347 [-0.289,1.018] |
| All three | 3.077 [1.437,4.696] | 2.720 [1.356,4.072] | 0.357 [-0.283,1.028] |

84.9% of the primary mean gap is the current geographical coverage component; 88.3% and 88.4% in expanded fixed26 definitions. These percentages are arithmetic ratios, not an estimated causal proportion or a mediated effect. Primary mean Q is adult 51.73%, larva 57.17%, paired difference +5.44 pp (95% -3.05,+14.33); no clear stage difference in the introduced composition of mapped resources. Primary normalized gap-fill D/(1-native) difference +3.611 pp (+1.856,+5.366).

List-depth sensitivity: median adult list 24, larval list 7.5; Spearman of log larval/adult list-size ratio vs L-A D is -0.031. Both lists >=5 taxa: 21 species, +3.721 pp; >=10: 7, +2.713; >=20: 5, +4.540. These small subsets are descriptive. Uniform random equal-size thinning of either list preserves expected coverage fraction by linearity; selective catalogue inclusion is unresolved. Full mapped cohorts require both stage current coverages >0 to define Q (48/52, 53/57, 59/63 retained), and their paired differences have intervals spanning zero. No general stage effect across butterflies.

Next test should compare plant identities directly, including shared vs stage-exclusive partners, plant family and native-range breadth within species. Do not interpret current coverage as intrinsic historical plant breadth or biological resource limitation. The observation model remains uncertain. Main unchanged. New decomposition locally executed on hash-identical archived count data; replay requested.
