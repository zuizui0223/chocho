# Conditional stage-record allocation null — 2026-12-13

Local execution completed on the exact provider119 and original 126-region geography archives. Both SHA256 checks passed. Same late-period 14 species with >=20 records in both stages as the rarefaction analysis. In each of 10,000 Monte Carlo replicates, allocate the fixed pooled Adult+Larva regional incidence counts to the fixed observed stage totals using exact multivariate hypergeometric draws. In a second version, also hold stage totals fixed separately within each TDWG Level1 biogeographic division. Recalculate the equal-20-incidence expected number of recorded regions; average adult minus larva with equal species weights. This is a post hoc diagnostic of exchangeable label allocation, not an independent sample or causal null.

| Cohort | Null conditioning | Observed difference | Null mean | Null 95% range | Upper-tail Monte Carlo p |
|---|---|---:|---:|---:|---:|
| 14 species | species | 0.9184 | 0.0016 | -0.3189, 0.3099 | 0.000100 |
| 14 species | species + level1 | 0.9184 | 0.3526 | 0.1148, 0.5889 | 0.000100 |
| Without monarch | species + level1 | 1.0042 | 0.3979 | 0.1430, 0.6515 | 0.000100 |
| Without largest observed contrast (Ascia monuste) | species + level1 | 0.5991 | 0.3794 | 0.1765, 0.5821 | 0.01670 |

The within-division excess is 0.5657 recorded botanical regions. Both the geographical composition of the stage records and residual within-division concentration contribute to observed breadth. The excess persists when the largest contributing species is omitted. Do not call the null's conditional expectation a causal explained fraction. The null assumes exchangeability of stage incidences conditional on pooled spatial counts, not equality of detection, observer activity or annotations. Stage incidences can overlap. A stronger biological claim would require independent stage-specific survey-effort or repeated detection data. No conclusions about resource richness yet: its separate reconstruction CI remains running. Main unchanged.

Prior rarefaction replay run 49069005333 passed, artifact 16657243122 SHA256 b63970a8c132c991b8ac9b7a25f1f2a0af82b8e94d6f7db44a65d6510ac3e38b.
