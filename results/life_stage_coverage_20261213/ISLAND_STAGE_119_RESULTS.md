# 119-region adult–larval bridge and isolation (2026-12-13)

The short-query repair completed successfully [run 49058241617](https://github.com/zuizui0223/chocho/actions/runs/49058241617). 35 additional regions recovered, 119/120 eligible footprints complete, one query error (EAI Adult HTTP429), six original geometry exclusions (GNL, GRB, JAP, MDV, PHI, SVA). Thus 119 of 126 original island botanical regions have complete contained-footprint counts, not exact original whole-region observation coverage. Independent downloaded SHA-256 verification and direct 18,816-cell overlap comparison: every prior adult/larval count and resource category identical. The original 84-region analysis also replayed in CI.

| Endpoint | 84-region | 119-region |
|---|---:|---:|
| Adult records | 14,874 | 157,467 |
| Larval records | 1,014 | 2,902 |
| Adult-recorded species | 134 | 145 |
| Larva-recorded species | 53 | 72 |
| Larval-positive introduced-only mapped cells | 22 | 42 |
| Distinct species (introduced-only larval cells) | 9 | 18 |
| Distinct regions (introduced-only larval cells) | 18 | 28 |
| Introduced-only larval cells excluding monarch | 13 | 26 |

In the 119-region cohort, 818 larval records occur in the 42 I cells. Monarch exclusion retains 17 species and 20 regions. Conditional on adult records, N 151/675 (22.37%), I 41/155 (26.45%), Z 6/37 (16.22%) have a larval record. Adjusted I–N difference +4.103 pp (descriptive two-way cluster normal 95% -7.365 to +15.571, 830 adult-supported N/I cells, 141 species, 74 regions); without monarch +3.674 pp (-8.888 to +16.235). Neither reduced larval reporting on I nor equivalence is established. The increases in raw counts are data recovery, not temporal population change.

## Direct isolation comparison

Use the exact original isolation artifact 15001345576 (all 126 geography rows, SHA-256 verified), no new geographic fit. On same-region species-positive counts, model log((I+.5)/(N+.5)) using the original geographic covariates and standardized log1p(total adult+larval labelled records). This effort covariate is descriptive, not independent survey effort. Region-equal OLS with eight Level1 clusters, cluster-t intervals. Follow-up exploratory comparison, not confirmatory.

| Cohort and endpoint | Regions | Standardized distance beta | 95% interval |
|---|---:|---:|---|
| All adult-supported | 74 | +0.5963 | +0.0679, +1.1246 |
| All larva-supported | 48 | +0.3966 | -0.4735, +1.2667 |
| Paired 48 regions, adult | 48 | +0.1992 | see replay |
| Paired 48 regions, larva | 48 | +0.3966 | see above |
| Paired difference, larva minus adult | 48 | +0.1974 | -0.5348, +0.9296 |

The stage-specific slopes on different cohorts are not a test of stage differences; direct paired contrast has p=0.544. Excluding monarch, the all-adult slope is +0.5964 (95% +0.0980,+1.0948) and paired difference +0.1752 (-0.6657,+1.0160; 41 regions). Adult near/far I fractions 43/404 and 25/41; larval 9/92 and 8/10. Far larval cells are from only three contributing botanical regions, so the high percentage is descriptive and sparse. On the shared 48 regions adult near/far fractions 40/382 and 16/26; the same larval fractions. This is consistent with the original resource geography result, not proof of a larva-specific gradient or greater isolation effect. Main manuscript unchanged.

## Adult partner map intersection after recovery

The 25-species European-source partner cohort now has 24 adult-positive and 18 larva-positive species, 52 cells with both recorded stages. 48 of these cells have both resource maps covered; four have larval resources mapped but adult resources unmapped. Among 247 adult-resource-only mapped cells, only three contain adult records and none contain larval records. This is too sparse to identify a stage-specific resource constraint; incomplete partner catalogues preclude interpreting unmapped cells as absence.

All source checks and estimates are in VERIFIED_SHORT_QUERY_119.json and VERIFIED_STAGE_ISOLATION_LOCAL.json. Reproduction workflow checks archived 119-region, 84-region, isolation and adult-partner aggregates. A separate same-provider/period analysis was started on the fixed previous 567 observed cells (48 regions) before the recovery finished; report it as that narrower cohort, not 119-region replication. No raw records republished and no journal change.
