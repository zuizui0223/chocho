# Five-main-figure manuscript: marine and resource geography of island butterflies

Current editable candidate: *Marine geography and port-associated host plant redistribution in island butterfly biogeography*. This revision starts from the synchronized Word-derived text and merged section 3.3 clarification. Older versions and reference Word hashes remain historical.

| Current figure | Evidence |
|---|---|
| 1 | Paired native–introduced seawater-dispersal morphology, port associations and floristic similarity |
| 2 | Fixed 239-species island–mainland baseline and denominator accounting (former Fig. 1) |
| 3 | Isolation, taxonomic resolution and paired slope contrast |
| 4 | Host contribution concentration, butterfly-specific gains and gap filling |
| 5 | Actual island butterfly records; 155-species retrospective prediction; 51-island complementary host/marine prediction |
| S3.1 | Direct port-origin contrasts |
| S3.2 | Undirected marine resistance |
| S5.1 | Recorded community transfer and effort sensitivity |

Appendix S5.6 preserves the more fully adjusted 51-island comparisons and temporal/geographical qualifications, including the historical native/introduced host-category comparison. See [revision evidence index](REVISION_EVIDENCE.md). All nine SI tables are retained.

## Rebuild

From this directory, Python 3.13 and pinned packages:

```bash
python -m pip install -r requirements.txt
python rebuild_plot_data.py --download
python plot_figures.py
python verify_render.py
python build_current_word.py --outdir build
```

Alternatively use `--git-repo /path/to/full/chocho/checkout`. Ten immutable Git blob IDs and twenty numerical fingerprints are checked. Figures 1 and 5 have new layouts; Figure 2 retains the former Figure 1 reference hash. Reference hashes for the other unchanged plots are preserved, not a claim of bit identity across renderer environments.

## Editable source and export

- [Manuscript.md](Manuscript.md) (115 paragraphs, five figures)
- [Supporting_Information.md](Supporting_Information.md) (161 paragraphs, nine tables, three figures)
- [FIGURE_CAPTIONS.md](FIGURE_CAPTIONS.md)
- [word_candidate_manifest.json](word_candidate_manifest.json) (editable source and historical candidate identity)
- [source_manifest.json](source_manifest.json) (plot-source locks)

The initial Word synchronization was verified against the author-local original; the current intentional revision is distinct. The exporter checks exact text, tables and image bytes in the current roundtrip, not original pagination. CI regenerates editable previews. No new raw model fit, raw-source publication, licence assignment, reviewer access or author approval is asserted. PR #189 and the held archive remain separate; RF numerical discrepancies and historical port attribution remain open.
