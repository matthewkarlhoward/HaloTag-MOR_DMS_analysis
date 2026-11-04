# Changelog

## v1.2.1 — 2026-11-04

The preprint is posted; the deposit now says so, and the documentation catches up with
the v1.2.0 trim.

**Added**
- The preprint reference, throughout: a DOI badge and the full citation in `README.md`,
  `preferred-citation` plus `version`, `date-released`, `url` and `identifiers` in
  `CITATION.cff`, and the preprint DOI as a related identifier in `.zenodo.json`.
- A link to the companion data browser, <https://matthewkhoward.com/mor-dms/>, which the
  paper's data availability statement cites but the README did not mention.

**Changed**
- `.zenodo.json` `access_right` is now `open` rather than `restricted`.

**Fixed**
- `figure_08/README.md` still pointed at `doubles_drc_parameters.csv`,
  `doubles_metrics_table.csv` and sheet `07_validation_pharmacology`, all three removed
  in v1.2.0. Both scripts refit from `doubles_merged_points.csv`, which is what it now
  says.
- `data/variant_counts/README.md` named `08_screen_samples.csv` as the join key for the
  count files. The sheet was renumbered to `07_screen_samples.csv` in v1.2.0.
- `README.md` described the supplementary workbook as 9 sheets. It holds seven data
  sheets plus a `00_README` index.
- `MANIFEST.sha256` still listed the eight files removed in v1.2.0.
- The figure index in `README.md` gave figure 7c's script as
  `intracellular_gprotein_heatmap_rotated_pctlof_allpos.R`. That companion was deleted
  in v1.2.0; the published panel comes from
  `intracellular_gprotein_heatmap_rotated_pctlof.R`.
- `figure_07/README.md` described the `_allpos.R` companion as retained, and had a table
  header glued onto the end of the preceding sentence, so it rendered as prose.
- `figure_S10/README.md` described `fig_waterfall_pos.py` as kept for reference; v1.2.0
  dropped it.

**Removed**
- `supplementary_table/csv/08_screen_samples.csv`, a byte-identical duplicate of
  `07_screen_samples.csv` left behind by the renumbering.

## v1.2.0 — 2026-10-06

Restricted the deposit to material behind published panels, and brought the validation
pharmacology in line with the submitted manuscript.

**Added**
- `data/pharmacology/singles/` — single-mutant TruPath BRET for K100, V175 and R278:
  raw and normalized points (`singles_raw_points.csv`, `singles_norm_points.csv`) and the
  fitted parameters (`singles_norm_params.csv`, `singles_norm_grid_params.csv`).
- `figure_07/code/` — the three scripts behind them (`extract_singles_prism.py`,
  `normalize_singles.py`, `drc_singles_grid.py`), `SINGLES_TRUPATH_README.md` recording
  the per-curve plateau normalization, and `panels/singles_norm_grid.pdf`.
- `data/pharmacology/sr17018/` — the SR-17018 TruPath wells plus a README recording which
  plates were used and why.
- `figure_05/code/trupath_emax_bar_40mm.py` (with `_points` and `_with_sr17018` variants)
  and `panels/trupath_emax_bar_40mm.pdf`.
- `figure_04/code/density_scatter.py` and the restyled 4b and 4d scatters.
- `supplementary_table/csv/07_screen_samples.csv` — per-sample screening metadata, 532
  rows, one per sorted bin, with `variant_counts_filename` as the join key into
  `data/variant_counts/`.

**Changed**
- Figure 7c is now the single-mutant BRET grid;
  `figure_07/code/intracellular_gprotein_heatmap_rotated_pctlof_allpos.R` was dropped.
- `supplementary_table/MOR_DMS_supplementary_data.xlsx` rebuilt to seven data sheets plus
  a `00_README` index, with `build_supplementary_table.py` and `sheet_index.csv` aligned
  to it.
- Figure 5c panel replaced by the 40 mm version (`trupath_emax_bar_40mm.pdf`).
- Title, author list and DOI updated to match the submitted manuscript.

**Fixed**
- `data/pharmacology/WT_cAMP_vs_TRUPATH_All_Drugs.xlsx` had its TruPath and cAMP column
  headers swapped. Fixed at source, so `figure_01/code/camp_vs_trupath_*.R` no longer
  compensate for it.

**Removed**
- `data/pharmacology/doubles/doubles_drc_parameters.csv` and `doubles_metrics_table.csv`.
  The figure 8 scripts refit every curve from `doubles_merged_points.csv`, so the
  parameter tables were redundant.
- `supplementary_table/csv/07_validation_pharmacology.csv`, superseded by
  `07_screen_samples.csv`.
- `figure_S10/code/fig_waterfall_pos.py`, folded into `fig_119_panel.py`.
- The README's 'Running the code' section.

## v1.1.0 — 2026-09-15

Brought in line with the revised manuscript (11 supplemental figures).

**Added**
- `figure_S10/` — Identification of the A119L change-of-efficacy variant. One script
  (`fig_119_panel.py`) renders the whole figure: the position waterfall that nominates
  119, and all 19 substitutions at 119.
- `data/modeling/` — `scores_long.parquet`, `expression.parquet`, `positions.parquet`,
  `ligands.yaml`, the inputs for the above.
- `figure_03` panel d — the EC50/Emax Venn (`venn_2SD.py`; 29 / 27 / 49) and the overlap
  cartoon colouring, plus the ChimeraX assets and the overlap analysis README.
- `figure_08` panels d, f, g — `rank_example_curves.py` (WT / A119L and K100N /
  A119L+K100N) and `heatmap_double_activation.py` (WT reference row above the doubles).
- `data/pharmacology/doubles/doubles_drc_parameters.csv`, `doubles_metrics_table.csv`.
- `requirements.txt`, `r-requirements.txt`, `REPRODUCING.md`, `MANIFEST.sha256`,
  `CHANGELOG.md`.

**Changed**
- `figure_S10` (double-mutant BRET) renumbered to `figure_S11`.
- Figure index updated for Figure 1 panel d and the Figure 5g colourbar, which is now
  labelled semantically rather than as +/-.

**Removed**
- `figure_08/code/fig8_bottom_row.py` and its panel. Superseded: the bar chart is no
  longer in the figure and the heatmap moved to its own script.

**Fixed**
- `07_validation_pharmacology` counted replicates with `rep.nunique()`, but `rep`
  restarts in each of the two double-mutant runs, so pooled WT and A119L were reported
  as n=6 instead of n=10. The per-replicate SEMs were affected the same way.
- `supplementary_table/README.md` repeated the manuscript's ligand-shell definition
  (any heavy atom within 4.5 A). The rule that actually produced the table is side-chain
  atoms within 5.0 A for first shell and 4.5 A for second.

## v1.0.0 — 2026-08-21

Initial export: code and input data for all figures, one folder per main and
supplemental figure, the consolidated supplementary data workbook, and the 532 per-bin
variant count tables.
