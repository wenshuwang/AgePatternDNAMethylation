# Figure and table code

This folder is the central index for every manuscript figure and table. The
analysis code remains in its original canonical files so the working pipeline,
relative paths, and Git history are not changed. Use the links below instead of
making duplicate copies of figure code.

## Fastest entry point

After filtering has created the current `relevant_rds/` results, run this from
the repository root:

```r
source("run_final_outputs.R")
```

That command creates Table 1, Figure 3, Supplementary Figure 4, and clustering
Figures 2 and 5 under `final_outputs/`.

## Manuscript output map

| Manuscript item | Canonical code | Supporting code | Expected output or status |
|---|---|---|---|
| Figure 1 | Manuscript assembly | [`analysis/01_preprocessing.Rmd`](../analysis/01_preprocessing.Rmd) | Workflow schematic; assembled manually |
| Figure 2 | [`analysis/03_clustering.Rmd`](../analysis/03_clustering.Rmd) | [`analysis/03_clustering_helpers.Rmd`](../analysis/03_clustering_helpers.Rmd) | `final_outputs/figure2.pdf` |
| Figure 3 | [`R/final_outputs.R`](../R/final_outputs.R) | [`run_final_outputs.R`](../run_final_outputs.R) | `final_outputs/figure3.pdf` and `.png` |
| Figure 4 | Circos section of [`analysis/02_filtering.Rmd`](../analysis/02_filtering.Rmd) | `CPG_position.csv` and the HM450 manifest | Not run automatically because the whole-genome coordinate file is not tracked |
| Figure 5 | [`analysis/03_clustering.Rmd`](../analysis/03_clustering.Rmd) | [`analysis/03_clustering_helpers.Rmd`](../analysis/03_clustering_helpers.Rmd) | `final_outputs/figure5.pdf` |
| Table 1 | `build_aacpg_table()` and `save_aacpg_table()` in [`R/final_outputs.R`](../R/final_outputs.R) | [`run_final_outputs.R`](../run_final_outputs.R) | `final_outputs/table1_aacpg_counts.csv`, `.pdf`, and `.png` |
| Supplementary Figures 1, 2, and 5 | [`analysis/01_preprocessing.Rmd`](../analysis/01_preprocessing.Rmd) | [`analysis/01_preprocessing_helpers.Rmd`](../analysis/01_preprocessing_helpers.Rmd) | Preprocessing figures |
| Supplementary Figure 3 | [`analysis/02_filtering.Rmd`](../analysis/02_filtering.Rmd) | [`analysis/02_filtering_helpers.Rmd`](../analysis/02_filtering_helpers.Rmd) | Filtering diagnostic figure |
| Supplementary Figure 4 | `save_figure3()` in [`R/final_outputs.R`](../R/final_outputs.R) | [`run_final_outputs.R`](../run_final_outputs.R) | `final_outputs/supplementary_figure4.pdf` |

A machine-readable version of this map is available in
[`figure_code_manifest.csv`](figure_code_manifest.csv).

## Where to make reviewer-requested changes

| Requested change | Edit here |
|---|---|
| Change aaCpG thresholds | [`filter_settings.R`](../filter_settings.R) |
| Change filtering or fallback behavior | [`R/filtering_core.R`](../R/filtering_core.R) and [`analysis/02_filtering.Rmd`](../analysis/02_filtering.Rmd) |
| Change Table 1 formatting or counts display | [`R/final_outputs.R`](../R/final_outputs.R) |
| Change Figure 3 or Supplementary Figure 4 layout | [`R/final_outputs.R`](../R/final_outputs.R) |
| Change heatmaps, trajectories, or enrichment panels | [`analysis/03_clustering_helpers.Rmd`](../analysis/03_clustering_helpers.Rmd) and [`analysis/03_clustering.Rmd`](../analysis/03_clustering.Rmd) |
| Change preprocessing supplementary plots | [`analysis/01_preprocessing.Rmd`](../analysis/01_preprocessing.Rmd) |
| Change which final outputs run automatically | [`run_final_outputs.R`](../run_final_outputs.R) |

## Organization rules

- Edit the linked canonical source file rather than copying a figure chunk into
  another notebook.
- Keep exploratory or superseded plots under `archive/`, not in the live
  numbered pipeline.
- Treat `final_outputs/` and `fig_repository/` as generated/output locations,
  not as source-code locations.
- When a reviewer requests a change, record the manuscript item and canonical
  source path from the table above so the edit can be traced later.

