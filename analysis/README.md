# Analysis pipeline

Run the notebooks in numerical order. Within each numbered stage, run the
helper notebook first because it loads packages and defines functions used by
the main notebook.

| Order | Helper notebook | Analysis notebook | Main outputs |
|---|---|---|---|
| 1 | `01_preprocessing_helpers.Rmd` | `01_preprocessing.Rmd` | standardized data, matrices, supplementary figures |
| 2 | `02_filtering_helpers.Rmd` | `02_filtering.Rmd` | age-associated CpGs, tables, filtering figures |
| 3 | `03_clustering_helpers.Rmd` | `03_clustering.Rmd` | trajectory clusters, Figures 2 and 5 |

The root-level `filter_settings.R` file contains the active aaCpG thresholds.
`run_filtering.R` loads the filtering helpers, writes the result checkpoints,
and uses the 4,176-of-4,641-sample (approximately 90%) CpG background.

## Fresh raw-data run

From the repository root, run:

```r
source("run_preprocessing.R")
```

This is the reproducible raw-data route. It derives the sample and CpG lists
without loading Kevin's archived checkpoints, verifies the original 393,628
dataset-coverage CpGs and 256,529 downstream CpGs, creates 10 split files, and
then creates the six all/male/female mean and SD matrices. If any checkpoint
count differs, it stops before starting the expensive split and matrix steps.

## Resume behavior

The notebooks save intermediate `.rds` files so long analyses can resume from
later chunks. Run earlier chunks at least once to create the objects required
by downstream stages.

If the raw-data preprocessing stage cannot be rerun, filtering can resume from
the validated original checkpoint and matrix files under
`comparison/kevin_old/`. See the root `README.md` and `comparison/README.md`
for the required filenames. This is an optional fallback; complete local
outputs are preferred automatically and remain separate from archived files.

## Final manuscript outputs

After filtering has created the corrected `*_list.rds`, `*_select_cpg.rds`, and
`*_results.rds` files, generate the final code-based outputs from the repository
root with:

```r
source("run_final_outputs.R")
```

This creates a `final_outputs/` folder containing:

- Table 1 as CSV, PDF, and PNG;
- Figure 3 as PDF and PNG;
- Supplementary Figure 4 as PDF;
- clustering Figures 2 and 5 as PDF; and
- reusable cluster-assignment RDS files under `relevant_rds/`.

To make only the quick table and overlap figures without rerunning clustering:

```r
options(agepattern.run_clustering = FALSE)
source("run_final_outputs.R")
```

Figure 1 is a manually assembled workflow schematic in the manuscript. The
original Figure 4 code also requires `CPG_position.csv`, the whole-genome CpG
coordinate file used in the original analysis; that large reference file is not
included in this repository, so Figure 4 is not run automatically.

## Paths

Every notebook loads `../R/project_paths.R` and then resolves inputs from the
repository root. Do not replace these with computer-specific absolute paths.

## Archived code

Exploratory and superseded notebooks are under `archive/`. They are kept for
history but are not prerequisites for this pipeline.
