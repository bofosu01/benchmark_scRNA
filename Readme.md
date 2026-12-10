## Benchmarking scRNA-seq Differential Expression Methods Under Cell-Number Imbalance and Donor Variation

## Pipeline

1.  Simulate control vs severe data with Splatter (with/without donor effect; ratios 1:1, 1:5, 1:10).
2.  Run four DE methods: Wilcoxon, MAST, MAST-RE, NEBULA.
3.  Compute FDR, TPR, Type I error, AUROC, AUPRC, runtime and draw figures.

## Design

| Scenario        | Donor effect (loc, scale)     |
|-----------------|-------------------------------|
| No donor effect | (0, 0)                        |
| Donor effect    | (0.1, 0.1) — Splatter default |

| Ratio (control : severe) | Control cells | Severe cells |
|--------------------------|---------------|--------------|
| 1:1                      | 100           | 100          |
| 1:5                      | 100           | 500          |
| 1:10                     | 100           | 1000         |

10 donors per group, 10,000 genes, 10% DE per group, 3 replicates. Tested genes = detected in ≥10% of cells in either group.

## Methods

| Method   | Model                                      | Donor effect |
|----------|--------------------------------------------|--------------|
| Wilcoxon | Rank-sum on log1p(CP10k)                   | No           |
| MAST     | Hurdle on log2(CPM+1), cngeneson covariate | No           |
| MAST-RE  | MAST + donor random effect (glmer)         | Yes          |
| NEBULA   | Negative-binomial mixed model              | Yes          |

Calls at BH-adjusted p \< 0.05.

## Requirements

## **R 4.6.1** (or compatible)

- Packages: [splatter](https://bioconductor.org/packages/3.24/bioc/vignettes/splatter/inst/doc/splatter.html), [SingleCellExperiment](https://bioconductor.org/packages/release/bioc/html/SingleCellExperiment.html), [Matrix](https://www.rdocumentation.org/packages/Matrix/versions/1.7-6), [data.table](https://www.rdocumentation.org/packages/data.table/versions/1.18.6.1), [MAST](https://bioconductor.org/packages/release/bioc/html/MAST.html), [nebula](https://github.com/lhe17/nebula), [pROC](https://github.com/cran/pROC), [PRROC](https://www.rdocumentation.org/packages/PRROC/versions/1.3.1), [ggplot2](https://ggplot2.tidyverse.org/), [matrixStats](https://www.rdocumentation.org/packages/matrixStats/versions/1.5.0)

## Install

```{bash}
bash Rscript scripts/install_packages.R
```

## Run

Then run the pipeline:

```{bash}
Rscript scripts/simulation.R # simulate
Rscript scripts/driver.R # run DE methods (resumable)
Rscript scripts/figures.R # metrics + figures
```

Or use the wrapper:

```{bash}
bash scripts/run_all.sh             
bash scripts/run_all.sh --resim     # redo simulation
bash scripts/run_all.sh --fresh     # wipe and restart
```

## Outputs

All under `results/sim/`:

- `all_runs.csv` — stacked DE results

- `metrics_runs.csv`, `metrics_summary.csv` — metrics per run and mean ± SD

- `figures/` — `fdr.png`, `tpr.png`, `type1_error.png`, `auroc.png`, `auprc.png`, `fdr_topN.png`, `tpr_topN.png`, `tradeoff.png`, `runtime.png`
