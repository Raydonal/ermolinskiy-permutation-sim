# Measurement error in a paired permutation test: simulation code and results

This repository holds the R and C++ code, and the summary files, for a simulation study of the
paired permutation test proposed by Ermolinskiy (2024). That test propagates each subject's
reported measurement-error SDs into the permutation null distribution. The study compares it with
12 other procedures for paired data. Two of them also propagate measurement error. Six ignore the SDs:
the paired t, sign-flip, Wilcoxon, Yuen and percentile-bootstrap tests. Four weight subjects by
inverse variance, as in a meta-analysis. The samples are very small (n = 4 to 20), and the design includes conditions that break
the assumptions of the test (misreported SDs, heteroscedastic or differential error, clustering,
skewed or heavy-tailed latent values, a mean near zero).

The accompanying article is in preparation. Its reference will be added here:
[reference to be completed by the authors].

## Reproducing the results

Requirements: R >= 4.3 with a C++ toolchain and the packages

    install.packages(c("Rcpp", "ggplot2", "dplyr", "tidyr", "boot", "metafor", "WRS2"))

Then, from the repository root,

    Rscript run_all.R            # full pipeline, about 1-2 h on 4 cores
    Rscript run_all.R --no-sim   # figures, tables and numbers from the shipped results/*.csv (under a minute)

The full run goes through these steps in order: validation of the implementations (14 checks), the
simulation (112 cells x 5000 replications), the summaries, timing, the exact moments of d, the
figures, the tables and the numbers quoted in the article. `--no-sim` skips the first four steps and
starts from the CSV files in `results/`. The run writes `results/sessionInfo.txt`.

To run one design with fewer replications:

    OPENBLAS_NUM_THREADS=1 Rscript sim/run_sim.R core 1000     # "core", "robust" or "all"

`OPENBLAS_NUM_THREADS=1` stops each forked worker from starting its own BLAS threads (`run_all.R`
sets it). Each cell has its own data seed and method seed, so the results do not depend on the
number of cores. Finished cells are cached in `results/cells/*.rds` (not tracked, about 30 MB), so an
interrupted run resumes where it stopped. The cache is reused whenever the file exists. Delete
`results/cells/` after a run with fewer replications, or after any change to the data-generating
mechanism or the methods, before a full run.

## Contents

    run_all.R             the whole pipeline, in order
    R/00_dgm.R            data-generating mechanism; core design (60 cells) and robustness design (52 cells)
    R/01_methods.R        the 13 procedures, with one interface p_<key>(x, sx, y, sy)
    R/02_summaries.R      exact binomial BCa intervals for rejection rates, Bradley's criterion
    src/ermolinskiy_permu_test_SD.cpp   the focal test: src/permu_test_SD.cpp of the stests package
                          (https://github.com/fhernanb/stests, commit fcdd3bf), identical except
                          for indentation in two lines
    src/tierB_bootstraps.cpp            percentile bootstrap on the trimmed mean
    sim/run_sim.R         simulation driver (resumable)
    sim/summarise.R       cells -> results/summary.csv, truncation.csv, erm_floor.csv, pdiff.csv
    sim/timing.R          computing time per call -> results/timing.csv
    sim/shape_d.R         exact skewness and kurtosis of d -> results/shape_d.csv
    sim/figures.R         five figures -> figures/ (PDF, with PNG previews)
    sim/tables.R          four LaTeX tables -> tables/
    sim/numbers.R         every number quoted in the article -> results/numbers.csv
    checks/validate.R     checks of the implementations -> checks/validate_results.txt
    checks/check_numbers.R  checks every entry of results/numbers.csv against the LaTeX sections of the
                          article (../latex/sections); run_all.R calls it only when ../latex exists
    results/              summary files; run_log_v3.txt is the log of the simulation run

| Output | Script | File |
|---|---|---|
| procedures and computing time | `sim/tables.R`, `sim/timing.R` | `results/timing.csv`, `tables/tab_methods.tex` |
| size and power, core design | `sim/tables.R`, `sim/figures.R` | `results/summary.csv`, `tables/tab_core.tex`, figures 1-3 |
| granularity of the focal test's p-values | `sim/figures.R` | `results/erm_floor.csv`, figure 4 |
| boundary truncation of the DerSimonian-Laird estimate | `sim/tables.R` | `results/truncation.csv`, `tables/tab_trunc.tex` |
| robustness design | `sim/tables.R`, `sim/figures.R` | `results/summary.csv`, `tables/tab_robust.tex`, figure 5 |
| agreement of KH and Yuen with the paired t | `sim/summarise.R` | `results/pdiff.csv` |
| skewness and kurtosis of d | `sim/shape_d.R` | `results/shape_d.csv` |
| numbers quoted in the article | `sim/numbers.R` | `results/numbers.csv` |
| check of the article against those numbers | `checks/check_numbers.R` | `checks/check_numbers_results.txt` |

## References

Ermolinskiy, P. (2024). An extension of the permutation test for dependent data in samples with a
small number of subjects. Preprint, HAL Id: hal-04558513. https://hal.science/hal-04558513v1

Hernández, F., Usuga, O., Garcia, V., and Piedrahita, J. P. (2024). stests: Package with useful
statistical tests. R package version 0.1.0. https://github.com/fhernanb/stests

## License

GPL-3.0 (see `LICENSE`), the license of the stests package from which the focal test is taken.
