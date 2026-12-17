# =====================================================================
# run_all.R  --  the complete pipeline, in order
# ---------------------------------------------------------------------
#   Rscript run_all.R            # everything (about 1-2 h on 4 cores)
#   Rscript run_all.R --no-sim   # rebuild from the shipped results/*.csv
# Steps: validation -> simulation -> summaries -> timing -> moments of d
# -> figures -> tables -> numbers quoted in the text -> copy figures and
# tables into ../latex -> check the numbers against the manuscript
# (the last two steps only when ../latex exists).
# Session information is written to results/sessionInfo.txt.
# =====================================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")  # one BLAS thread per worker
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(here)
args <- commandArgs(trailingOnly = TRUE)
nosim <- "--no-sim" %in% args
run <- function(script, ...) {
  cat(sprintf("\n==== %s %s\n", script, paste(..., collapse = " ")))
  st <- system2(file.path(R.home("bin"), "Rscript"), c(script, ...))
  if (st != 0) stop(script, " failed with status ", st)
}
if (!nosim) {
  run("checks/validate.R")
  run("sim/run_sim.R", "all", "5000")
  run("sim/summarise.R")
  run("sim/timing.R")
}
run("sim/shape_d.R")
run("sim/figures.R")
run("sim/tables.R")
run("sim/numbers.R")
if (dir.exists("../latex")) {   # only when the manuscript sits next to the code
  dir.create("../latex/figures", showWarnings = FALSE); dir.create("../latex/tables", showWarnings = FALSE)
  file.copy(list.files("figures", "\\.pdf$", full.names = TRUE), "../latex/figures", overwrite = TRUE)
  file.copy(list.files("tables", "\\.tex$", full.names = TRUE), "../latex/tables", overwrite = TRUE)
  if (file.exists("checks/check_numbers.R")) run("checks/check_numbers.R")
}
suppressMessages(for (p in c("Rcpp", "ggplot2", "dplyr", "tidyr", "boot", "metafor", "WRS2")) library(p, character.only = TRUE))
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("\nDone.", if (dir.exists("../latex")) "Compile the manuscript with: cd ../latex && latexmk -pdf main.tex", "\n")
