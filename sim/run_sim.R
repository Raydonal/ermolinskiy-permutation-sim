# =====================================================================
# sim/run_sim.R  --  the single simulation driver
# ---------------------------------------------------------------------
# Usage (from anywhere):
#   Rscript sim/run_sim.R            # both designs, N_SIM = 5000, all cores
#   Rscript sim/run_sim.R core 2000  # one design, fewer replications
#
# Every cell has its own data seed and its own method seed, so a cell
# gives identical results whichever worker runs it and whether it is
# run alone or with others. Each finished cell is written to
# results/cells/<design>_<id>.rds and skipped on re-run, so an
# interrupted run simply resumes.
#
# Common random numbers: within a cell, all data sets are generated
# before any test is applied and every procedure sees the same data.
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(here, ".."))
source("R/00_dgm.R"); source("R/01_methods.R")
suppressMessages(library(parallel))

args    <- commandArgs(trailingOnly = TRUE)
designs <- if (length(args) >= 1) args[1] else c("robust", "core")
if (identical(designs, "all")) designs <- c("robust", "core")
N_SIM   <- if (length(args) >= 2) as.integer(args[2]) else 5000L
CORES   <- max(1L, detectCores())
SEED    <- 20261008L

dir.create("results/cells", recursive = TRUE, showWarnings = FALSE)
jobs <- do.call(rbind, lapply(designs, make_grid))
jobs <- jobs[order(-jobs$n), ]                      # slow cells first
todo <- which(!file.exists(sprintf("results/cells/%s_%03d.rds", jobs$design, jobs$id)))
cat(sprintf("%d cells to run (%d already done), N_SIM = %d, %d cores\n",
            length(todo), nrow(jobs) - length(todo), N_SIM, CORES))

run_cell <- function(j) {
  cell <- jobs[j, ]
  dcode <- if (cell$design == "core") 0L else 1000L
  set.seed(SEED + dcode + cell$id)                  # data stream
  dats <- lapply(seq_len(N_SIM), function(r) gen_one(cell))
  set.seed(SEED + 500000L + dcode + cell$id)        # method stream
  t0 <- proc.time()[["elapsed"]]
  P <- t(vapply(dats, run_one, numeric(length(COLS))))
  colnames(P) <- COLS
  out <- list(cell = cell, p = P, n_sim = N_SIM,
              seconds = proc.time()[["elapsed"]] - t0)
  saveRDS(out, sprintf("results/cells/%s_%03d.rds", cell$design, cell$id))
  sprintf("%s %3d  n=%2d s/tau=%.1f delta=%g %-15s %.0fs", cell$design, cell$id,
          cell$n, cell$ratio, cell$delta, cell$cond, out$seconds)
}
t0 <- Sys.time()
res <- mclapply(todo, function(j) { m <- run_cell(j); cat(m, "\n"); m },
                mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
cat(sprintf("Finished %d cells in %.1f min; %d errors\n", length(todo),
            as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(bad)))
if (any(bad)) print(res[bad])
