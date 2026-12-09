# Supplementary Figure 3, step 1 of 3: the perturbome along an even grid of rho.
#
# rho from 0.50 to 0.99 every 0.01, with the primary model otherwise unchanged
# (5 synapses per neuron pair, fine effector groups, iterative solver of _lib.R).
# For each rho we keep only what the figure needs: the effective number of units
# feeding each effector group, exp(Shannon entropy) of the group's row of the
# indirect perturbome. Ranking the groups by this number gives the effector
# order (specialised, fed by few units, to generalised, fed by many).
#
# Each rho is saved to results/rho_grid/ as soon as it finishes, so a stopped
# run resumes where it was. Cores: select_cores in scripts/_config.R.
#
# Output: results/rho_grid_feeding_units.rds (effector groups x rho values)

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(Matrix)
  library(RSpectra)
  library(parallel)
  library(future)
  library(furrr)
})

source("scripts/_config.R")
source("scripts/_lib.R")

edges <- read_parquet("data/derived/type_edges.parquet")
meta <- read_parquet("data/derived/unit_meta.parquet")
effectors <- read_parquet("data/derived/effector_membership.parquet")

rhos <- round(seq(0.50, 0.99, by = 0.01), 2)

out_dir <- "results/rho_grid"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file_of <- function(rho) file.path(out_dir, sprintf("feeding_units_rho_%.2f.rds", rho))

# Effective number of units feeding each effector group (one value per row of P).
feeding_units <- function(P) {
  p <- P / rowSums(P)
  exp(-rowSums(ifelse(p > 0, p * log(p), 0)))
}

# Rho values not computed yet, slowest (highest rho) first.
todo <- sort(rhos[!file.exists(file_of(rhos))], decreasing = TRUE)
message(length(todo), " of ", length(rhos), " rho values to compute")

cores <- max(1L, min(select_cores, detectCores() - 1L))
plan(multisession, workers = cores)

future_walk(todo, function(rho) {
  t0 <- Sys.time()

  model <- compute_perturbome_iterative(
    edges = edges,
    meta = meta,
    effectors = effectors,
    rho = rho,
    group_col = PRIMARY_EFFECTOR_GROUP,
    negative_tol = NEGATIVE_TOL
  )

  saveRDS(feeding_units(model$indirect), file_of(rho))

  message(sprintf(
    "rho %.2f done: %d iterations, %.1f min",
    rho, model$iterations, as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ))
}, .options = furrr_options(packages = c("Matrix", "RSpectra"), scheduling = Inf))

plan(sequential)

stopifnot(all(file.exists(file_of(rhos))))

feed_list <- lapply(rhos, function(rho) readRDS(file_of(rho)))
groups <- names(feed_list[[1L]])

stopifnot(
  length(groups) > 1L,
  all(vapply(feed_list, function(x) identical(names(x), groups), logical(1L)))
)

feed <- do.call(cbind, feed_list)
dimnames(feed) <- list(groups, sprintf("%.2f", rhos))

stopifnot(all(is.finite(feed)))

saveRDS(feed, "results/rho_grid_feeding_units.rds")

message("rho grid ready: ", nrow(feed), " effector groups x ", ncol(feed), " rho values")
