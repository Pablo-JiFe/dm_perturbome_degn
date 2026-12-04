suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(FNN)
  library(Matrix)
  library(purrr)
  library(readr)
  library(RSpectra)
  library(tibble)
  library(tidyr)
})

source("scripts/_config.R")
source("scripts/_lib.R")

set.seed(RNG_SEED)

dir.create("data/derived/sensitivity", recursive = TRUE, showWarnings = FALSE)
dir.create("results/sensitivity", recursive = TRUE, showWarnings = FALSE)

meta <- read_parquet("data/derived/unit_meta.parquet")
effectors <- read_parquet("data/derived/effector_membership.parquet")
primary_edges <- read_parquet("data/derived/type_edges.parquet")

stopifnot(
  nrow(meta) > 1L,
  !anyDuplicated(meta$unit),
  nrow(effectors) > 0L,
  all(c("unit", "n_neurons", EFFECTOR_GROUP_GRID) %in% names(effectors))
)

summarize_scenario <- function(P, scenario, min_synapses, rho, group_col, n_edges) {
  summarize_perturbome_matrix(P, meta, ZERO_TOL) |>
    mutate(
      scenario = scenario,
      min_synapses = min_synapses,
      rho = rho,
      effector_grouping = group_col,
      n_edges = n_edges,
      .before = 1
    )
}

checkpoint <- function(summaries) {
  bind_rows(summaries) |>
    write_tsv("results/sensitivity/model_sensitivity.partial.tsv")
}

# Reuse the already-computed primary perturbome exactly as in the original v2.
primary_long <- read_parquet("results/perturbome_indirect.parquet")
primary_sig <- signature_matrix_from_long(primary_long, source_order = meta$unit)
primary_P <- t(primary_sig$X)
dimnames(primary_P) <- list(colnames(primary_sig$X), rownames(primary_sig$X))

summaries <- list(
  summarize_scenario(
    primary_P,
    scenario = "primary",
    min_synapses = PRIMARY_MIN_SYNAPSES,
    rho = PRIMARY_RHO,
    group_col = PRIMARY_EFFECTOR_GROUP,
    n_edges = nrow(primary_edges)
  )
)

rm(primary_long, primary_sig, primary_P)
gc(full = TRUE)

# 1) Edge-threshold sensitivity.
#
# The expensive raw-edge aggregation is performed in a separate R process.
# When that process exits, Arrow/DuckDB memory is returned to the OS before
# the threshold graph is loaded and propagated here.
for (threshold in sort(setdiff(SYNAPSE_GRID, PRIMARY_MIN_SYNAPSES))) {
  message("synapse-threshold sensitivity: ", threshold)

  out <- file.path(
    "data/derived/sensitivity",
    sprintf("type_edges_min%d.parquet", threshold)
  )

  child_output <- suppressWarnings(
    system2(
      command = file.path(R.home("bin"), "Rscript"),
      args = c(
        "scripts/06_materialize_threshold.R",
        as.character(threshold),
        out
      ),
      stdout = TRUE,
      stderr = TRUE
    )
  )

  if (length(child_output)) {
    cat(child_output, sep = "\n")
    cat("\n")
  }

  status <- attr(child_output, "status")
  if (is.null(status)) status <- 0L

  if (!identical(as.integer(status), 0L)) {
    stop(
      "threshold materialization failed for threshold = ",
      threshold,
      "; child exit status = ",
      status
    )
  }

  e <- read_parquet(out)

  stopifnot(
    nrow(e) > 0L,
    all(e$count > 0),
    all(e$pre %in% meta$unit),
    all(e$post %in% meta$unit),
    !anyDuplicated(paste(e$pre, e$post, sep = "\r"))
  )

  model <- compute_perturbome_iterative(
    edges = e,
    meta = meta,
    effectors = effectors,
    rho = PRIMARY_RHO,
    group_col = PRIMARY_EFFECTOR_GROUP,
    negative_tol = NEGATIVE_TOL
  )

  message(
    "threshold ", threshold,
    ": edges = ", model$n_edges,
    "; iterations = ", model$iterations,
    "; residual = ", signif(model$residual, 4)
  )

  summaries[[length(summaries) + 1L]] <- summarize_scenario(
    model$indirect,
    scenario = "synapse_threshold",
    min_synapses = threshold,
    rho = PRIMARY_RHO,
    group_col = PRIMARY_EFFECTOR_GROUP,
    n_edges = model$n_edges
  )

  checkpoint(summaries)

  rm(e, model)
  gc(full = TRUE)
}

# 2) Propagation-depth sensitivity: unchanged exact solver.
for (rho in setdiff(RHO_GRID, PRIMARY_RHO)) {
  message("rho sensitivity: ", rho)

  model <- compute_perturbome(
    edges = primary_edges,
    meta = meta,
    effectors = effectors,
    rho = rho,
    group_col = PRIMARY_EFFECTOR_GROUP,
    negative_tol = NEGATIVE_TOL
  )

  summaries[[length(summaries) + 1L]] <- summarize_scenario(
    model$indirect,
    scenario = "rho",
    min_synapses = PRIMARY_MIN_SYNAPSES,
    rho = rho,
    group_col = PRIMARY_EFFECTOR_GROUP,
    n_edges = model$n_edges
  )

  checkpoint(summaries)

  rm(model)
  gc(full = TRUE)
}

# 3) Output-taxonomy sensitivity: unchanged original membership semantics.
for (group_col in setdiff(EFFECTOR_GROUP_GRID, PRIMARY_EFFECTOR_GROUP)) {
  message("effector-taxonomy sensitivity: ", group_col)

  model <- compute_perturbome(
    edges = primary_edges,
    meta = meta,
    effectors = effectors,
    rho = PRIMARY_RHO,
    group_col = group_col,
    negative_tol = NEGATIVE_TOL
  )

  summaries[[length(summaries) + 1L]] <- summarize_scenario(
    model$indirect,
    scenario = "effector_taxonomy",
    min_synapses = PRIMARY_MIN_SYNAPSES,
    rho = PRIMARY_RHO,
    group_col = group_col,
    n_edges = model$n_edges
  )

  checkpoint(summaries)

  rm(model)
  gc(full = TRUE)
}

sensitivity <- bind_rows(summaries) |>
  arrange(
    factor(
      scenario,
      levels = c("primary", "rho", "synapse_threshold", "effector_taxonomy")
    ),
    rho,
    min_synapses,
    effector_grouping
  )

write_tsv(sensitivity, "results/sensitivity/model_sensitivity.tsv")
unlink("results/sensitivity/model_sensitivity.partial.tsv")

message("sensitivity analysis ready: ", nrow(sensitivity), " scenarios")
