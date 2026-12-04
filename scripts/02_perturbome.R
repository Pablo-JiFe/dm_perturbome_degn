suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(Matrix)
  library(readr)
  library(RSpectra)
  library(tibble)
  library(tidyr)
})

source("scripts/_config.R")
source("scripts/_lib.R")

dir.create("results", recursive = TRUE, showWarnings = FALSE)

edges <- read_parquet("data/derived/type_edges.parquet")
meta <- read_parquet("data/derived/unit_meta.parquet")
effectors <- read_parquet("data/derived/effector_membership.parquet")

stopifnot(
  nrow(edges) > 0L,
  nrow(meta) > 1L,
  nrow(effectors) > 0L,
  !anyDuplicated(meta$unit)
)

model <- compute_perturbome(
  edges = edges,
  meta = meta,
  effectors = effectors,
  rho = PRIMARY_RHO,
  group_col = PRIMARY_EFFECTOR_GROUP,
  negative_tol = NEGATIVE_TOL
)

raw_long <- matrix_to_long(model$raw)
indirect_long <- matrix_to_long(model$indirect)

expected_rows <- nrow(meta) * model$n_effector_groups
stopifnot(
  nrow(raw_long) == expected_rows,
  nrow(indirect_long) == expected_rows,
  setequal(unique(raw_long$source), meta$unit),
  setequal(unique(indirect_long$source), meta$unit),
  n_distinct(raw_long$effector_group) == model$n_effector_groups,
  n_distinct(indirect_long$effector_group) == model$n_effector_groups
)

write_parquet(raw_long, "results/perturbome_raw.parquet")
write_parquet(indirect_long, "results/perturbome_indirect.parquet")

leading <- model$leading_eigenvalue
qc <- tibble(
  quantity = c(
    "n_units",
    "n_type_edges",
    "n_effector_groups",
    "min_synapses_per_neuron_pair",
    "rho",
    "lambda_before_rescale",
    "leading_eigenvalue_real",
    "leading_eigenvalue_imaginary",
    "n_zero_input_units",
    "min_indirect_influence",
    "max_indirect_influence"
  ),
  value = c(
    nrow(meta),
    model$n_edges,
    model$n_effector_groups,
    PRIMARY_MIN_SYNAPSES,
    PRIMARY_RHO,
    model$lambda_before_rescale,
    Re(leading),
    Im(leading),
    model$n_zero_input_units,
    min(model$indirect),
    max(model$indirect)
  )
)

write_tsv(qc, "results/model_qc.tsv")

message(
  "perturbome ready: ",
  model$n_effector_groups,
  " effector groups x ",
  nrow(meta),
  " perturbations; rho = ",
  PRIMARY_RHO
)
