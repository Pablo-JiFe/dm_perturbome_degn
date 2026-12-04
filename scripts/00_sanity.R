suppressPackageStartupMessages({
  library(arrow)
  library(DBI)
  library(duckdb)
  library(dplyr)
  library(FNN)
  library(ggplot2)
  library(glmnet)
  library(igraph)
  library(irlba)
  library(Matrix)
  library(purrr)
  library(readr)
  library(RSpectra)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(uwot)
})

source("scripts/_config.R")
source("scripts/_lib.R")

dir.create("results", recursive = TRUE, showWarnings = FALSE)

packages <- c(
  "arrow", "DBI", "duckdb", "dplyr", "FNN", "ggplot2", "glmnet",
  "igraph", "irlba", "Matrix", "purrr", "readr", "RSpectra", "stringr",
  "tibble", "tidyr", "uwot"
)

package_versions <- tibble(
  package = packages,
  version = map_chr(packages, \(x) as.character(packageVersion(x)))
)
write_tsv(package_versions, "results/package_versions.tsv")

# Tiny directed cycle with known unit order. This test is intentionally data-free
# and runs before the expensive pipeline so orientation/name regressions fail fast.
meta <- tibble(
  unit = c("A", "B", "C", "D", "E", "F"),
  type = c("T1", "T1", "T2", "T3", "T3", "T3")
)

edges <- tribble(
  ~pre, ~post, ~count,
  "A",  "B",   4,
  "B",  "C",   3,
  "C",  "D",   5,
  "D",  "A",   2,
  "A",  "C",   1,
  "A",  "E",   3,
  "C",  "F",   2,
  "B",  "E",   3,
  "E",  "C",   1,
  "F",  "B",   2
)

effectors <- tribble(
  ~unit, ~effector_group_fine, ~n_neurons,
  "C",   "E1",                 1,
  "D",   "E2",                 1,
  "E",   "E1",                 1,
  "F",   "E2",                 1
)

rho <- 0.80
model <- compute_perturbome(
  edges = edges,
  meta = meta,
  effectors = effectors,
  rho = rho,
  group_col = "effector_group_fine"
)

stopifnot(
  identical(colnames(model$raw), meta$unit),
  identical(rownames(model$raw), c("E1", "E2")),
  identical(dimnames(model$indirect), dimnames(model$raw)),
  all(model$indirect >= 0),
  all(is.finite(model$indirect))
)

# Independent dense evaluation of B %*% solve(I-W) checks the transposed sparse
# solve used by compute_perturbome().
wm <- build_weight_matrix(edges, meta$unit, rho)
B <- matrix(
  c(
    0, 0, 1, 0,
    0, 0, 0, 1
  ),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(c("E1", "E2"), meta$unit)
)
reference_raw <- B %*% solve(diag(4) - as.matrix(wm$W))
stopifnot(max(abs(reference_raw - model$raw)) < 1e-10)

# The low-memory solver used by P06 must reproduce the exact sparse solve.
model_iterative <- compute_perturbome_iterative(
  edges = edges,
  meta = meta,
  effectors = effectors,
  rho = rho,
  group_col = "effector_group_fine",
  tol = 1e-12
)
stopifnot(
  identical(dimnames(model_iterative$raw), dimnames(model$raw)),
  identical(dimnames(model_iterative$indirect), dimnames(model$indirect)),
  max(abs(model_iterative$raw - model$raw)) < 1e-10,
  max(abs(model_iterative$indirect - model$indirect)) < 1e-10
)

# Zero signatures must remain inactive rather than receiving artificial Hill
# numbers or breadth values downstream.
zero_test <- normalize_signatures(
  rbind(zero = c(0, 0), active = c(1, 3)),
  zero_tol = ZERO_TOL
)
stopifnot(
  identical(unname(zero_test$active), c(FALSE, TRUE)),
  all(zero_test$prob["zero", ] == 0)
)

# The closest vector to A is another T1, but the H3 helper must skip same-type
# units and return a distinct annotated type.
prob <- rbind(
  A = c(1.000, 0.000),
  B = c(0.999, 0.001),
  C = c(0.900, 0.100),
  D = c(0.100, 0.900)
)
prob <- prob / rowSums(prob)

nn <- nearest_distinct_type(prob, rownames(prob), meta)
n_types <- meta$type[match(nn$nearest_source, meta$unit)]
source_types <- meta$type[match(nn$source, meta$unit)]
stopifnot(all(n_types != source_types))

message("v2 core sanity checks: PASS")
