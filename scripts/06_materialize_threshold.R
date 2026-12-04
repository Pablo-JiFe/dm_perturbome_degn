suppressPackageStartupMessages({
  library(arrow)
  library(DBI)
  library(duckdb)
})

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) {
    stop("usage: 06_materialize_threshold.R THRESHOLD OUTPUT_PARQUET")
  }

  threshold <- suppressWarnings(as.integer(args[[1L]]))
  out <- args[[2L]]

  if (is.na(threshold) || threshold < 1L) {
    stop("threshold must be a positive integer")
  }

  edge_path <- "data/raw/connectome-weights-male-cns-v1.0-minconf-0.5.feather"
  map_path <- "data/derived/body_to_unit.parquet"
  tmp_dir <- "data/derived/sensitivity/duckdb_tmp"

  stopifnot(file.exists(edge_path), file.exists(map_path))

  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  # Keep the 1.1-GB Feather file lazy/out-of-core. Do not materialize it as an
  # Arrow Table in this R process.
  edges_arrow <- open_dataset(edge_path, format = "feather")

  # This mapping is small. Register an ordinary data.frame using DuckDB's
  # supported zero-copy data-frame interface.
  annotation_map <- read_parquet(map_path) |>
    as.data.frame()

  stopifnot(
    nrow(annotation_map) > 0L,
    all(c("bodyId", "unit") %in% names(annotation_map))
  )

  tmp_abs <- normalizePath(tmp_dir, mustWork = TRUE)

  con <- dbConnect(
    duckdb(
      shared_home = FALSE,
      config = list(
        memory_limit = "2GB",
        threads = "2",
        temp_directory = tmp_abs,
        preserve_insertion_order = "false"
      )
    )
  )

  on.exit({
    try(duckdb_unregister_arrow(con, "raw_edges"), silent = TRUE)
    try(duckdb_unregister(con, "body_to_unit"), silent = TRUE)
    try(dbDisconnect(con), silent = TRUE)
  }, add = TRUE)

  duckdb_register_arrow(con, "raw_edges", edges_arrow)
  duckdb_register(con, "body_to_unit", annotation_map)

  out_abs <- normalizePath(out, mustWork = FALSE)
  unlink(out_abs)

  sql <- sprintf(
    "COPY (
       SELECT
         pre_map.unit  AS pre,
         post_map.unit AS post,
         SUM(e.weight)::DOUBLE AS count
       FROM raw_edges e
       INNER JOIN body_to_unit pre_map
         ON e.body_pre = pre_map.bodyId
       INNER JOIN body_to_unit post_map
         ON e.body_post = post_map.bodyId
       WHERE e.weight >= %d
       GROUP BY pre_map.unit, post_map.unit
     ) TO '%s' (FORMAT PARQUET, COMPRESSION SNAPPY)",
    threshold,
    gsub("'", "''", out_abs)
  )

  dbExecute(con, sql)

  if (!file.exists(out_abs) || file.info(out_abs)$size <= 0) {
    stop("DuckDB COPY completed without producing a non-empty Parquet file")
  }

  # Validate the materialized graph before returning success to P06.
  e <- read_parquet(out_abs)
  stopifnot(
    nrow(e) > 0L,
    all(c("pre", "post", "count") %in% names(e)),
    all(is.finite(e$count)),
    all(e$count > 0),
    !anyDuplicated(paste(e$pre, e$post, sep = "\r"))
  )

  message(
    "threshold graph materialized: ",
    threshold,
    "; edges = ",
    nrow(e),
    "; file = ",
    out
  )
}

main()
