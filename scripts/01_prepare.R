suppressPackageStartupMessages({
  library(arrow)
  library(DBI)
  library(duckdb)
  library(dplyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(tibble)
})

source("scripts/_config.R")
source("scripts/_lib.R")

dir.create("data/derived", recursive = TRUE, showWarnings = FALSE)
dir.create("results", recursive = TRUE, showWarnings = FALSE)

annotation_path <- "data/raw/body-annotations-male-cns-v1.0-minconf-0.5.feather"
edge_path <- "data/raw/connectome-weights-male-cns-v1.0-minconf-0.5.feather"

stopifnot(file.exists(annotation_path), file.exists(edge_path))

required_annotation_cols <- c("bodyId", "status", "type")
optional_annotation_cols <- c(
  "instance", "flow", "superclass", "class", "subclass",
  "somaNeuromere", "entryNerve", "exitNerve", "somaSide"
)

ann <- read_feather(annotation_path)
stopifnot(all(required_annotation_cols %in% names(ann)))

for (nm in setdiff(optional_annotation_cols, names(ann))) {
  ann[[nm]] <- NA_character_
}

ann <- ann |>
  mutate(across(where(is.factor), as.character)) |>
  filter(
    status == "Traced",
    !is.na(type),
    type != ""
  ) |>
  mutate(
    superclass_lc = str_to_lower(coalesce(superclass, "")),
    flow_lc = str_to_lower(coalesce(flow, "")),
    nerve = coalesce(entryNerve, exitNerve),
    unit = type,
    unit = if_else(
      !is.na(somaNeuromere) &
        str_detect(
          superclass_lc,
          "vnc|ascending|descending|motor|sensory"
        ),
      str_c(unit, somaNeuromere, sep = "|"),
      unit
    ),
    unit = if_else(
      flow_lc %in% c("afferent", "efferent") & !is.na(nerve),
      str_c(unit, nerve, sep = "|"),
      unit
    ),
    is_effector =
      flow_lc == "efferent" |
      str_detect(
        superclass_lc,
        "motor|endocrine|visceral|circulatory|efferent"
      ),
    effector_group_fine = if_else(
      is_effector,
      str_c(
        coalesce(class, superclass, "effector"),
        coalesce(subclass, ""),
        coalesce(somaNeuromere, ""),
        coalesce(exitNerve, ""),
        sep = "|"
      ) |>
        str_replace_all("\\|+$", "") |>
        str_replace_all("\\|+", "|"),
      NA_character_
    ),
    effector_group_coarse = if_else(
      is_effector,
      str_c(
        coalesce(class, superclass, "effector"),
        coalesce(somaNeuromere, ""),
        sep = "|"
      ) |>
        str_replace_all("\\|+$", "") |>
        str_replace_all("\\|+", "|"),
      NA_character_
    ),
    effector_group_superclass = if_else(
      is_effector,
      coalesce(superclass, class, "effector"),
      NA_character_
    )
  )

stopifnot(nrow(ann) > 0L, !anyDuplicated(ann$bodyId))

# A unit is defined from type plus the explicit neuromere/nerve qualifiers above;
# therefore it must never contain more than one annotated type.
unit_consistency <- ann |>
  count(unit, type) |>
  count(unit, name = "n_types") |>
  filter(n_types != 1L)
stopifnot(nrow(unit_consistency) == 0L)

body_to_unit <- ann |>
  transmute(bodyId, unit)

unit_meta <- ann |>
  group_by(unit) |>
  summarise(
    n_neurons = n(),
    type = first_non_missing(type),
    superclass = first_non_missing(superclass),
    supertype = first_non_missing(supertype),
    class = first_non_missing(class),
    subclass = first_non_missing(subclass),
    flow = first_non_missing(flow),
    somaNeuromere = first_non_missing(somaNeuromere),
    nerve = first_non_missing(nerve),
    is_effector = any(is_effector),
    .groups = "drop"
  ) |>
  arrange(unit)

stopifnot(
  !anyDuplicated(unit_meta$unit),
  all(unit_meta$n_neurons > 0),
  all(body_to_unit$unit %in% unit_meta$unit)
)

effector_membership <- ann |>
  filter(is_effector) |>
  count(
    unit,
    effector_group_fine,
    effector_group_coarse,
    effector_group_superclass,
    name = "n_neurons"
  )

stopifnot(
  nrow(effector_membership) > 0L,
  all(effector_membership$n_neurons > 0),
  all(effector_membership$unit %in% unit_meta$unit),
  !anyNA(effector_membership$effector_group_fine),
  !anyNA(effector_membership$effector_group_coarse),
  !anyNA(effector_membership$effector_group_superclass)
)

write_parquet(body_to_unit, "data/derived/body_to_unit.parquet")
write_parquet(unit_meta, "data/derived/unit_meta.parquet")
write_parquet(effector_membership, "data/derived/effector_membership.parquet")

# The raw edge table stays Arrow-backed. DuckDB performs the neuron->unit join,
# applies the neuron-pair synapse threshold BEFORE aggregation, and writes the
# type-level graph directly to Parquet.
edges_arrow <- read_feather(
  edge_path,
  col_select = c("body_pre", "body_post", "weight"),
  as_data_frame = FALSE
)

con <- dbConnect(duckdb())
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)

duckdb_register_arrow(con, "raw_edges", edges_arrow)
dbWriteTable(con, "body_to_unit", body_to_unit, overwrite = TRUE)

out_path <- normalizePath("data/derived", mustWork = TRUE) |>
  file.path("type_edges.parquet") |>
  normalizePath(mustWork = FALSE)

unlink(out_path)

sql <- sprintf(
  "COPY (
     SELECT
       pre_map.unit  AS pre,
       post_map.unit AS post,
       SUM(e.weight)::DOUBLE AS count
     FROM raw_edges e
     INNER JOIN body_to_unit pre_map  ON e.body_pre  = pre_map.bodyId
     INNER JOIN body_to_unit post_map ON e.body_post = post_map.bodyId
     WHERE e.weight >= %d
     GROUP BY pre_map.unit, post_map.unit
   ) TO '%s' (FORMAT PARQUET, COMPRESSION SNAPPY)",
  PRIMARY_MIN_SYNAPSES,
  gsub("'", "''", out_path)
)

dbExecute(con, sql)

type_edges <- read_parquet(out_path)
stopifnot(
  nrow(type_edges) > 0L,
  all(type_edges$count > 0),
  all(type_edges$pre %in% unit_meta$unit),
  all(type_edges$post %in% unit_meta$unit),
  !anyDuplicated(paste(type_edges$pre, type_edges$post, sep = "\r"))
)

prepare_qc <- tibble(
  quantity = c(
    "n_traced_typed_neurons",
    "n_units",
    "n_type_edges",
    "min_synapses_per_neuron_pair",
    "n_effector_units",
    "n_effector_groups_fine",
    "n_effector_groups_coarse",
    "n_effector_groups_superclass"
  ),
  value = c(
    nrow(ann),
    nrow(unit_meta),
    nrow(type_edges),
    PRIMARY_MIN_SYNAPSES,
    n_distinct(effector_membership$unit),
    n_distinct(effector_membership$effector_group_fine),
    n_distinct(effector_membership$effector_group_coarse),
    n_distinct(effector_membership$effector_group_superclass)
  )
)

write_tsv(prepare_qc, "results/prepare_qc.tsv")

message("typed units: ", nrow(unit_meta))
message("type-level edges: ", nrow(type_edges))
message(
  "effector groups (fine/coarse/superclass): ",
  paste(prepare_qc$value[6:8], collapse = "/")
)
