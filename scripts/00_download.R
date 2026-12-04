source("./scripts/_renv.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})

options(timeout = 3600)

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)

base_url <- paste0(
  "https://storage.googleapis.com/flyem-male-cns/v1.0/",
  "connectome-data/flat-connectome/"
)

files <- tribble(
  ~file,
  "body-annotations-male-cns-v1.0-minconf-0.5.feather",
  "connectome-weights-male-cns-v1.0-minconf-0.5.feather"
) |>
  mutate(
    url = paste0(base_url, file),
    path = file.path("data/raw", file)
  )

download_one <- function(url, path) {
  if (file.exists(path) && file.info(path)$size > 0) {
    message("exists: ", path)
    return(invisible(path))
  }

  tmp <- paste0(path, ".part")
  unlink(tmp)
  on.exit(unlink(tmp), add = TRUE)

  message("downloading: ", basename(path))
  status <- download.file(url, tmp, mode = "wb", quiet = FALSE)

  if (status != 0 || !file.exists(tmp) || file.info(tmp)$size <= 0) {
    stop("download failed: ", url)
  }

  if (!file.rename(tmp, path)) {
    stop("could not atomically move completed download to: ", path)
  }

  invisible(path)
}

pwalk(files[c("url", "path")], download_one)

stopifnot(
  all(file.exists(files$path)),
  all(file.info(files$path)$size > 0)
)

message("raw data ready")
