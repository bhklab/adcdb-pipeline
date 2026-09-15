suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
})

stopf <- function(message, ...) {
  stop(sprintf(message, ...), call. = FALSE)
}

write_json <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(
    pattern = paste0(basename(path), "."),
    tmpdir = dirname(path)
  )
  on.exit(unlink(temporary_path), add = TRUE)
  jsonlite::write_json(
    value,
    path = temporary_path,
    auto_unbox = TRUE,
    null = "null",
    pretty = TRUE
  )
  if (file.exists(path)) {
    unlink(path)
  }
  if (!file.rename(temporary_path, path)) {
    stopf("Could not atomically publish JSON output: %s", path)
  }
}

fetch_json <- function(url, attempts = 4L) {
  errors <- character()
  for (attempt in seq_len(attempts)) {
    result <- tryCatch(
      jsonlite::fromJSON(url, simplifyVector = FALSE),
      error = identity
    )
    if (!inherits(result, "error")) {
      return(result)
    }
    errors <- c(errors, conditionMessage(result))
    if (attempt < attempts) {
      Sys.sleep(2^(attempt - 1L))
    }
  }
  stopf(
    "Failed to fetch %s after %d attempts: %s",
    url,
    attempts,
    paste(unique(errors), collapse = " | ")
  )
}

query_many_url <- function(base_url, adc_ids) {
  query <- paste0(
    "adc=",
    vapply(adc_ids, utils::URLencode, character(1L), reserved = TRUE),
    collapse = "&"
  )
  paste0(base_url, "/adc/many?", query, "&indication=true")
}

expect_count <- function(value, expected, label) {
  if (is.null(expected) || is.na(expected)) {
    return(invisible(NULL))
  }
  expected <- as.integer(expected)
  if (!identical(as.integer(value), expected)) {
    stopf("%s count mismatch: observed %d, expected %d", label, value, expected)
  }
  invisible(NULL)
}

if (exists("snakemake")) {
  annotationdb_api <- snakemake@params[["annotationdb_api"]]
  batch_size <- as.integer(snakemake@params[["batch_size"]])
  expected_adc_count <- snakemake@params[["expected_adc_count"]]
  all_json_path <- snakemake@output[["all_json"]]
  raw_json_path <- snakemake@output[["raw_json"]]
  fetch_metadata_path <- snakemake@output[["fetch_metadata"]]
} else {
  config <- yaml::read_yaml("config/pipeline.yaml", eval.expr = FALSE)
  annotationdb_api <- config$annotationdb$base_url
  batch_size <- 50L
  expected_adc_count <- config$dataset$expected_adc_count
  all_json_path <- "data/rawdata/adcdb_all.json"
  raw_json_path <- "data/rawdata/adcdb_results.json"
  fetch_metadata_path <- "data/rawdata/adcdb_fetch_metadata.json"
}

annotationdb_api <- sub("/+$", "", annotationdb_api)
if (!nzchar(annotationdb_api)) {
  stopf("annotationdb_api must be non-empty")
}
if (is.na(batch_size) || batch_size < 1L) {
  stopf("adc_many_batch_size must be a positive integer")
}

all_url <- paste0(annotationdb_api, "/adc/all")
adc_index <- fetch_json(all_url)
if (!is.list(adc_index) || !length(adc_index)) {
  stopf("/adc/all returned an empty or invalid response")
}

adc_ids <- vapply(
  adc_index,
  function(row) {
    value <- row[["adc_id"]]
    if (is.null(value) || !nzchar(as.character(value))) {
      return(NA_character_)
    }
    as.character(value)
  },
  character(1L)
)
usable_index <- !is.na(adc_ids)
excluded_adc_index <- adc_index[!usable_index]
adc_ids <- adc_ids[usable_index]
if (anyDuplicated(adc_ids) > 0L) {
  stopf("/adc/all must return unique non-missing adc_id values")
}
expect_count(length(adc_ids), expected_adc_count, "ADC index")

adc_records <- list()
batch_urls <- character()
for (start in seq(1L, length(adc_ids), by = batch_size)) {
  end <- min(start + batch_size - 1L, length(adc_ids))
  batch_ids <- adc_ids[start:end]
  batch_url <- query_many_url(annotationdb_api, batch_ids)
  batch_urls <- c(batch_urls, batch_url)
  batch_records <- fetch_json(batch_url)
  if (!is.list(batch_records)) {
    stopf(
      "/adc/many returned a non-list response for batch starting at %d",
      start
    )
  }
  adc_records <- c(adc_records, batch_records)
}

record_ids <- vapply(
  adc_records,
  function(row) {
    value <- row[["adc_id"]]
    if (is.null(value) || !nzchar(as.character(value))) {
      return(NA_character_)
    }
    as.character(value)
  },
  character(1L)
)
if (any(is.na(record_ids)) || anyDuplicated(record_ids) > 0L) {
  stopf("/adc/many returned duplicate or missing adc_id values")
}
missing_ids <- setdiff(adc_ids, record_ids)
extra_ids <- setdiff(record_ids, adc_ids)
if (length(missing_ids) > 0L || length(extra_ids) > 0L) {
  stopf(
    "/adc/many IDs do not match /adc/all. Missing: %d; extra: %d",
    length(missing_ids),
    length(extra_ids)
  )
}

adc_records <- adc_records[match(adc_ids, record_ids)]

fetch_metadata <- list(
  annotationdb_api = annotationdb_api,
  adc_all_url = all_url,
  adc_many_endpoint = paste0(annotationdb_api, "/adc/many"),
  adc_many_indication = TRUE,
  adc_many_batch_size = batch_size,
  adc_count = length(adc_records),
  adc_index_count = length(adc_index),
  excluded_adc_index_count = length(excluded_adc_index),
  excluded_adc_index_records = excluded_adc_index,
  fetched_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS%z"),
  all_json = all_json_path,
  raw_json = raw_json_path,
  batch_count = length(batch_urls),
  batch_urls = batch_urls,
  source_schema = sort(unique(unlist(lapply(adc_records, names))))
)

write_json(adc_index, all_json_path)
write_json(adc_records, raw_json_path)
fetch_metadata$all_json_sha256 <- unname(tools::sha256sum(all_json_path))
fetch_metadata$raw_json_sha256 <- unname(tools::sha256sum(raw_json_path))
write_json(fetch_metadata, fetch_metadata_path)
