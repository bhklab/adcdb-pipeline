suppressPackageStartupMessages({
  library(jsonlite)
  library(MultiAssayExperiment)
  library(S4Vectors)
  library(yaml)
})

stopf <- function(message, ...) {
  stop(sprintf(message, ...), call. = FALSE)
}

read_tsv <- function(path) {
  utils::read.delim(
    path,
    sep = "\t",
    quote = "\"",
    comment.char = "",
    na.strings = c("", "NA"),
    colClasses = "character",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

validate_component_metadata <- function(
  coldata,
  component_metadata,
  component
) {
  key_column <- paste0("ADCdb.", component, ".ID")
  if (!(key_column %in% names(coldata))) {
    stopf("colData is missing %s", key_column)
  }
  if (!(key_column %in% names(component_metadata))) {
    stopf("%s metadata is missing %s", component, key_column)
  }

  component_ids <- as.character(component_metadata[[key_column]])
  adc_component_ids <- as.character(coldata[[key_column]])

  if (any(is.na(component_ids)) || anyDuplicated(component_ids) > 0L) {
    stopf("%s metadata IDs must be unique and non-missing", component)
  }
  if (any(is.na(adc_component_ids))) {
    stopf("colData contains missing %s values", key_column)
  }

  missing_components <- setdiff(adc_component_ids, component_ids)
  if (length(missing_components) > 0L) {
    stopf(
      "%s metadata is missing IDs referenced by colData: %s",
      component,
      paste(missing_components, collapse = ", ")
    )
  }

  invisible(TRUE)
}

validate_adc_metadata <- function(coldata, metadata_table, table_name) {
  if (!("ADCdb.ADC.ID" %in% names(metadata_table))) {
    stopf("%s is missing ADCdb.ADC.ID", table_name)
  }
  metadata_ids <- as.character(metadata_table$ADCdb.ADC.ID)
  if (any(is.na(metadata_ids)) || anyDuplicated(metadata_ids) > 0L) {
    stopf("%s ADCdb.ADC.ID values must be unique and non-missing", table_name)
  }
  unknown_ids <- setdiff(metadata_ids, row.names(coldata))
  if (length(unknown_ids) > 0L) {
    stopf(
      "%s contains IDs absent from colData: %s",
      table_name,
      paste(unknown_ids, collapse = ", ")
    )
  }

  invisible(TRUE)
}

to_logical <- function(values, field) {
  if (is.logical(values)) {
    return(values)
  }
  values <- as.character(values)
  lowered <- tolower(trimws(values))
  out <- rep(NA, length(values))
  out[lowered %in% c("true", "t", "1", "yes")] <- TRUE
  out[lowered %in% c("false", "f", "0", "no")] <- FALSE
  unknown <- sort(unique(values[!is.na(values) & is.na(out)]))
  if (length(unknown) > 0L) {
    stopf(
      "Cannot coerce %s to logical: %s",
      field,
      paste(unknown, collapse = ", ")
    )
  }
  out
}

factor_from_values <- function(
  values,
  levels = NULL,
  ordered = FALSE,
  field = "factor"
) {
  values <- as.character(values)
  if (is.null(levels)) {
    levels <- sort(unique(values[!is.na(values) & nzchar(trimws(values))]))
  } else {
    unknown <- sort(unique(values[!is.na(values) & !(values %in% levels)]))
    if (length(unknown) > 0L) {
      stopf(
        "Unknown %s values: %s",
        field,
        paste(unknown, collapse = ", ")
      )
    }
  }
  factor(values, levels = levels, ordered = ordered)
}

status_rank_map <- c(
  Investigative = 0L,
  `Clinical candidate` = 1L,
  `Phase 1` = 2L,
  `Phase 2` = 3L,
  `Phase 3` = 4L,
  Approved = 5L
)

apply_coldata_types <- function(coldata) {
  factor_columns <- c(
    "ADCdb.ADC.Phase",
    "ADCdb.ADC.Combination.Type",
    "ADCdb.ADC.Conjugate.Type"
  )
  logical_columns <- c("ADCdb.ADC.Terminated", "ADCdb.ADC.FDA.Approved")
  integer_columns <- c("ADCdb.ADC.Phase.Rank")
  numeric_columns <- c("ADCdb.ADC.DAR.Lower", "ADCdb.ADC.DAR.Upper")
  typed_columns <- c(
    factor_columns,
    logical_columns,
    integer_columns,
    numeric_columns
  )

  for (column in setdiff(names(coldata), typed_columns)) {
    coldata[[column]] <- as.character(coldata[[column]])
  }

  if ("ADCdb.ADC.Phase" %in% names(coldata)) {
    coldata$ADCdb.ADC.Phase <- factor_from_values(
      coldata$ADCdb.ADC.Phase,
      levels = names(status_rank_map),
      ordered = TRUE,
      field = "ADCdb.ADC.Phase"
    )
  }
  if ("ADCdb.ADC.Combination.Type" %in% names(coldata)) {
    coldata$ADCdb.ADC.Combination.Type <- factor_from_values(
      coldata$ADCdb.ADC.Combination.Type
    )
  }
  if ("ADCdb.ADC.Conjugate.Type" %in% names(coldata)) {
    coldata$ADCdb.ADC.Conjugate.Type <- factor_from_values(
      coldata$ADCdb.ADC.Conjugate.Type
    )
  }
  for (column in intersect(logical_columns, names(coldata))) {
    coldata[[column]] <- to_logical(coldata[[column]], column)
  }
  for (column in intersect(integer_columns, names(coldata))) {
    coldata[[column]] <- as.integer(coldata[[column]])
  }
  for (column in intersect(numeric_columns, names(coldata))) {
    coldata[[column]] <- as.numeric(coldata[[column]])
  }

  coldata
}

apply_substance_metadata_types <- function(substance_metadata) {
  for (column in names(substance_metadata)) {
    substance_metadata[[column]] <- as.character(substance_metadata[[column]])
  }
  for (column in c(
    "ADCdb.Substance.Data.Available",
    "ADCdb.Substance.Toxicity.Available"
  )) {
    if (column %in% names(substance_metadata)) {
      substance_metadata[[column]] <- to_logical(
        substance_metadata[[column]],
        column
      )
    }
  }
  if ("ADCdb.Substance.Mechanism.Count" %in% names(substance_metadata)) {
    substance_metadata$ADCdb.Substance.Mechanism.Count <- as.integer(
      substance_metadata$ADCdb.Substance.Mechanism.Count
    )
  }
  substance_metadata
}

apply_substance_mechanism_types <- function(substance_mechanisms) {
  for (column in names(substance_mechanisms)) {
    substance_mechanisms[[column]] <- as.character(substance_mechanisms[[
      column
    ]])
  }
  if ("ADCdb.Substance.Mechanism.Index" %in% names(substance_mechanisms)) {
    substance_mechanisms$ADCdb.Substance.Mechanism.Index <- as.integer(
      substance_mechanisms$ADCdb.Substance.Mechanism.Index
    )
  }
  substance_mechanisms
}

if (exists("snakemake")) {
  coldata_path <- snakemake@input[["coldata"]]
  antibody_metadata_path <- snakemake@input[["antibody_metadata"]]
  payload_metadata_path <- snakemake@input[["payload_metadata"]]
  linker_metadata_path <- snakemake@input[["linker_metadata"]]
  substance_metadata_path <- snakemake@input[["substance_metadata"]]
  substance_mechanisms_path <- snakemake@input[["substance_mechanisms"]]
  fetch_metadata_path <- snakemake@input[["fetch_metadata"]]
  config_path <- snakemake@input[["configfile"]]
  output_path <- snakemake@output[["mae_rds"]]
  dataset_id <- snakemake@params[["dataset_id"]]
  dataset_version <- snakemake@params[["dataset_version"]]
  raw_json_path <- snakemake@params[["raw_json"]]
} else {
  coldata_path <- "data/procdata/metadata/colData_raw.tsv"
  antibody_metadata_path <- "data/procdata/metadata/antibody_metadata.tsv"
  payload_metadata_path <- "data/procdata/metadata/payload_metadata.tsv"
  linker_metadata_path <- "data/procdata/metadata/linker_metadata.tsv"
  substance_metadata_path <- "data/procdata/metadata/substance_metadata.tsv"
  substance_mechanisms_path <- "data/procdata/metadata/substance_mechanisms.tsv"
  fetch_metadata_path <- "data/rawdata/adcdb_fetch_metadata.json"
  config_path <- "config/pipeline.yaml"
  output_path <- "data/results/HDD_v2.1_ADCdb_MultiAssayExperiment.rds"
  dataset_id <- "HDD_v2.1_ADCdb"
  dataset_version <- "v1.0.0"
  raw_json_path <- "data/rawdata/adcdb_results.json"
}

config <- yaml::read_yaml(config_path, eval.expr = FALSE)

coldata <- read_tsv(coldata_path)
if (!("ADCdb.ADC.ID" %in% names(coldata))) {
  stopf("colData is missing ADCdb.ADC.ID")
}
if (
  any(is.na(coldata$ADCdb.ADC.ID)) ||
    anyDuplicated(coldata$ADCdb.ADC.ID) > 0L
) {
  stopf("ADCdb.ADC.ID must be unique and non-missing")
}
row.names(coldata) <- coldata$ADCdb.ADC.ID

antibody_metadata <- read_tsv(antibody_metadata_path)
payload_metadata <- read_tsv(payload_metadata_path)
linker_metadata <- read_tsv(linker_metadata_path)
substance_metadata <- read_tsv(substance_metadata_path)
substance_mechanisms <- read_tsv(substance_mechanisms_path)

coldata <- apply_coldata_types(coldata)
for (column in names(antibody_metadata)) {
  antibody_metadata[[column]] <- as.character(antibody_metadata[[column]])
}
for (column in names(payload_metadata)) {
  payload_metadata[[column]] <- as.character(payload_metadata[[column]])
}
for (column in names(linker_metadata)) {
  linker_metadata[[column]] <- as.character(linker_metadata[[column]])
}
substance_metadata <- apply_substance_metadata_types(substance_metadata)
substance_mechanisms <- apply_substance_mechanism_types(substance_mechanisms)

fetch_metadata <- if (file.exists(fetch_metadata_path)) {
  jsonlite::fromJSON(fetch_metadata_path, simplifyVector = FALSE)
} else {
  list()
}
raw_json_sha256 <- if (file.exists(raw_json_path)) {
  unname(tools::sha256sum(raw_json_path))
} else {
  NA_character_
}

validate_component_metadata(coldata, antibody_metadata, "Antibody")
validate_component_metadata(coldata, payload_metadata, "Payload")
validate_component_metadata(coldata, linker_metadata, "Linker")
validate_adc_metadata(coldata, substance_metadata, "Substance.Metadata")

mae <- MultiAssayExperiment::MultiAssayExperiment()
mae_coldata <- S4Vectors::DataFrame(coldata, row.names = row.names(coldata))

# The MAE constructor drops colData rows that are not represented in sampleMap.
# ADCdb is metadata-only, so keep a valid empty-experiment MAE and preserve colData.
methods::slot(mae, "colData") <- mae_coldata

S4Vectors::metadata(mae) <- list(
  Pipeline = list(
    ID = dataset_id,
    Version = dataset_version,
    Config = config,
    Fetch.Metadata = fetch_metadata,
    Raw.JSON = raw_json_path,
    Raw.JSON.SHA256 = raw_json_sha256
  ),
  Antibody.Metadata = S4Vectors::DataFrame(
    antibody_metadata,
    row.names = antibody_metadata$ADCdb.Antibody.ID
  ),
  Payload.Metadata = S4Vectors::DataFrame(
    payload_metadata,
    row.names = payload_metadata$ADCdb.Payload.ID
  ),
  Linker.Metadata = S4Vectors::DataFrame(
    linker_metadata,
    row.names = linker_metadata$ADCdb.Linker.ID
  ),
  Substance.Metadata = S4Vectors::DataFrame(
    substance_metadata,
    row.names = substance_metadata$ADCdb.ADC.ID
  ),
  Substance.Mechanisms = S4Vectors::DataFrame(substance_mechanisms)
)

if (length(MultiAssayExperiment::experiments(mae)) != 0L) {
  stopf("ADCdb MAE should not contain assay experiments")
}
if (nrow(MultiAssayExperiment::sampleMap(mae)) != 0L) {
  stopf("ADCdb metadata-only MAE should have an empty sampleMap")
}
if (
  !identical(row.names(MultiAssayExperiment::colData(mae)), row.names(coldata))
) {
  stopf("MAE colData row names do not match ADCdb.ADC.ID values")
}

stopifnot(validObject(mae))

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(mae, output_path)
print(mae)
