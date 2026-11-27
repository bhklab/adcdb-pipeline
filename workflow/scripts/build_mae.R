suppressPackageStartupMessages({
  library(jsonlite)
  library(MultiAssayExperiment)
  library(S4Vectors)
  library(SummarizedExperiment)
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

  missing_components <- setdiff(
    adc_component_ids[!is.na(adc_component_ids)],
    component_ids
  )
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

build_embedding_experiment <- function(
  joint_embeddings,
  embeddings_config
) {
  id_column <- "ADCdb.ADC.ID"
  if (!(id_column %in% names(joint_embeddings))) {
    stopf("Joint embeddings are missing %s", id_column)
  }

  adc_ids <- as.character(joint_embeddings[[id_column]])
  if (any(is.na(adc_ids)) || anyDuplicated(adc_ids) > 0L) {
    stopf("Joint embedding ADC IDs must be unique and non-missing")
  }

  feature_names <- setdiff(names(joint_embeddings), id_column)
  if (length(feature_names) == 0L) {
    stopf("Joint embeddings contain no embedding features")
  }
  valid_feature_names <- grepl(
    "^(Antibody|Payload)\\.Emb-[0-9]+$",
    feature_names
  )
  if (!all(valid_feature_names)) {
    stopf(
      "Unexpected joint embedding feature names: %s",
      paste(feature_names[!valid_feature_names], collapse = ", ")
    )
  }

  numeric_embeddings <- lapply(
    joint_embeddings[feature_names],
    function(values) suppressWarnings(as.numeric(values))
  )
  invalid_numeric <- vapply(
    seq_along(numeric_embeddings),
    function(index) {
      values <- numeric_embeddings[[index]]
      any(is.na(values)) || any(!is.finite(values))
    },
    logical(1L)
  )
  if (any(invalid_numeric)) {
    stopf(
      "Embedding features contain missing or non-finite values: %s",
      paste(feature_names[invalid_numeric], collapse = ", ")
    )
  }

  embedding_matrix <- t(as.matrix(as.data.frame(numeric_embeddings)))
  row.names(embedding_matrix) <- feature_names
  colnames(embedding_matrix) <- adc_ids
  storage.mode(embedding_matrix) <- "double"

  component <- sub("\\.Emb-[0-9]+$", "", feature_names)
  dimension <- as.integer(sub("^.+\\.Emb-", "", feature_names))
  model <- ifelse(
    component == "Antibody",
    embeddings_config$antibody_model,
    embeddings_config$small_molecule_model
  )
  readout <- ifelse(
    component == "Antibody",
    embeddings_config$antibody_readout,
    embeddings_config$small_molecule_readout
  )
  embedding_rowdata <- S4Vectors::DataFrame(
    Component = component,
    Dimension = dimension,
    Model = model,
    Readout = readout,
    row.names = feature_names
  )

  SummarizedExperiment::SummarizedExperiment(
    assays = list(embeddings = embedding_matrix),
    rowData = embedding_rowdata
  )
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
  `Investigational New Drug` = 2L,
  `Phase 1` = 3L,
  `Phase 1/2` = 4L,
  `Phase 2` = 5L,
  `Phase 2/3` = 6L,
  `Phase 3` = 7L,
  `New Drug Application` = 8L,
  Approved = 9L
)

apply_coldata_types <- function(coldata) {
  factor_columns <- c(
    "ADCdb.ADC.Phase",
    "ADCdb.ADC.Combination.Type",
    "ADCdb.ADC.Conjugate.Type"
  )
  logical_columns <- c("ADCdb.ADC.Terminated", "ADCdb.ADC.FDA.Approved")
  integer_columns <- c("ADCdb.ADC.Development.Status.Rank")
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
  antigen_metadata_path <- snakemake@input[["antigen_metadata"]]
  target_metadata_path <- snakemake@input[["target_metadata"]]
  adc_indications_path <- snakemake@input[["adc_indications"]]
  substance_metadata_path <- snakemake@input[["substance_metadata"]]
  substance_mechanisms_path <- snakemake@input[["substance_mechanisms"]]
  joint_embeddings_path <- snakemake@input[["joint_embeddings"]]
  embedding_coverage_path <- snakemake@input[["embedding_coverage"]]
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
  antigen_metadata_path <- "data/procdata/metadata/antigen_metadata.tsv"
  target_metadata_path <- "data/procdata/metadata/target_metadata.tsv"
  adc_indications_path <- "data/procdata/metadata/adc_indications.tsv"
  substance_metadata_path <- "data/procdata/metadata/substance_metadata.tsv"
  substance_mechanisms_path <- "data/procdata/metadata/substance_mechanisms.tsv"
  joint_embeddings_path <- "data/procdata/embeddings/joint_embeddings.tsv"
  embedding_coverage_path <-
    "data/procdata/embeddings/embedding_coverage.tsv"
  fetch_metadata_path <- "data/rawdata/adcdb_fetch_metadata.json"
  config_path <- "config/pipeline.yaml"
  output_path <- "data/results/HDD_v3.2_ADCdb_MultiAssayExperiment.rds"
  dataset_id <- "HDD_v3.2_ADCdb"
  dataset_version <- "3.2.0"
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
antigen_metadata <- read_tsv(antigen_metadata_path)
target_metadata <- read_tsv(target_metadata_path)
adc_indications <- read_tsv(adc_indications_path)
substance_metadata <- read_tsv(substance_metadata_path)
substance_mechanisms <- read_tsv(substance_mechanisms_path)
joint_embeddings <- read_tsv(joint_embeddings_path)
embedding_coverage <- read_tsv(embedding_coverage_path)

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
for (column in names(antigen_metadata)) {
  antigen_metadata[[column]] <- as.character(antigen_metadata[[column]])
}
for (column in names(target_metadata)) {
  target_metadata[[column]] <- as.character(target_metadata[[column]])
}
for (column in names(adc_indications)) {
  adc_indications[[column]] <- as.character(adc_indications[[column]])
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
validate_component_metadata(coldata, antigen_metadata, "Antigen")
validate_component_metadata(coldata, target_metadata, "Target")
validate_adc_metadata(coldata, substance_metadata, "Substance.Metadata")
if (!("ADCdb.ADC.ID" %in% names(adc_indications))) {
  stopf("ADC.Indications is missing ADCdb.ADC.ID")
}
if (any(is.na(adc_indications$ADCdb.ADC.ID))) {
  stopf("ADC.Indications contains missing ADCdb.ADC.ID values")
}
if (length(setdiff(adc_indications$ADCdb.ADC.ID, row.names(coldata))) > 0L) {
  stopf("ADC.Indications contains ADC IDs absent from colData")
}

if (
  !identical(
    as.character(embedding_coverage$ADCdb.ADC.ID),
    row.names(coldata)
  )
) {
  stopf("Embedding coverage ADC IDs must match colData in the same order")
}
embedded_adc_ids <- as.character(joint_embeddings$ADCdb.ADC.ID)
unknown_embedded_adc_ids <- setdiff(embedded_adc_ids, row.names(coldata))
if (length(unknown_embedded_adc_ids) > 0L) {
  stopf(
    "Joint embeddings contain ADC IDs absent from colData: %s",
    paste(unknown_embedded_adc_ids, collapse = ", ")
  )
}
coverage_available <- to_logical(
  embedding_coverage$Embedding.Available,
  "Embedding.Available"
)
if (
  !setequal(
    embedded_adc_ids,
    embedding_coverage$ADCdb.ADC.ID[coverage_available]
  )
) {
  stopf("Joint embedding IDs disagree with embedding coverage")
}

embedding_experiment <- build_embedding_experiment(
  joint_embeddings,
  config$embeddings
)
mae_coldata <- S4Vectors::DataFrame(coldata, row.names = row.names(coldata))
embedding_sample_map <- S4Vectors::DataFrame(
  assay = factor(
    rep("ADC.Embeddings", length(embedded_adc_ids)),
    levels = "ADC.Embeddings"
  ),
  primary = embedded_adc_ids,
  colname = embedded_adc_ids
)

mae <- MultiAssayExperiment::MultiAssayExperiment(
  experiments = list(ADC.Embeddings = embedding_experiment),
  colData = mae_coldata,
  sampleMap = embedding_sample_map
)

# The constructor drops colData rows without embeddings. Preserve all ADCdb
# records while sampleMap identifies the subset represented in the assay.
methods::slot(mae, "colData") <- mae_coldata

S4Vectors::metadata(mae) <- list(
  Pipeline = list(
    ID = dataset_id,
    Version = dataset_version,
    Config = config,
    Source.API = config$annotationdb$base_url,
    Source.Fetched.At = fetch_metadata$fetched_at,
    Source.ADC.Count = fetch_metadata$adc_count,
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
  Antigen.Metadata = S4Vectors::DataFrame(
    antigen_metadata,
    row.names = antigen_metadata$ADCdb.Antigen.ID
  ),
  Target.Metadata = S4Vectors::DataFrame(
    target_metadata,
    row.names = target_metadata$ADCdb.Target.ID
  ),
  ADC.Indications = S4Vectors::DataFrame(adc_indications),
  Substance.Metadata = S4Vectors::DataFrame(
    substance_metadata,
    row.names = substance_metadata$ADCdb.ADC.ID
  ),
  Substance.Mechanisms = S4Vectors::DataFrame(substance_mechanisms)
)

if (
  !identical(
    names(MultiAssayExperiment::experiments(mae)),
    "ADC.Embeddings"
  )
) {
  stopf("ADCdb MAE must contain exactly the ADC.Embeddings experiment")
}
if (
  !identical(
    as.character(MultiAssayExperiment::sampleMap(mae)$primary),
    embedded_adc_ids
  )
) {
  stopf("MAE sampleMap primary IDs do not match joint embedding ADC IDs")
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
