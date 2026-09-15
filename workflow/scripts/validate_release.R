suppressPackageStartupMessages({
  library(MultiAssayExperiment)
  library(S4Vectors)
})

stopf <- function(message, ...) {
  stop(sprintf(message, ...), call. = FALSE)
}

assert_equal <- function(observed, expected, label) {
  if (!identical(observed, expected)) {
    stopf(
      "%s mismatch: observed %s; expected %s",
      label,
      paste(observed, collapse = ", "),
      paste(expected, collapse = ", ")
    )
  }
}

if (!exists("snakemake")) {
  stopf("validate_release.R must be run through Snakemake")
}

mae <- readRDS(snakemake@input[["mae_rds"]])
output_path <- snakemake@output[["validation"]]
params <- snakemake@params
object_metadata <- S4Vectors::metadata(mae)
coldata <- as.data.frame(MultiAssayExperiment::colData(mae))

assert_equal(
  names(MultiAssayExperiment::experiments(mae)),
  "ADC.Embeddings",
  "experiment names"
)
assert_equal(object_metadata$Pipeline$ID, params[["dataset_id"]], "dataset ID")
assert_equal(
  object_metadata$Pipeline$Version,
  params[["dataset_version"]],
  "dataset version"
)
assert_equal(
  nrow(coldata),
  as.integer(params[["expected_adc_count"]]),
  "ADC count"
)
if (any(is.na(row.names(coldata))) || anyDuplicated(row.names(coldata)) > 0L) {
  stopf("colData row names must be unique and non-missing")
}
if (!identical(row.names(coldata), as.character(coldata$ADCdb.ADC.ID))) {
  stopf("colData row names must equal ADCdb.ADC.ID")
}

expected_phases <- c(
  "Investigative",
  "Clinical candidate",
  "Investigational New Drug",
  "Phase 1",
  "Phase 1/2",
  "Phase 2",
  "Phase 2/3",
  "Phase 3",
  "New Drug Application",
  "Approved"
)
assert_equal(levels(coldata$ADCdb.ADC.Phase), expected_phases, "phase levels")

if (any(grepl("&#", coldata$ADCdb.ADC.DAR, fixed = TRUE), na.rm = TRUE)) {
  stopf("ADCdb.ADC.DAR contains undecoded HTML numeric entities")
}
if (
  any(
    coldata$ADCdb.ADC.DAR.Lower > coldata$ADCdb.ADC.DAR.Upper,
    na.rm = TRUE
  )
) {
  stopf("Parsed DAR lower bounds must not exceed upper bounds")
}

table_expectations <- c(
  Antibody.Metadata = as.integer(params[["expected_antibody_count"]]),
  Payload.Metadata = as.integer(params[["expected_payload_count"]]),
  Linker.Metadata = as.integer(params[["expected_linker_count"]]),
  Antigen.Metadata = as.integer(params[["expected_antigen_count"]]),
  Target.Metadata = as.integer(params[["expected_target_count"]]),
  ADC.Indications = as.integer(params[["expected_indication_count"]])
)
for (table_name in names(table_expectations)) {
  table_value <- object_metadata[[table_name]]
  if (is.null(table_value)) {
    stopf("Missing object metadata table: %s", table_name)
  }
  assert_equal(nrow(table_value), table_expectations[[table_name]], table_name)
}

for (component in c("Antibody", "Payload", "Linker", "Antigen", "Target")) {
  key <- paste0("ADCdb.", component, ".ID")
  referenced <- unique(as.character(coldata[[key]]))
  referenced <- referenced[!is.na(referenced)]
  available <- as.character(object_metadata[[paste0(component, ".Metadata")]][[
    key
  ]])
  if (length(setdiff(referenced, available)) > 0L) {
    stopf("%s metadata has unresolved colData foreign keys", component)
  }
}

indication_ids <- as.character(object_metadata$ADC.Indications$ADCdb.ADC.ID)
if (
  any(is.na(indication_ids)) ||
    length(setdiff(indication_ids, row.names(coldata))) > 0L
) {
  stopf("ADC.Indications has invalid ADCdb.ADC.ID foreign keys")
}

experiment <- MultiAssayExperiment::experiments(mae)[["ADC.Embeddings"]]
sample_map <- as.data.frame(MultiAssayExperiment::sampleMap(mae))
if (!identical(colnames(experiment), as.character(sample_map$colname))) {
  stopf("ADC embedding columns and sampleMap colname values disagree")
}
stopifnot(validObject(mae))

validation <- data.frame(
  Check = c(
    "valid_object",
    "dataset_identity",
    "adc_count",
    "phase_vocabulary",
    "metadata_counts",
    "foreign_keys",
    "sample_map"
  ),
  Status = "PASS",
  stringsAsFactors = FALSE
)
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
utils::write.table(
  validation,
  output_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
