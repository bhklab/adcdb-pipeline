suppressPackageStartupMessages({
  library(MultiAssayExperiment)
})

write_tsv <- function(frame, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(
    frame,
    file = path,
    sep = "\t",
    quote = TRUE,
    qmethod = "double",
    row.names = FALSE,
    col.names = TRUE,
    na = "NA"
  )
}

as_plain_df <- function(value) {
  frame <- as.data.frame(value)
  value_names <- names(value)
  if (length(value_names) == ncol(frame)) {
    names(frame) <- value_names
  }
  row.names(frame) <- NULL
  frame
}

if (exists("snakemake")) {
  mae_path <- snakemake@input[["mae_rds"]]
  out_dir <- snakemake@output[["outdir"]]
} else {
  mae_path <- "data/results/HDD_v2.1_ADCdb_MultiAssayExperiment.rds"
  out_dir <- "data/results/HDD_v2.1_ADCdb_tables"
}

if (dir.exists(out_dir)) {
  unlink(out_dir, recursive = TRUE)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

metadata_dir <- file.path(out_dir, "metadata")
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

mae <- readRDS(mae_path)
if (length(MultiAssayExperiment::experiments(mae)) != 0L) {
  stop(
    "ADCdb export expects a metadata-only MAE with no experiments",
    call. = FALSE
  )
}

mae_metadata <- S4Vectors::metadata(mae)

coldata <- as_plain_df(MultiAssayExperiment::colData(mae))
write_tsv(coldata, file.path(out_dir, "colData.tsv"))

metadata_exports <- list(
  antibody_metadata = mae_metadata$Antibody.Metadata,
  payload_metadata = mae_metadata$Payload.Metadata,
  linker_metadata = mae_metadata$Linker.Metadata,
  substance_metadata = mae_metadata$Substance.Metadata,
  substance_mechanisms = mae_metadata$Substance.Mechanisms
)

for (metadata_name in names(metadata_exports)) {
  metadata_value <- metadata_exports[[metadata_name]]
  if (is.null(metadata_value)) {
    next
  }
  metadata_frame <- as_plain_df(metadata_value)
  relative_path <- file.path("metadata", paste0(metadata_name, ".tsv"))
  write_tsv(metadata_frame, file.path(out_dir, relative_path))
}
