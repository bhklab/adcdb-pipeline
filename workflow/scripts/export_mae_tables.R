suppressPackageStartupMessages({
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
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
  mae_path <- "data/results/HDD_v2.3_ADCdb_MultiAssayExperiment.rds"
  out_dir <- "data/results/HDD_v2.3_ADCdb_tables"
}

if (dir.exists(out_dir)) {
  unlink(out_dir, recursive = TRUE)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

metadata_dir <- file.path(out_dir, "metadata")
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

mae <- readRDS(mae_path)
if (
  !identical(
    names(MultiAssayExperiment::experiments(mae)),
    "ADC.Embeddings"
  )
) {
  stop(
    "ADCdb export expects exactly one ADC.Embeddings experiment",
    call. = FALSE
  )
}

mae_metadata <- S4Vectors::metadata(mae)
export_inventory <- list()

record_export <- function(path, category, rows, columns) {
  export_inventory[[length(export_inventory) + 1L]] <<- data.frame(
    File = sub(paste0("^", out_dir, "/?"), "", path),
    Category = category,
    Rows = rows,
    Columns = columns,
    SHA256 = unname(tools::sha256sum(path)),
    stringsAsFactors = FALSE
  )
}

coldata <- as_plain_df(MultiAssayExperiment::colData(mae))
coldata_path <- file.path(out_dir, "colData.tsv")
write_tsv(coldata, coldata_path)
record_export(
  coldata_path,
  "colData",
  nrow(coldata),
  ncol(coldata)
)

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
  output_path <- file.path(out_dir, relative_path)
  write_tsv(metadata_frame, output_path)
  record_export(
    output_path,
    "metadata",
    nrow(metadata_frame),
    ncol(metadata_frame)
  )
}

embedding_experiment <- MultiAssayExperiment::experiments(
  mae
)[["ADC.Embeddings"]]
embedding_matrix <- SummarizedExperiment::assay(
  embedding_experiment,
  "embeddings"
)
embedding_frame <- data.frame(
  Embedding.Feature = row.names(embedding_matrix),
  embedding_matrix,
  check.names = FALSE
)
assay_path <- file.path(out_dir, "assays", "adc_embeddings.tsv")
write_tsv(embedding_frame, assay_path)
record_export(
  assay_path,
  "assay",
  nrow(embedding_frame),
  ncol(embedding_frame)
)

embedding_rowdata <- as_plain_df(
  SummarizedExperiment::rowData(embedding_experiment)
)
embedding_rowdata <- data.frame(
  Embedding.Feature = row.names(
    SummarizedExperiment::rowData(embedding_experiment)
  ),
  embedding_rowdata,
  check.names = FALSE
)
rowdata_path <- file.path(
  out_dir,
  "rowData",
  "adc_embeddings.tsv"
)
write_tsv(embedding_rowdata, rowdata_path)
record_export(
  rowdata_path,
  "rowData",
  nrow(embedding_rowdata),
  ncol(embedding_rowdata)
)

sample_map <- as_plain_df(MultiAssayExperiment::sampleMap(mae))
sample_map_path <- file.path(out_dir, "sampleMap.tsv")
write_tsv(sample_map, sample_map_path)
record_export(
  sample_map_path,
  "sampleMap",
  nrow(sample_map),
  ncol(sample_map)
)

file_manifest <- do.call(rbind, export_inventory)
write_tsv(file_manifest, file.path(out_dir, "file_manifest.tsv"))
