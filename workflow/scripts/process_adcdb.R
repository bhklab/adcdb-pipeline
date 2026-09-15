suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
})

stopf <- function(message, ...) {
  stop(sprintf(message, ...), call. = FALSE)
}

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

normalize_scalar <- function(value) {
  if (is.null(value) || length(value) == 0L) {
    return(NA_character_)
  }
  if (is.list(value)) {
    return(jsonlite::toJSON(value, auto_unbox = TRUE, null = "null"))
  }

  value <- as.character(value[[1L]])
  if (is.na(value) || !nzchar(trimws(value))) {
    return(NA_character_)
  }
  value
}

raw_value <- function(row, field) {
  normalize_scalar(row[[field]])
}

adc_note_fields <- c(
  "adc_absorption",
  "adc_distribution",
  "adc_elimination",
  "adc_metabolism",
  "adc_toxicity"
)

dropped_raw_fields <- c("adc_detail_url")

is_present_scalar <- function(value) {
  value <- normalize_scalar(value)
  !is.na(value) && nzchar(trimws(value))
}

detect_entity <- function(field) {
  if (startsWith(field, "adc_")) {
    return("ADC")
  }
  if (startsWith(field, "antibody_")) {
    return("Antibody")
  }
  if (startsWith(field, "payload_")) {
    return("Payload")
  }
  if (startsWith(field, "linker_")) {
    return("Linker")
  }
  if (startsWith(field, "antigen_")) {
    return("Antigen")
  }
  if (startsWith(field, "target_")) {
    return("Target")
  }
  "Unknown"
}

public_entity_prefix <- function(field) {
  entity <- detect_entity(field)
  switch(
    entity,
    ADC = "ADCdb.ADC",
    Antibody = "ADCdb.Antibody",
    Payload = "ADCdb.Payload",
    Linker = "ADCdb.Linker",
    Antigen = "ADCdb.Antigen",
    Target = "ADCdb.Target",
    "ADCdb"
  )
}

format_token <- function(token) {
  replacements <- c(
    id = "ID",
    cid = "CID",
    sid = "SID",
    url = "URL",
    adc = "ADC",
    pdb = "PDB",
    cdr = "CDR",
    ttd = "TTD",
    dresis = "DRESIS",
    intede = "INTEDE",
    drugbank = "DrugBank",
    drugmap = "DrugMap",
    chembl = "ChEMBL",
    pubchem = "PubChem",
    puchem = "PubChem",
    chebi = "ChEMBL",
    chembi = "ChEMBL",
    inchi = "InChI",
    inchikey = "InChIKey",
    isosmiles = "Isomeric.SMILES",
    iupac = "IUPAC",
    smiles = "SMILES",
    dar = "DAR",
    approvals = "Approvals",
    targets = "Targets",
    comment = "Note"
  )
  if (token %in% names(replacements)) {
    return(unname(replacements[[token]]))
  }
  paste0(toupper(substr(token, 1L, 1L)), substr(token, 2L, nchar(token)))
}

public_field_name <- function(field) {
  if (identical(field, "adc_drug_to_antibody_ratio")) {
    return("ADCdb.ADC.DAR")
  }

  prefix <- public_entity_prefix(field)
  stem <- sub("^(adc|antibody|payload|linker|antigen|target)_", "", field)
  stem <- gsub("\\(s\\)", "s", stem)
  stem <- gsub("[()]", "", stem)
  stem <- gsub("varible", "variable", stem)
  stem <- gsub("puchem", "pubchem", stem)

  tokens <- strsplit(stem, "_", fixed = TRUE)[[1L]]
  public_name <- paste(
    c(prefix, vapply(tokens, format_token, character(1L))),
    collapse = "."
  )
  if (field %in% adc_note_fields) {
    public_name <- paste0(public_name, ".Note")
  }
  public_name
}

values_for_field <- function(rows, field) {
  vapply(rows, raw_value, character(1L), field = field)
}

non_missing_count <- function(rows, field) {
  sum(vapply(
    rows,
    function(row) {
      is_present_scalar(row[[field]])
    },
    logical(1L)
  ))
}

first_non_missing <- function(values) {
  values <- values[!is.na(values) & nzchar(trimws(values))]
  if (!length(values)) {
    return(NA_character_)
  }
  values[[1L]]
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

decode_dar_entities <- function(value) {
  if (is.na(value)) {
    return(value)
  }

  value <- gsub("&#177;?", "\u00b1", value, perl = TRUE)
  gsub("&#45;?", "-", value, perl = TRUE)
}

parse_dar_one <- function(value) {
  if (is.na(value) || !nzchar(trimws(value))) {
    return(data.frame(
      Lower = NA_real_,
      Upper = NA_real_
    ))
  }

  value <- decode_dar_entities(trimws(value))
  lowered <- tolower(value)
  if (identical(lowered, "undisclosed")) {
    return(data.frame(
      Lower = NA_real_,
      Upper = NA_real_
    ))
  }

  matches <- gregexpr("[0-9]+(?:\\.[0-9]+)?", value, perl = TRUE)
  numbers <- regmatches(value, matches)[[1L]]
  if (!length(numbers) || identical(numbers, character(0))) {
    return(data.frame(
      Lower = NA_real_,
      Upper = NA_real_
    ))
  }

  numbers <- as.numeric(numbers)
  if (grepl("\u00b1", value, fixed = TRUE) && length(numbers) >= 2L) {
    center <- numbers[[1L]]
    error <- numbers[[2L]]
    return(data.frame(
      Lower = max(0, center - error),
      Upper = center + error
    ))
  }

  if (length(numbers) == 1L) {
    return(data.frame(
      Lower = numbers[[1L]],
      Upper = numbers[[1L]]
    ))
  }

  lower <- numbers[[1L]]
  upper <- numbers[[length(numbers)]]
  if (lower > upper) {
    return(data.frame(
      Lower = NA_real_,
      Upper = NA_real_
    ))
  }

  data.frame(
    Lower = lower,
    Upper = upper
  )
}

parse_dar <- function(values) {
  do.call(rbind, lapply(values, parse_dar_one))
}

normalize_number_token <- function(value) {
  value <- sub("(\\.\\d*?)0+$", "\\1", value)
  sub("\\.$", "", value)
}

normalize_dar_one <- function(value) {
  if (is.na(value) || !nzchar(trimws(value))) {
    return(NA_character_)
  }

  value <- decode_dar_entities(trimws(value))
  if (identical(tolower(value), "undisclosed")) {
    return("Undisclosed")
  }

  if (grepl("\u00b1", value, fixed = TRUE)) {
    numbers <- regmatches(
      value,
      gregexpr("[0-9]+(?:\\.[0-9]+)?", value, perl = TRUE)
    )[[1L]]
    if (length(numbers) >= 2L) {
      numbers <- normalize_number_token(numbers)
      return(paste(numbers[[1L]], numbers[[2L]], sep = "\u00b1"))
    }
  }

  parenthetical <- regmatches(value, gregexpr("\\([^()]+\\)", value))[[1L]]
  if (length(parenthetical) > 0L) {
    for (part in parenthetical) {
      numbers <- regmatches(
        part,
        gregexpr("[0-9]+(?:\\.[0-9]+)?", part, perl = TRUE)
      )[[1L]]
      if (length(numbers) >= 2L) {
        numbers <- normalize_number_token(numbers)
        return(paste(numbers[[1L]], numbers[[length(numbers)]], sep = "-"))
      }
    }
  }

  numbers <- regmatches(
    value,
    gregexpr("[0-9]+(?:\\.[0-9]+)?", value, perl = TRUE)
  )[[1L]]
  if (!length(numbers) || identical(numbers, character(0))) {
    return(value)
  }

  numbers <- normalize_number_token(numbers)
  if (length(numbers) == 1L) {
    return(numbers[[1L]])
  }
  paste(numbers[[1L]], numbers[[length(numbers)]], sep = "-")
}

normalize_dar <- function(values) {
  vapply(values, normalize_dar_one, character(1L))
}

capitalize_first_letter <- function(value) {
  if (is.na(value) || !nzchar(trimws(value))) {
    return(NA_character_)
  }
  value <- trimws(value)
  paste0(toupper(substr(value, 1L, 1L)), substr(value, 2L, nchar(value)))
}

split_parenthetical_value_one <- function(value) {
  if (is.na(value) || !nzchar(trimws(value))) {
    return(data.frame(Full.Name = NA_character_, Acronym = NA_character_))
  }

  parts <- strsplit(value, "\\s*;\\s*")[[1L]]
  full_names <- trimws(sub("\\s*\\([^()]*\\)?\\s*$", "", parts))
  acronym_match <- regexpr("\\([^()]*\\)?\\s*$", parts)
  acronyms <- rep(NA_character_, length(parts))
  acronyms[acronym_match > 0L] <- regmatches(parts, acronym_match)
  acronyms <- unname(acronyms)
  acronyms <- trimws(gsub("^\\(|\\)\\s*$", "", acronyms))
  acronyms[is.na(acronyms) | !nzchar(acronyms)] <- NA_character_

  data.frame(
    Full.Name = paste(full_names[!is.na(full_names)], collapse = "; "),
    Acronym = if (all(is.na(acronyms))) {
      NA_character_
    } else {
      paste(acronyms[!is.na(acronyms)], collapse = "; ")
    },
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

split_parenthetical_value <- function(values) {
  do.call(rbind, lapply(values, split_parenthetical_value_one))
}

replace_column_with <- function(frame, old_column, replacement) {
  old_index <- match(old_column, names(frame))
  if (is.na(old_index)) {
    stopf("Cannot replace missing column: %s", old_column)
  }

  before <- if (old_index > 1L) {
    frame[seq_len(old_index - 1L)]
  } else {
    frame[integer()]
  }
  after <- if (old_index < ncol(frame)) {
    frame[seq.int(old_index + 1L, ncol(frame))]
  } else {
    frame[integer()]
  }
  cbind(before, replacement, after, stringsAsFactors = FALSE)
}

move_columns_after <- function(frame, columns, after) {
  if (!(after %in% names(frame))) {
    stopf("Cannot move columns after missing column: %s", after)
  }
  if (!all(columns %in% names(frame))) {
    missing_columns <- setdiff(columns, names(frame))
    stopf(
      "Cannot move missing columns: %s",
      paste(missing_columns, collapse = ", ")
    )
  }

  remaining <- setdiff(names(frame), columns)
  after_index <- match(after, remaining)
  new_order <- append(remaining, columns, after = after_index)
  frame[new_order]
}

split_parenthetical_column <- function(frame, column, full_name_column) {
  split_values <- split_parenthetical_value(frame[[column]])
  names(split_values) <- c(full_name_column, column)
  replace_column_with(frame, column, split_values)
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

rank_status <- function(values, context) {
  values <- as.character(values)
  ranks <- unname(status_rank_map[values])
  unknown <- sort(unique(values[!is.na(values) & is.na(ranks)]))
  if (length(unknown) > 0L) {
    stopf(
      "Unknown %s status values: %s",
      context,
      paste(unknown, collapse = ", ")
    )
  }
  as.integer(ranks)
}

build_scalar_frame <- function(rows, fields) {
  frame <- as.data.frame(
    setNames(
      lapply(fields, function(field) values_for_field(rows, field)),
      vapply(fields, public_field_name, character(1L))
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  frame
}

find_component_conflicts <- function(rows, fields, id_field) {
  ids <- values_for_field(rows, id_field)
  complete_ids <- !is.na(ids)
  rows <- rows[complete_ids]
  ids <- ids[complete_ids]

  conflicts <- list()
  for (id in unique(ids)) {
    group_indexes <- which(ids == id)
    for (field in fields) {
      values <- values_for_field(rows[group_indexes], field)
      values <- unique(values[!is.na(values) & nzchar(trimws(values))])
      if (length(values) > 1L) {
        conflicts[[length(conflicts) + 1L]] <- data.frame(
          Component = sub("_id$", "", id_field),
          Component.ID = id,
          Raw.Field = field,
          Selected.Value = values[[1L]],
          Conflicting.Values = paste(values, collapse = " | "),
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
      }
    }
  }

  if (!length(conflicts)) {
    return(data.frame(
      Component = character(),
      Component.ID = character(),
      Raw.Field = character(),
      Selected.Value = character(),
      Conflicting.Values = character(),
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }
  do.call(rbind, conflicts)
}

build_component_metadata <- function(rows, all_fields, prefix) {
  fields <- sort(all_fields[startsWith(all_fields, paste0(prefix, "_"))])
  id_field <- paste0(prefix, "_id")
  name_field <- paste0(prefix, "_name")
  fields <- unique(c(
    id_field,
    name_field,
    setdiff(fields, c(id_field, name_field))
  ))

  conflicts <- find_component_conflicts(rows, fields, id_field)
  ids <- values_for_field(rows, id_field)
  unique_ids <- unique(ids[!is.na(ids)])

  records <- lapply(unique_ids, function(id) {
    group <- rows[ids == id]
    values <- lapply(fields, function(field) {
      first_non_missing(values_for_field(group, field))
    })
    names(values) <- vapply(fields, public_field_name, character(1L))
    as.data.frame(values, stringsAsFactors = FALSE, check.names = FALSE)
  })

  list(
    metadata = do.call(rbind, records),
    conflicts = conflicts
  )
}

substance_scalar <- function(substance_data, field) {
  if (!is.list(substance_data) || is.null(substance_data[[field]])) {
    return(NA_character_)
  }
  normalize_scalar(substance_data[[field]])
}

substance_toxicity_scalar <- function(substance_data, field) {
  if (!is.list(substance_data)) {
    return(NA_character_)
  }
  toxicity <- substance_data[["toxicity"]]
  if (!is.list(toxicity) || is.null(toxicity[[field]])) {
    return(NA_character_)
  }
  normalize_scalar(toxicity[[field]])
}

public_substance_mechanism_field <- function(field) {
  tokens <- strsplit(gsub("[()]", "", field), "_", fixed = TRUE)[[1L]]
  paste(
    c(
      "ADCdb.Substance.Mechanism",
      vapply(tokens, format_token, character(1L))
    ),
    collapse = "."
  )
}

build_substance_tables <- function(rows) {
  substance_rows <- lapply(rows, function(row) {
    substance_data <- row[["substance_data"]]
    mechanisms <- if (is.list(substance_data)) {
      substance_data[["mechanisms"]]
    } else {
      NULL
    }
    mechanism_count <- if (is.list(mechanisms)) length(mechanisms) else 0L
    data.frame(
      ADCdb.ADC.ID = raw_value(row, "adc_id"),
      ADCdb.ADC.Name = raw_value(row, "adc_name"),
      ADCdb.Substance.Data.Available = is.list(substance_data),
      ADCdb.Substance.SID = substance_scalar(substance_data, "sid"),
      ADCdb.Substance.Title = substance_scalar(substance_data, "title"),
      ADCdb.Substance.Mapped.Name = substance_scalar(
        substance_data,
        "mapped_name"
      ),
      ADCdb.Substance.Molecule.ChEMBL.ID = substance_scalar(
        substance_data,
        "molecule_chembl_id"
      ),
      ADCdb.Substance.ChEMBL.Max.Phase = substance_scalar(
        substance_data,
        "chembl_max_phase"
      ),
      ADCdb.Substance.Mechanism.Count = mechanism_count,
      ADCdb.Substance.Toxicity.Available = is.list(substance_data[[
        "toxicity"
      ]]),
      ADCdb.Substance.Toxicity.DILI.Severity.Grade = substance_toxicity_scalar(
        substance_data,
        "dili_severity_grade"
      ),
      ADCdb.Substance.Toxicity.DILI.Annotation = substance_toxicity_scalar(
        substance_data,
        "dili_annotation"
      ),
      ADCdb.Substance.Toxicity.Hepatotoxicity.Likelihood.Score = substance_toxicity_scalar(
        substance_data,
        "hepatotoxicity_likelihood_score"
      ),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  mechanism_records <- list()
  for (row in rows) {
    substance_data <- row[["substance_data"]]
    if (!is.list(substance_data)) {
      next
    }
    mechanisms <- substance_data[["mechanisms"]]
    if (!is.list(mechanisms) || !length(mechanisms)) {
      next
    }
    for (index in seq_along(mechanisms)) {
      mechanism <- mechanisms[[index]]
      mechanism_fields <- sort(names(mechanism))
      mechanism_values <- as.data.frame(
        setNames(
          lapply(mechanism_fields, function(field) {
            normalize_scalar(mechanism[[field]])
          }),
          vapply(
            mechanism_fields,
            public_substance_mechanism_field,
            character(1L)
          )
        ),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      mechanism_records[[length(mechanism_records) + 1L]] <- cbind(
        data.frame(
          ADCdb.ADC.ID = raw_value(row, "adc_id"),
          ADCdb.ADC.Name = raw_value(row, "adc_name"),
          ADCdb.Substance.SID = substance_scalar(substance_data, "sid"),
          ADCdb.Substance.Mechanism.Index = index,
          stringsAsFactors = FALSE,
          check.names = FALSE
        ),
        mechanism_values
      )
    }
  }

  substance_metadata <- do.call(rbind, substance_rows)
  if (!length(mechanism_records)) {
    substance_mechanisms <- data.frame(
      ADCdb.ADC.ID = character(),
      ADCdb.ADC.Name = character(),
      ADCdb.Substance.SID = character(),
      ADCdb.Substance.Mechanism.Index = integer(),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  } else {
    substance_mechanisms <- do.call(rbind, mechanism_records)
  }

  list(metadata = substance_metadata, mechanisms = substance_mechanisms)
}

build_indication_table <- function(rows) {
  records <- list()
  for (row in rows) {
    indications <- row[["indications"]]
    if (!is.list(indications) || !length(indications)) {
      next
    }
    for (indication in indications) {
      records[[length(records) + 1L]] <- data.frame(
        ADCdb.ADC.ID = raw_value(row, "adc_id"),
        ADCdb.Indication.ID = normalize_scalar(indication[["id"]]),
        ADCdb.Indication.Name = normalize_scalar(indication[["name"]]),
        ADCdb.Indication.Status = normalize_scalar(indication[["status"]]),
        ADCdb.Indication.Trial.IDs = normalize_scalar(
          indication[["trial_ids"]]
        ),
        ADCdb.Indication.Document = normalize_scalar(indication[["document"]]),
        ADCdb.Indication.Link = normalize_scalar(indication[["link"]]),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  }
  if (!length(records)) {
    return(data.frame(
      ADCdb.ADC.ID = character(),
      ADCdb.Indication.ID = character(),
      ADCdb.Indication.Name = character(),
      ADCdb.Indication.Status = character(),
      ADCdb.Indication.Trial.IDs = character(),
      ADCdb.Indication.Document = character(),
      ADCdb.Indication.Link = character(),
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }
  do.call(rbind, records)
}

if (exists("snakemake")) {
  raw_json <- snakemake@input[["raw_json"]]
  output_paths <- list(
    coldata = snakemake@output[["coldata"]],
    antibody_metadata = snakemake@output[["antibody_metadata"]],
    payload_metadata = snakemake@output[["payload_metadata"]],
    linker_metadata = snakemake@output[["linker_metadata"]],
    antigen_metadata = snakemake@output[["antigen_metadata"]],
    target_metadata = snakemake@output[["target_metadata"]],
    adc_indications = snakemake@output[["adc_indications"]],
    component_conflicts = snakemake@output[["component_conflicts"]],
    substance_metadata = snakemake@output[["substance_metadata"]],
    substance_mechanisms = snakemake@output[["substance_mechanisms"]]
  )
  expected <- list(
    adc = snakemake@params[["expected_adc_count"]],
    antibody = snakemake@params[["expected_antibody_count"]],
    payload = snakemake@params[["expected_payload_count"]],
    linker = snakemake@params[["expected_linker_count"]],
    antigen = snakemake@params[["expected_antigen_count"]],
    target = snakemake@params[["expected_target_count"]],
    indication = snakemake@params[["expected_indication_count"]],
    substance = snakemake@params[["expected_substance_count"]],
    substance_mechanism = snakemake@params[[
      "expected_substance_mechanism_count"
    ]]
  )
} else {
  config <- yaml::read_yaml("config/pipeline.yaml", eval.expr = FALSE)
  raw_json <- "data/rawdata/adcdb_results.json"
  output_paths <- list(
    coldata = "data/procdata/metadata/colData_raw.tsv",
    antibody_metadata = "data/procdata/metadata/antibody_metadata.tsv",
    payload_metadata = "data/procdata/metadata/payload_metadata.tsv",
    linker_metadata = "data/procdata/metadata/linker_metadata.tsv",
    antigen_metadata = "data/procdata/metadata/antigen_metadata.tsv",
    target_metadata = "data/procdata/metadata/target_metadata.tsv",
    adc_indications = "data/procdata/metadata/adc_indications.tsv",
    component_conflicts = "data/procdata/metadata/component_conflicts.tsv",
    substance_metadata = "data/procdata/metadata/substance_metadata.tsv",
    substance_mechanisms = "data/procdata/metadata/substance_mechanisms.tsv"
  )
  expected <- list(
    adc = config$dataset$expected_adc_count,
    antibody = config$dataset$expected_antibody_count,
    payload = config$dataset$expected_payload_count,
    linker = config$dataset$expected_linker_count,
    antigen = config$dataset$expected_antigen_count,
    target = config$dataset$expected_target_count,
    indication = config$dataset$expected_indication_count,
    substance = config$dataset$expected_substance_count,
    substance_mechanism = config$dataset$expected_substance_mechanism_count
  )
}

if (!file.exists(raw_json)) {
  stopf("Raw ADCdb JSON does not exist: %s", raw_json)
}

rows <- jsonlite::fromJSON(raw_json, simplifyVector = FALSE)
if (!is.list(rows) || !length(rows)) {
  stopf("Raw ADCdb JSON must be a non-empty array")
}

all_fields <- sort(unique(unlist(lapply(rows, names), use.names = FALSE)))
exported_fields <- setdiff(all_fields, dropped_raw_fields)

adc_fields <- sort(exported_fields[startsWith(exported_fields, "adc_")])
adc_scalar_fields <- unique(c(
  "adc_id",
  "adc_name",
  "adc_drug_name",
  "adc_phase",
  "adc_drug_status",
  setdiff(
    adc_fields,
    c(
      "adc_id",
      "adc_name",
      "adc_drug_name",
      "adc_phase",
      "adc_drug_status"
    )
  )
))
component_key_fields <- c(
  "antibody_id",
  "antibody_name",
  "payload_id",
  "payload_name",
  "linker_id",
  "linker_name",
  "antigen_id",
  "antigen_name",
  "target_id",
  "target_name"
)
coldata_fields <- c(adc_scalar_fields, component_key_fields)
coldata <- build_scalar_frame(rows, coldata_fields)

coldata$ADCdb.ADC.Combination.Type <- vapply(
  coldata$ADCdb.ADC.Combination.Type,
  capitalize_first_letter,
  character(1L)
)
coldata$ADCdb.ADC.DAR <- normalize_dar(
  coldata$ADCdb.ADC.DAR
)
coldata <- split_parenthetical_column(
  coldata,
  "ADCdb.ADC.Therapeutic.Target",
  "ADCdb.ADC.Therapeutic.Target.Full.Name"
)

if (any(is.na(coldata$ADCdb.ADC.ID))) {
  stopf("ADCdb.ADC.ID contains missing values")
}
if (anyDuplicated(coldata$ADCdb.ADC.ID) > 0L) {
  stopf("ADCdb.ADC.ID values must be unique")
}

coldata$ADCdb.ADC.Development.Status.Rank <- rank_status(
  coldata$ADCdb.ADC.Phase,
  "ADC phase"
)
coldata$ADCdb.ADC.Terminated <- grepl(
  "\\(Terminated\\)",
  coldata$ADCdb.ADC.Drug.Status,
  ignore.case = TRUE
)
coldata$ADCdb.ADC.Terminated[is.na(coldata$ADCdb.ADC.Terminated)] <- FALSE
coldata$ADCdb.ADC.FDA.Approved <- coldata$ADCdb.ADC.Phase == "Approved" |
  grepl("Approved \\(FDA\\)", coldata$ADCdb.ADC.Drug.Status, ignore.case = TRUE)
coldata$ADCdb.ADC.FDA.Approved[is.na(coldata$ADCdb.ADC.FDA.Approved)] <- FALSE
dar <- parse_dar(coldata$ADCdb.ADC.DAR)
coldata$ADCdb.ADC.DAR.Lower <- dar$Lower
coldata$ADCdb.ADC.DAR.Upper <- dar$Upper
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
coldata <- move_columns_after(
  coldata,
  c("ADCdb.ADC.DAR.Lower", "ADCdb.ADC.DAR.Upper"),
  "ADCdb.ADC.DAR"
)

antibody_result <- build_component_metadata(
  rows,
  exported_fields,
  "antibody"
)
payload_result <- build_component_metadata(rows, exported_fields, "payload")
linker_result <- build_component_metadata(rows, exported_fields, "linker")
antigen_result <- build_component_metadata(rows, exported_fields, "antigen")
target_result <- build_component_metadata(rows, exported_fields, "target")
antibody_metadata <- antibody_result$metadata
payload_metadata <- payload_result$metadata
linker_metadata <- linker_result$metadata
antigen_metadata <- antigen_result$metadata
target_metadata <- target_result$metadata
component_conflicts <- do.call(
  rbind,
  list(
    antibody_result$conflicts,
    payload_result$conflicts,
    linker_result$conflicts,
    antigen_result$conflicts,
    target_result$conflicts
  )
)
critical_conflicts <- grepl(
  "(sequence|smiles)",
  component_conflicts$Raw.Field,
  ignore.case = TRUE
)
if (any(critical_conflicts)) {
  stopf(
    "Embedding-critical component conflicts found: %s",
    paste(
      paste0(
        component_conflicts$Component.ID[critical_conflicts],
        "/",
        component_conflicts$Raw.Field[critical_conflicts]
      ),
      collapse = ", "
    )
  )
}
antibody_metadata <- split_parenthetical_column(
  antibody_metadata,
  "ADCdb.Antibody.Type",
  "ADCdb.Antibody.Type.Full.Name"
)
payload_metadata <- split_parenthetical_column(
  payload_metadata,
  "ADCdb.Payload.Targets",
  "ADCdb.Payload.Targets.Full.Name"
)
substance_tables <- build_substance_tables(rows)
substance_metadata <- substance_tables$metadata
substance_mechanisms <- substance_tables$mechanisms
adc_indications <- build_indication_table(rows)

expect_count(nrow(coldata), expected$adc, "ADC")
expect_count(nrow(antibody_metadata), expected$antibody, "Antibody")
expect_count(nrow(payload_metadata), expected$payload, "Payload")
expect_count(nrow(linker_metadata), expected$linker, "Linker")
expect_count(nrow(antigen_metadata), expected$antigen, "Antigen")
expect_count(nrow(target_metadata), expected$target, "Target")
expect_count(nrow(adc_indications), expected$indication, "ADC indication")
if (any(is.na(adc_indications$ADCdb.ADC.ID))) {
  stopf("ADC indication rows must have an ADCdb.ADC.ID")
}
unknown_indication_adc_ids <- setdiff(
  adc_indications$ADCdb.ADC.ID,
  coldata$ADCdb.ADC.ID
)
if (length(unknown_indication_adc_ids) > 0L) {
  stopf("ADC indications contain IDs absent from colData")
}
expect_count(
  sum(substance_metadata$ADCdb.Substance.Data.Available),
  expected$substance,
  "Substance"
)
expect_count(
  nrow(substance_mechanisms),
  expected$substance_mechanism,
  "Substance mechanism"
)

write_tsv(coldata, output_paths$coldata)
write_tsv(antibody_metadata, output_paths$antibody_metadata)
write_tsv(payload_metadata, output_paths$payload_metadata)
write_tsv(linker_metadata, output_paths$linker_metadata)
write_tsv(antigen_metadata, output_paths$antigen_metadata)
write_tsv(target_metadata, output_paths$target_metadata)
write_tsv(adc_indications, output_paths$adc_indications)
write_tsv(component_conflicts, output_paths$component_conflicts)
write_tsv(substance_metadata, output_paths$substance_metadata)
write_tsv(substance_mechanisms, output_paths$substance_mechanisms)
