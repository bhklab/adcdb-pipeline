# MAE Structure

The final object is written to
`data/results/HDD_v3.2_ADCdb_MultiAssayExperiment.rds`.
It is an ADC-level `MultiAssayExperiment`: every `colData` row is one ADC keyed
by `ADCdb.ADC.ID`. The `ADC.Embeddings` experiment contains joint antibody and
payload embeddings for the subset with complete model inputs.

| Component | Structure |
| --- | --- |
| `colData` | 13,047 ADC records with source ADC metadata, component IDs/names where available, parsed phase fields, and parsed DAR fields. |
| `experiments` | One `SummarizedExperiment`, `ADC.Embeddings`, with model dimensions as rows and embedded ADC IDs as columns. |
| `sampleMap` | Maps each `ADC.Embeddings` column name to the same `ADCdb.ADC.ID` primary key in `colData`. |

## ADC.Embeddings

`assay(experiments(mae)[["ADC.Embeddings"]], "embeddings")` is a numeric matrix
with 1,792 component-aware rows (1,024 `Antibody.Emb-*` and 768
`Payload.Emb-*`) and 2,615 `ADCdb.ADC.ID` columns in the current release. Its
`rowData` records the component, within-model dimension, Hugging Face model ID,
and mean readout. ADCs missing required inputs or whose payload exceeds the
untruncated ChemBERTa context remain in MAE `colData` but have no assay column.

## colData(mae)

`colData(mae)` is the main ADCdb dataset. `ADCdb.ADC.Name` is the ADCdb display
name from `adc_name`; `ADCdb.ADC.Drug.Name` is the source drug-name field from
`adc_drug_name`. These are often identical, but the drug-name field can contain
an alternate clinical name, INN-style name, or a different code spelling. Use
`ADCdb.ADC.ID` as the stable key.

| Column | MAE type | Source | Interpretation |
| --- | --- | --- | --- |
| `ADCdb.ADC.ID` | character | `adc_id` | Stable ADC identifier and `colData` row name. |
| `ADCdb.ADC.Name` | character | `adc_name` | ADCdb display name for the ADC record. |
| `ADCdb.ADC.Drug.Name` | character | `adc_drug_name` | Source drug-name label; can differ from `ADCdb.ADC.Name` by synonym, clinical name, or code formatting. |
| `ADCdb.ADC.Phase` | ordered factor | `adc_phase` | Development status ordered as `Investigative < Clinical candidate < Investigational New Drug < Phase 1 < Phase 1/2 < Phase 2 < Phase 2/3 < Phase 3 < New Drug Application < Approved`. |
| `ADCdb.ADC.Drug.Status` | character | `adc_drug_status` | Source status text, including approval and termination notes where present. |
| `ADCdb.ADC.Absorption.Note` | character | `adc_absorption` | Prose note describing absorption information when available. |
| `ADCdb.ADC.Brand.Name` | character | `adc_brand_name` | Brand or marketed product name. |
| `ADCdb.ADC.ChEMBL.ID` | character | `adc_chembl_id` | ChEMBL identifier for the ADC when provided by AnnotationDB. |
| `ADCdb.ADC.Combination.Type` | factor | `adc_combination_type` | Source field normalized to first-letter capitalization. In the current API this behaves like an ADC drug-name suffix or linker-payload family term, such as `Vedotin` or `Emtansine`, rather than a combination therapy regimen. |
| `ADCdb.ADC.Conjugate.Type` | factor | `adc_conjugate_type` | Source conjugation category or source conjugation description. |
| `ADCdb.ADC.Distribution.Note` | character | `adc_distribution` | Prose note describing distribution information when available. |
| `ADCdb.ADC.DRESIS.ID` | character | `adc_dresis_id` | DRESIS identifier when available. |
| `ADCdb.ADC.DAR` | character | `adc_drug_to_antibody_ratio` | Normalized drug-to-antibody ratio. Numeric values are written as `X`, ranges as `X-Y`, and `Undisclosed` is preserved. |
| `ADCdb.ADC.DAR.Lower` | numeric | derived from `ADCdb.ADC.DAR` | Lower numeric DAR bound, or the numeric DAR value for single-value records. |
| `ADCdb.ADC.DAR.Upper` | numeric | derived from `ADCdb.ADC.DAR` | Upper numeric DAR bound, or the numeric DAR value for single-value records. |
| `ADCdb.ADC.DrugBank.ID` | character | `adc_drugbank_id` | DrugBank identifier when available. |
| `ADCdb.ADC.DrugMap.ID` | character | `adc_drugmap_id` | DrugMAP identifier when available. |
| `ADCdb.ADC.Elimination.Note` | character | `adc_elimination` | Prose note describing elimination information when available. |
| `ADCdb.ADC.Metabolism.Note` | character | `adc_metabolism` | Prose note describing metabolism information when available. |
| `ADCdb.ADC.Organization` | character | `adc_organization` | Organization or sponsor associated with the ADC record. |
| `ADCdb.ADC.PubChem.SID` | character | `adc_pubchem_sid` | PubChem substance identifier when available. |
| `ADCdb.ADC.Special.Approvals` | character | `adc_special_approvals` | Source approval-designation text, such as special regulatory designations. |
| `ADCdb.ADC.Structure` | character | `adc_structure` | Source structure field from AnnotationDB. |
| `ADCdb.ADC.Synonyms` | character | `adc_synonyms` | Source synonyms string. |
| `ADCdb.ADC.Therapeutic.Target.Full.Name` | character | derived from `adc_therapeutic_target` | Target name with bracketed acronym removed. Multiple targets remain semicolon-separated. |
| `ADCdb.ADC.Therapeutic.Target` | character | derived from `adc_therapeutic_target` | Target acronym extracted from the bracketed portion of the target string. Multiple targets remain semicolon-separated in the same order. |
| `ADCdb.ADC.Toxicity.Note` | character | `adc_toxicity` | Prose note describing toxicity information when available. |
| `ADCdb.ADC.TTD.ID` | character | `adc_ttd_id` | Therapeutic Target Database identifier when available. |
| `ADCdb.Antibody.ID` | character | `antibody_id` | Foreign key into `metadata(mae)$Antibody.Metadata`. |
| `ADCdb.Antibody.Name` | character | `antibody_name` | Antibody display name for this ADC. |
| `ADCdb.Payload.ID` | character | `payload_id` | Foreign key into `metadata(mae)$Payload.Metadata`. |
| `ADCdb.Payload.Name` | character | `payload_name` | Payload display name for this ADC. |
| `ADCdb.Linker.ID` | character | `linker_id` | Foreign key into `metadata(mae)$Linker.Metadata`. |
| `ADCdb.Linker.Name` | character | `linker_name` | Linker display name for this ADC. |
| `ADCdb.Antigen.ID` | character | `antigen_id` | Foreign key into `metadata(mae)$Antigen.Metadata`. |
| `ADCdb.Antigen.Name` | character | `antigen_name` | Antigen display name for this ADC. |
| `ADCdb.Target.ID` | character | `target_id` | Foreign key into `metadata(mae)$Target.Metadata`. |
| `ADCdb.Target.Name` | character | `target_name` | Target display name for this ADC. |
| `ADCdb.ADC.Development.Status.Rank` | integer | derived from `ADCdb.ADC.Phase` | Numeric development-status rank for sorting and filtering; higher means later development. |
| `ADCdb.ADC.Terminated` | logical | derived from `ADCdb.ADC.Drug.Status` | `TRUE` when the source drug-status text contains a termination marker. |
| `ADCdb.ADC.FDA.Approved` | logical | derived from `ADCdb.ADC.Phase` and `ADCdb.ADC.Drug.Status` | `TRUE` when the ADC is approved or explicitly marked as FDA approved in source status text. |

`ADCdb.ADC.Detail.URL` is intentionally not exported. The AnnotationDB API is
treated as the canonical source for this pipeline, and detail-page URLs are not
needed for downstream analysis.

## metadata(mae)

| Object | Purpose |
| --- | --- |
| `Pipeline` | Dataset ID/version, parsed config, raw JSON path, and raw JSON SHA-256. |
| `Antibody.Metadata` | Deduplicated antibody metadata keyed by `ADCdb.Antibody.ID`. |
| `Payload.Metadata` | Deduplicated payload metadata keyed by `ADCdb.Payload.ID`. |
| `Linker.Metadata` | Deduplicated linker metadata keyed by `ADCdb.Linker.ID`. |
| `Antigen.Metadata` | Deduplicated antigen metadata keyed by `ADCdb.Antigen.ID`. |
| `Target.Metadata` | Deduplicated target metadata keyed by `ADCdb.Target.ID`. |
| `ADC.Indications` | Long-form indication records keyed back to ADCs by `ADCdb.ADC.ID`. |
| `Substance.Metadata` | ADC-level substance/SID metadata extracted from `substance_data`. |
| `Substance.Mechanisms` | Long mechanism records extracted from `substance_data$mechanisms`. |
