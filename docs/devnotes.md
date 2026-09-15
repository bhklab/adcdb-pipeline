# Development Notes

- Release identity is `HDD_v3_ADCdb`, with ADCdb semantic version 3.0.0, for
  ingestion into HDD v3.
- The MAE uses ADCs as the primary axis because `adc_id` is unique in the raw
  export. The v3 snapshot contains 13,047 ADC records.
- Antibody, payload, linker, antigen, and target metadata are deduplicated by
  component ID. The
  processing step fails if the same component ID has conflicting non-missing
  metadata in different ADC rows.
- ADCdb remains keyed by `ADCdb.ADC.ID`. The `ADC.Embeddings` experiment has
  embedding features as rows and ADC IDs as columns. `sampleMap` maps those
  columns to the same stable IDs in MAE `colData`.
- Antibody and payload embeddings are computed once per unique component ID and
  mapped back to eligible ADCs. An ADC is embedded only when both antibody-chain
  sequences and the payload
  isomeric SMILES are present. ADCs without complete model inputs remain in
  `colData` and are intentionally absent from the embedding experiment.
- Antibody and payload vectors are concatenated without additional
  transformation. Feature names retain the component boundary, and experiment
  `rowData` records component, dimension, model ID, and mean readout.
- Model inputs are never truncated because truncating an antibody sequence or
  SMILES would change the represented entity. AntiBERTa2 uses rotary position
  embeddings and processes the complete joined antibody chains. Payload
  strings that exceed ChemBERTa's 512-token context are excluded and recorded
  row-wise in `embedding_coverage.tsv`.
- ADC component reuse is common. Repeated antibody/payload/linker triplets are
  not assumed to be duplicate ADC records because ADC-level names, sponsors,
  phases, status, brand, identifiers, DAR, and conjugation wording can differ.
  Treat `ADCdb.ADC.ID` as the record-level key; derive a composition key only
  when an analysis explicitly intends to collapse component compositions.
- The current AnnotationDB index contains one row for ARX-517 without an
  `adc_id`. It is retained in the raw index cache and recorded in fetch
  metadata, but excluded from `/adc/many` queries and the curated object because
  it has no usable stable key.
- ARPA-H agents of interest are a QC-only overlay from the manually refreshed
  `adapt_agents_latest` CSV snapshot. The report retains all 130 source rows,
  identifies the 32 ADC-applicable agents using the source flag, and joins the
  23 source-declared matches to the MAE exclusively by `ADCdb ID`. No ARPA-H
  membership fields are added to the public object, and the QC never falls back
  to names or aliases when an ID is absent.
- Newly expanded ADC records can have missing antibody, payload, or linker IDs.
  These ADC rows remain in `colData`; component side tables contain only keyed
  components. Missing component IDs also make an ADC ineligible for embedding.
- Component metadata conflicts are written to
  `data/procdata/metadata/component_conflicts.tsv`. The current snapshot has one
  truncated alternate InChIKey for payload `PAY0FSXOW`; the first full value is
  retained because every record has the same isomeric SMILES. The pipeline
  still fails on any conflict in antibody sequence or payload SMILES fields.
- AnnotationDB's current ADC response has corrected scraped field names
  (`pubchem`, `chembl`, `variable`) and includes `substance_data` when an SID
  was found. The processing code treats those names as canonical.
- AnnotationDB is queried with `indication=true`. The 2,437 one-to-many
  indication records are stored in `metadata(mae)$ADC.Indications` rather than
  flattened into `colData`.
- The v3 development-status factor supports Investigative, Clinical candidate,
  Investigational New Drug, Phase 1, Phase 1/2, Phase 2, Phase 2/3, Phase 3,
  New Drug Application, and Approved.
- Antigen and target IDs in `colData` are foreign keys into
  `metadata(mae)$Antigen.Metadata` and `metadata(mae)$Target.Metadata`.
- Public fields use `ADCdb.*` dot-style names. Raw field mapping and field
  coverage tables are not stored in the MAE metadata or flat table export.
- Parenthetical source fields that encode a full name plus abbreviation are
  split into two fields where useful. For example, antibody type and payload
  targets use `.Full.Name` for the expanded label and retain the base field name
  for the extracted abbreviation.
- Source `*_comment` mechanism fields are exposed as `.Note` columns for
  consistency with other prose-style fields.
