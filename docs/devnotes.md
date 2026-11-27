# Development Notes

- The MAE uses ADCs as the primary axis because `adc_id` is unique in the raw
  export. The refreshed snapshot contains 13,047 ADC records.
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
  SMILES would change the represented entity. To encode complete joined chains,
  the pipeline extends AntiBERTa2's fixed sinusoidal rotary table beyond the
  shipped 256 positions when needed. This does not alter learned weights,
  but the resulting long-chain vectors may differ from earlier builds. Payload
  strings that exceed ChemBERTa's 512-token context are excluded and recorded
  row-wise in `embedding_coverage.tsv`.
- ADC component reuse is common. Repeated antibody/payload/linker triplets are
  not assumed to be duplicate ADC records because ADC-level names, sponsors,
  phases, status, brand, identifiers, DAR, and conjugation wording can differ.
  Treat `ADCdb.ADC.ID` as the record-level key; derive a composition key only
  when an analysis explicitly intends to collapse component compositions.
- Index rows without a stable `adc_id` remain in the raw snapshot and are
  recorded in fetch metadata. They are not sent to `/adc/many`.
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
  `data/procdata/metadata/component_conflicts.tsv`. The pipeline fails on
  conflicts in antibody sequences or payload SMILES.
- AnnotationDB's current ADC response has corrected scraped field names
  (`pubchem`, `chembl`, `variable`) and includes `substance_data` when an SID
  was found. The processing code treats those names as canonical.
- AnnotationDB is queried with `indication=true`. The 3,090 one-to-many
  indication records are stored in `metadata(mae)$ADC.Indications` rather than
  flattened into `colData`.
- The development-status factor supports Investigative, Clinical candidate,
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
