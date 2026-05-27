# Development Notes

- The MAE uses ADCs as the primary axis because `adc_id` and `adc_name` are
  unique in the raw export.
- Antibody, payload, and linker metadata are deduplicated by component ID. The
  processing step fails if the same component ID has conflicting non-missing
  metadata in different ADC rows.
- No assay experiments are created. ADCdb is treated as an ADC metadata dataset;
  component relationships live in `colData` as foreign-key ID/name columns, and
  full component annotations live in `metadata(mae)`.
- ADC component reuse is common, but exact antibody-payload-linker triplet reuse
  is rare in the current API snapshot. There are 225 ADC rows and 219 unique
  antibody/payload/linker triplets; four triplets are repeated across ten ADC
  records. These repeated triplets are not row duplicates: they differ by
  ADC-level attributes such as display name/development code, sponsor, phase or
  status, brand, external identifiers, synonyms, DAR, and sometimes conjugation
  wording. Treat `ADCdb.ADC.ID` as the record-level key; derive a composition
  key from `ADCdb.Antibody.ID`, `ADCdb.Payload.ID`, and `ADCdb.Linker.ID` only
  when analyses should collapse records to unique component compositions.
- AnnotationDB's current ADC response has corrected scraped field names
  (`pubchem`, `chembl`, `variable`) and includes `substance_data` when an SID
  was found. The processing code treats those names as canonical.
- Indications are not represented in this pipeline. AnnotationDB's ADC API is
  the canonical source.
- Public fields use `ADCdb.*` dot-style names. Raw field mapping and field
  coverage tables are not stored in the MAE metadata or flat table export.
- Parenthetical source fields that encode a full name plus abbreviation are
  split into two fields where useful. For example, antibody type and payload
  targets use `.Full.Name` for the expanded label and retain the base field name
  for the extracted abbreviation.
- Source `*_comment` mechanism fields are exposed as `.Note` columns for
  consistency with other prose-style fields.
