# ADCdb Pipeline

This pipeline fetches AnnotationDB antibody-drug conjugate records and curates
them into processed metadata tables, an embedding-enabled
`MultiAssayExperiment`, and flat tabular exports for HDD v2.3. The ADCdb
release version is 2.3.0.

Run from the repository root:

```bash
pixi run pipeline
```

The API base URL is configured with `annotationdb.base_url` in
`config/pipeline.yaml`. The pipeline calls `/adc/all` to discover ADC IDs and
batched `/adc/many` calls to fetch full records. The same config records the
antibody and small-molecule model IDs used for embeddings.

## Outputs

- `data/rawdata/`: cached API responses and fetch metadata.
- `data/procdata/metadata/`: normalized ADC, antibody, payload, linker, and
  substance tables.
- `data/procdata/embeddings/`: component, joint, and coverage embedding tables.
- `data/results/HDD_v2.3_ADCdb_MultiAssayExperiment.rds`: final ADCdb MAE
  with all ADC records in `colData` and joint embeddings in the
  `ADC.Embeddings` experiment.
- `data/results/HDD_v2.3_ADCdb_tables/`: TSV exports of `colData` and
  metadata, assay, rowData, and sampleMap tables.
- `data/results/HDD_v2.3_ADCdb_tables.tar.gz`: archived table export.
- `docs/adcdb_qc.html`: rendered QC report.
