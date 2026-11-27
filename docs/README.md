# ADCdb Pipeline

This pipeline fetches AnnotationDB antibody-drug conjugate records and curates
them into processed ADC, component, antigen, target, indication, and substance
metadata tables, an embedding-enabled
`MultiAssayExperiment`, and flat exports as a companion to HDD v3.2. The ADCdb
release version is 3.2.0.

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
- `data/procdata/metadata/`: normalized ADC, antibody, payload, linker, antigen,
  target, indication, and substance tables.
- `data/procdata/embeddings/`: component, joint, and coverage embedding tables.
- `data/results/HDD_v3.2_ADCdb_MultiAssayExperiment.rds`: final ADCdb MAE
  with all ADC records in `colData` and joint embeddings in the
  `ADC.Embeddings` experiment.
- `data/results/HDD_v3.2_ADCdb_tables/`: TSV exports of `colData` and
  metadata, indication, assay, rowData, and sampleMap tables.
- `data/results/HDD_v3.2_ADCdb_tables.tar.gz`: archived table export.
- `docs/adcdb_qc.html`: rendered QC report.
