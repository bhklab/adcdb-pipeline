# ADCdb Pipeline

This pipeline fetches AnnotationDB antibody-drug conjugate records and curates
them into processed metadata tables, a metadata-only `MultiAssayExperiment`,
and flat tabular exports.

Run from the repository root:

```bash
pixi run snakemake -c 1
```

The API base URL defaults to `https://annotationdb.bhklab.ca` and is configured
with `annotationdb_api` in `config/pipeline.yaml`. The pipeline calls `/adc/all`
to discover ADC IDs and batched `/adc/many` calls to fetch full records.

## Outputs

- `data/rawdata/`: cached API responses and fetch metadata.
- `data/procdata/metadata/`: normalized ADC, antibody, payload, linker, and
  substance tables.
- `data/results/HDD_v2.1_ADCdb_MultiAssayExperiment.rds`: final ADCdb MAE
  with ADC records in `colData` and no assay experiments.
- `data/results/HDD_v2.1_ADCdb_tables/`: TSV exports of `colData` and
  metadata tables.
- `data/results/HDD_v2.1_ADCdb_tables.tar.gz`: archived table export.
- `qc/adcdb_qc.html`: rendered QC report.
