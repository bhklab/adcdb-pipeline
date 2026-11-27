# ADCdb Curation Pipeline

## Overview

This repository curates AnnotationDB antibody-drug conjugate records into an
ADC-keyed `MultiAssayExperiment`. The final object contains ADC annotations in
`colData`, component, antigen, target, indication, and substance side tables in
`metadata`, and a joint
antibody/payload neural embedding assay mapped to ADC records through
`sampleMap`. This ADCdb release targets Harmonized Drug Dataset (HDD) v3.2 and
uses semantic release version 3.2.0.

## Quick Start

From the repository root:

```bash
pixi install
pixi run pipeline
pixi run qc
```

Expected end-to-end runtime: approximately 15–45 minutes on CPU for the first
run, including configured Hugging Face model downloads. Later runs reuse the
local model cache and existing Snakemake outputs.

## Pipeline

The Snakemake workflow:

1. fetches the ADC index and complete ADC records, including indications, from
   AnnotationDB;
2. normalizes ADC, antibody, payload, linker, antigen, target, indication, and
   substance metadata;
3. embeds each unique eligible antibody and payload once with AntiBERTa2 and
   ChemBERTa, then maps the component embeddings back to ADC records;
4. packages metadata and embeddings into a `MultiAssayExperiment`;
5. exports analysis-ready TSV tables and a compressed table archive.

Run `pixi run pipeline` to build all canonical outputs. Run `pixi run zipup` to
build or refresh the max-compression table archive.

## Inputs

External source endpoints, expected record and indication counts,
development-status levels, model identifiers, and readout settings are
versioned in `config/pipeline.yaml`. Generated raw API
responses are cached under `data/rawdata/`. To fetch a new snapshot rather
than reuse the cache, run `pixi run pipeline -- --forcerun fetch_adcdb`. For
a release refresh, keep the previous outputs until the new build and QC pass.

See `docs/data_sources.md` for source and model provenance.

## Outputs

- `data/results/HDD_v3.2_ADCdb_MultiAssayExperiment.rds`: canonical MAE.
- `data/results/HDD_v3.2_ADCdb_tables/`: `colData`, biological metadata and
  indication tables, embedding assay,
  embedding `rowData`, `sampleMap`, and file manifest TSVs.
- `data/results/HDD_v3.2_ADCdb_tables.tar.gz`: compressed flat-table bundle.

Generated data are ignored by Git.

## QC and Docs

Run `pixi run qc` to render `workflow/qc/adcdb_qc.Rmd` to
`docs/adcdb_qc.html`. The report validates object structure, assay-to-`colData`
mapping, embedding coverage, development-status and DAR distributions,
target-label projections, exploratory classifier signal, and metadata
distributions.

## Development

Use `pixi run pipeline -- --dry-run` for a DAG preview. R scripts use the base
pipe and tidyverse style; format changed R scripts with `air format`. Format
changed Python scripts with `uvx ruff format`.

Important object and identifier decisions are recorded in `docs/devnotes.md`.
