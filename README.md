# ADCdb Curation Pipeline

## Overview

ADCdb curates AnnotationDB antibody-drug conjugates into an ADC-keyed
`MultiAssayExperiment`. It is a companion ADAPT release for HDD v3.2, not an
HDD input. The object contains one row per ADC, linked component and indication
tables, and joint antibody and payload embeddings for eligible ADCs.

## Quick start

From the repository root, with [Pixi](https://pixi.sh/latest/) installed:

```bash
pixi install --locked
pixi run pipeline
pixi run qc
```

The first build downloads AnnotationDB records and Hugging Face model weights.
Later builds reuse local inputs. To fetch a new source snapshot, run
`pixi run pipeline --forcerun fetch_adcdb` and keep the prior release for comparison.

## Pipeline

[Snakemake](workflow/Snakefile) downloads and normalizes records, generates
component embeddings, builds the MAE, and exports TSVs and a compressed archive.
URLs and model settings are in [pipeline.yaml](config/pipeline.yaml). See the
[raw inputs](data/rawdata/README.md), [intermediates](data/procdata/README.md),
and [development notes](docs/devnotes.md).

## Outputs and QC

Start with the [canonical MAE](data/results/README.md). See the
[object structure](docs/mae.md) and [rendered QC](docs/adcdb_qc.html) for access
examples and coverage. QC reads the saved MAE, not the workflow intermediates.

To include ADAPT agents-of-interest coverage, explicitly pass the local CSV:

```bash
ADCDB_AOI_CSV=data/rawdata/metadata/arpa_adapt_agents_latest.csv pixi run qc
```

`pixi run zipup` builds the same archive target as the main pipeline.

## Development

Run `pixi run pipeline --dry-run` to preview the workflow. R code uses the base
pipe and tidyverse style. Format edited R files with Air:

```bash
pixi run -e dev air format --check workflow/scripts/build_mae.R
pixi run -e dev air format workflow/scripts/build_mae.R
```
