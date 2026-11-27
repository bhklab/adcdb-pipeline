# Data Sources

| Source | Version/release | URL/path | Access | Format | Generated output |
| --- | --- | --- | --- | --- | --- |
| AnnotationDB ADC index | Live API snapshot at pipeline run | `https://annotationdb.bhklab.ca/adc/all` | Automatic GET | JSON array | `data/rawdata/adcdb_all.json` |
| AnnotationDB ADC details and indications | Live API snapshot at pipeline run | `https://annotationdb.bhklab.ca/adc/many` with `indication=true` | Automatic batched GET | JSON array | `data/rawdata/adcdb_results.json` |
| ARPA-H ADAPT agents of interest | Manual snapshot retrieved 2026-07-30; `adapt_agents_latest` tab (`gid=274502001`) | `https://docs.google.com/spreadsheets/d/1i3ZR8xMqlLGAJec7LSqc3hGG3CqOc22Lx-UbR4KhE0s/edit?gid=274502001#gid=274502001` | Manual download; tracked locally for reproducible QC | CSV | `data/rawdata/metadata/arpa_adapt_agents_latest.csv` |
| AntiBERTa2 | Model ID configured per release | `alchemab/antiberta2` | Automatic Hugging Face model download | PyTorch model | Antibody block of `data/procdata/embeddings/joint_embeddings.tsv` |
| ChemBERTa ZINC base | Model ID configured per release | `seyonec/ChemBERTa-zinc-base-v1` | Automatic Hugging Face model download | PyTorch model | Payload block of `data/procdata/embeddings/joint_embeddings.tsv` |

The configured API base URL is `annotationdb.base_url` in
`config/pipeline.yaml`. It intentionally uses the non-v2 hostname:
`https://annotationdb.bhklab.ca`.

Empty strings are normalized to `NA`, and the generated raw JSON SHA-256 is
stored in `metadata(mae)$Pipeline$Raw.JSON.SHA256`. Embedding model IDs and
readout settings are embedded through the full pipeline config and repeated in
the embedding experiment `rowData`. Hugging Face model files are cached by the
underlying Transformers library but are not copied into the public MAE.
AntiBERTa2's fixed sinusoidal position table is extended as needed for full
paired chains; positions beyond the shipped 256 are extrapolated.

The detail response supplies the ADC, antigen, target, component, substance,
and long-form indication records used by the release. The fetch requests ADCdb
indications; AnnotationDB's separately opt-in activity tables are not part of
this object.

The AOI CSV is an optional QC reference, separate from the MAE and HDD.
Refresh it from the `adapt_agents_latest` tab if needed, and pass its local
path as `ADCDB_AOI_CSV` when rendering. The report counts ADC-applicable
agents only. It uses the sheet’s ADCdb ID when present in the MAE. Otherwise
it checks exact names and aliases and accepts a match only if one ADC
resolves. Ambiguous matches stay unresolved.
