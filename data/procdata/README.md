# Processed data

## Intermediates

| Path and format | What it contains | Produced by | Used by | Approx. size |
| --- | --- | --- | --- | --- |
| `metadata/colData_raw.tsv` | One normalized record per ADC | `process_adcdb` | Embedding and MAE assembly | 5.6 MB |
| `metadata/{antibody,payload,linker,antigen,target}_metadata.tsv` | Keyed component metadata | `process_adcdb` | Embedding and MAE assembly | 3.5 MB combined |
| `metadata/adc_indications.tsv` | Long indication records linked to ADC IDs | `process_adcdb` | MAE assembly | 400 KB |
| `metadata/substance_{metadata,mechanisms}.tsv` | ADC-linked substance data and mechanisms | `process_adcdb` | MAE assembly | 950 KB combined |
| `metadata/component_conflicts.tsv` | Conflicting annotations for repeated component IDs | `process_adcdb` | Curation review | Under 10 KB |
| `embeddings/{antibody,payload,joint}_embeddings.tsv` | Component vectors and concatenated ADC vectors | `make_embeddings` | MAE assembly | 28, 21, and 49 MB |
| `embeddings/embedding_coverage.tsv` | Model inputs, token lengths, and embedding availability | `make_embeddings` | MAE assembly and curation review | 780 KB |

## Regeneration

These files are generated and ignored by Git. See the
[quick start](../../README.md#quick-start) to rebuild them.
