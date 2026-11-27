# Raw data

## Sources

| Source | Path and format | What it contains | Approx. size |
| --- | --- | --- | --- |
| [AnnotationDB ADC API](https://annotationdb.bhklab.ca/docs) | `adcdb_all.json` | ADC index from `/adc/all` | 1.5 MB |
| AnnotationDB ADC API | `adcdb_results.json` | Batched ADC details and indications from `/adc/many` | 100 MB |
| Fetch receipt | `adcdb_fetch_metadata.json` | Request details, counts, and time | 200 KB |

## Manual inputs

`metadata/arpa_adapt_agents_latest.csv` (about 60 KB) is the tracked local
ADAPT agents-of-interest snapshot. Pass it to QC only when assessing AOI
coverage. See [data sources](../../docs/data_sources.md) for the sheet link,
snapshot date, and refresh instructions.
