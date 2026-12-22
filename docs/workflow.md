# FungalRiskMeta v1.0 workflow guide

[Project overview](../README.md) · [Results](../README.md#results) · [Version history and compatibility](legacy_commands.md)

FungalRiskMeta summarises evidence at the sample level. A sample can have taxonomic evidence without a qualifying resistance or virulence match. The three components remain visible even when the composite scores of two samples are similar.

## What the release contains

| Resource | Purpose |
| --- | --- |
| [Sample table](../samples.tsv) | Example of how sample names and paired reads are represented |
| [Software](../fungalriskmeta/) | FungalRiskMeta package |
| [Reference manifest](../databases/database_manifest.json) | Inventory of the bundled reference data |
| [Package metadata](../pyproject.toml) | Release version and Python requirements |
| [Environment definition](../environment.yml) | Software environment for this release |

## Reading a sample report

The sample identifier connects the summary in `results/scores.tsv` to the detailed evidence tables. Check the sample status before interpreting the score.

- **Completed with a positive score.** The relative contributions of *T*, *A* and *V* show which evidence accounts for the total. A high total alone does not imply that all three components were detected.
- **Completed with a zero score.** No evidence contributed to the score under the analysis settings. Detection depends on sequencing depth and reference coverage.
- **Failed.** Blank scores indicate missing results. Counting them as zero would underestimate the frequency of positive samples.

## Comparing groups of samples

The proportion of samples with detections and the distribution of scores among positive samples answer different questions. Report the denominator for each comparison. A difference across all completed samples can reflect detection frequency even when scores among positive samples are similar.

The provenance record in `results/run_provenance.json` documents reference checksums, software versions and analysis parameters. Differences in these records can affect comparisons across studies.

## Limits of the evidence

Taxonomic support describes co-detection within a sample. A functional sequence can originate from a closely related organism. These data alone cannot establish genomic linkage, viability, drug susceptibility or clinical outcomes.

See [citations and acknowledgements](../README.md#citations-and-acknowledgements) for the underlying resources.
