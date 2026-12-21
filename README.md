# FungalRiskMeta

![FungalRiskMeta v1.0](https://img.shields.io/badge/version-v1.0-2563a6)
![Python 3.8 or later](https://img.shields.io/badge/Python-3.8%2B-3776ab)

**Screening for fungal hazards in aquatic metagenomes**

This repository provides documentation only. The software and reference databases are not included.

FungalRiskMeta summarizes three types of evidence from paired-end environmental metagenomes. It reports a composite score for each sample and shows how much each component contributes. Two samples with similar scores can therefore be compared by the evidence underlying those scores.

| Component | What it represents |
| --- | --- |
| **T** · Species priority | Fungal marker abundance weighted by species priority using the World Health Organization (WHO) fungal priority pathogens list |
| **A** · Antifungal resistance (AFR) | Sequence evidence for amino acid substitutions associated with antifungal resistance |
| **V** · Virulence factors (VF) | Sequence evidence for virulence factor-associated genes |

The composite score is **R = T + A + V**. It summarizes evidence for environmental screening. See [Interpretation and limitations](#interpretation-and-limitations) before comparing samples.

## Contents

- [Key features](#key-features)
- [Results](#results)
- [Interpretation and limitations](#interpretation-and-limitations)
- [Citations and acknowledgements](#citations-and-acknowledgements)
  - [Databases and priority list](#databases-and-priority-list)
  - [Software and methods](#software-and-methods)
- [Contact](#contact)
- [License](#license)

## Key features

- **Separate component scores.** Compare species priority, AFR and VF evidence alongside the total for each sample.
- **Taxonomic context.** The report distinguishes the levels of taxonomic support for functional matches.
- **Traceable results.** Run records document software versions, reference checksums and the parameters used.

## Results

FungalRiskMeta reports one row per input sample, including samples for which analysis failed.

| Output | Contents |
| --- | --- |
| `results/scores.tsv` | The three component scores (*T*, *A* and *V*), the composite score (*R*) and detection counts for each sample |
| Sample-level tables | Species detections, mutation matches, supporting fragments and VF read assignments |
| `results/run_provenance.json` | Software versions, reference checksums and the parameters used for the analysis |

**Zero and missing scores have different meanings.** A completed analysis with no qualifying evidence yields a score of zero. A failed analysis has status `failed` and blank score fields. Treat these blanks as missing values when comparing samples.

## Interpretation and limitations

- **Taxonomic compatibility** means that a compatible fungal taxon was detected in the same sample. Co-detection alone cannot establish which organism carried a sequence.
- **Functional evidence** reflects sequence matches. It cannot establish organism viability, gene expression, phenotypic resistance or virulence.
- **Score comparisons** depend on sequencing depth, sample characteristics and reference database coverage. A zero score does not rule out fungal hazards. The score is not calibrated to estimate infection probability or human health risk.

## Citations and acknowledgements

Please cite the databases, software and methods used in your analysis. We thank the teams who developed and maintain these resources.

### Databases and priority list

- **FungAMR (ChroQueTas)** — Bédard, C. *et al.* [FungAMR: a comprehensive database for investigating fungal mutations associated with antimicrobial resistance](https://doi.org/10.1038/s41564-025-02084-7). *Nat. Microbiol.* **10**, 2338–2352 (2025).
- **PHI-base** — Urban, M. *et al.* [PHI-base – the multi-species pathogen–host interaction database in 2025](https://doi.org/10.1093/nar/gkae1084). *Nucleic Acids Res.* **53**, D826–D838 (2025). [Version 5.6 dataset](https://doi.org/10.5281/zenodo.21196331).
- **DFVF** — Lu, T., Yao, B. & Zhang, C. [DFVF: database of fungal virulence factors](https://doi.org/10.1093/database/bas032). *Database* **2012**, bas032 (2012).
- **WHO fungal priority pathogens list** — World Health Organization. [WHO fungal priority pathogens list to guide research, development and public health action](https://www.who.int/publications/i/item/9789240060241) (2022).

### Software and methods

- **EukDetect2** — Shih, J. B. *et al.* [Quantitative detection of gut microbial eukaryotes with EukDetect2 reveals global distribution of commensal protists and association with distinct microbial community structure](https://doi.org/10.64898/2026.06.24.734308). Preprint at *bioRxiv* (2026).
- **EukDetect** — Lind, A. L. & Pollard, K. S. [Accurate and sensitive detection of microbial eukaryotes from whole metagenome shotgun sequencing](https://doi.org/10.1186/s40168-021-01015-y). *Microbiome* **9**, 58 (2021).
- **Bowtie 2** — Langmead, B. & Salzberg, S. L. [Fast gapped-read alignment with Bowtie 2](https://doi.org/10.1038/nmeth.1923). *Nat. Methods* **9**, 357–359 (2012).
- **SAMtools** — Danecek, P. *et al.* [Twelve years of SAMtools and BCFtools](https://doi.org/10.1093/gigascience/giab008). *GigaScience* **10**, giab008 (2021).
- **DIAMOND** — Buchfink, B., Reuter, K. & Drost, H.-G. [Sensitive protein alignments at tree-of-life scale using DIAMOND](https://doi.org/10.1038/s41592-021-01101-x). *Nat. Methods* **18**, 366–368 (2021).
- **FUNGAR** — Antoniolli, H. R. M., Kmetzsch, L. & Staats, C. C. [Fungar: a pipeline for detecting antifungal resistance mutations directly from metagenomic short reads](https://doi.org/10.1186/s12859-026-06636-4). *BMC Bioinformatics* **27**, 305 (2026).

## Contact

Maintained by Hong Bai. For questions, bug reports or suggestions, open a [GitHub issue](https://github.com/HongBaii/FungalRiskMeta/issues). Please omit sensitive details.

## License

Third-party software and databases are subject to their respective licenses and terms of use.
