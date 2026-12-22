<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/fungalriskmeta-dark.svg">
    <img src="docs/assets/fungalriskmeta.svg" width="760" alt="FungalRiskMeta">
  </picture>
</h1>

<p align="center"><strong>Fungal surveillance in environmental metagenomes</strong></p>
<p align="center">
  <a href="#understanding-the-score">Scoring</a> ·
  <a href="#download">Download</a> ·
  <a href="#installation">Installation</a> ·
  <a href="#sample-table">Sample table</a> ·
  <a href="#run-the-complete-analysis">Run</a> ·
  <a href="#results">Results</a> ·
  <a href="#example-results-and-interpretation">Example</a> ·
  <a href="docs/workflow.md">Workflow guide</a> ·
  <a href="#interpretation-and-limitations">Limitations</a> ·
  <a href="#citations-and-acknowledgements">Citations</a> ·
  <a href="#contact">Contact</a>
</p>

![FungalRiskMeta v1.0](https://img.shields.io/badge/version-v1.0-2563a6)
![Python 3.8 or later](https://img.shields.io/badge/Python-3.8%2B-3776ab)

**FungalRiskMeta** screens paired-end environmental metagenomes for fungal taxa, antifungal resistance (AFR)-associated substitutions and virulence factor (VF)-associated sequences. It assesses taxonomic support for functional matches using fungi detected by EukDetect2 in the same sample.

FungalRiskMeta reports each component alongside a composite screening score to help researchers compare aquatic environments and prioritise samples for confirmatory analysis.

## Understanding the score

The composite screening score **R = T + A + V** is reported as `evidence_score` in the results table.

| Component | Evidence | Contribution to the score |
| --- | --- | --- |
| **T** · WHO-weighted species priority | Fungal abundance (RPKSB) and the World Health Organization (WHO) fungal priority pathogens list | Log-transformed abundance is weighted by species priority and summed across taxa. |
| **A** · AFR evidence | Fragments supporting AFR-associated substitutions | Fragments passing strict filters are deduplicated within canonical mutation groups. Species-level support receives full weight (1.0) and genus-only support receives half weight (0.5). |
| **V** · VF evidence | Sequences matching VF-associated genes | Only species-level support qualifies. Each read end is assigned to a single target before normalisation and log transformation. |

## Download

**[Download ZIP](https://github.com/HongBaii/FungalRiskMeta/archive/refs/heads/main.zip)** · [Browse the source](fungalriskmeta/) · [View the sample table](samples.tsv)

The ZIP contains the current `main` branch. Extract it and open `README.md` in the top-level folder. If you use Git, you can also download a working copy with the following command.

```bash
git clone https://github.com/HongBaii/FungalRiskMeta.git
```

The archive includes the Python source, [environment definition](environment.yml), [AFR and VF reference files](databases/) and documentation. The EukDetect2 marker database and sequencing reads are separate. The paths in `samples.tsv` are placeholders, so the file alone is not a runnable dataset.

## Installation

The Python package requires Python 3.8 or later. The supplied [Conda environment](environment.yml) specifies Python 3.10. You can [explore the example results](#example-results-and-interpretation) without installing the software.

### Set up the environment

Open a terminal in the folder containing `pyproject.toml` and `environment.yml`. After cloning, this is `cd FungalRiskMeta`. For a ZIP download, open the extracted folder instead. With Conda installed, create the environment once and activate it.

```bash
conda env create -f environment.yml
conda activate fungalriskmeta
```

In a new terminal session, repeat only the activation command. If you already have a compatible environment, activate it and proceed to the package installation.

### Install and check the package

Install into an environment with EukDetect2 and DIAMOND:

```bash
python -m pip install .
python -m pip show fungalriskmeta
fungalriskmeta --help
```

Check that the package version and installation location match the environment you intended to use. If the shell cannot find the command, try the Python module entry point in the same environment.

```bash
python -m fungalriskmeta --help
```

Download and install EukDetect2 and its marker database from the [official EukDetect repository](https://github.com/allind/EukDetect#database-installation), and cite EukDetect as requested there. Specify the installed marker database with `--euk-db`; it is not redistributed or linked into our database directory. `--dbdir` contains only the authors' AFR/VF reference release and supporting metadata. Default analysis parameters are packaged with FungalRiskMeta, so users need not write a configuration file. See the [workflow guide](docs/workflow.md) for an overview of the release, output files and score interpretation.

## Sample table

The tab-separated file [samples.tsv](samples.tsv) contains one row per sample. The example shows both plain and gzip-compressed FASTQ filenames.

```tsv
sample_name	reads1	reads2
SAMPLE_01	/path/to/SAMPLE_01_clean_1.fastq	/path/to/SAMPLE_01_clean_2.fastq
SAMPLE_02	/path/to/SAMPLE_02_clean_1.fastq.gz	/path/to/SAMPLE_02_clean_2.fastq.gz
```

| Column | Meaning |
| --- | --- |
| `sample_name` | Unique sample identifier used in the results |
| `reads1` | Path to the first file of the paired reads |
| `reads2` | Path to the second file of the paired reads |

Keep the header and column order shown above. If you use a spreadsheet, save the file as tab-separated text.

## Run the complete analysis

```bash
fungalriskmeta --samples samples.tsv --dbdir /path/to/databases --euk-db /path/to/eukdetect_database --outdir results --threads 20
```

Input reads should already be quality controlled. See the [sample table](#sample-table) for an example and column definitions.

Relative paths resolve from the sample-table directory. Original reads are retained. The command counts reads/bases, runs EukDetect2 and AFR/VF screening, evaluates compatibility and calculates scores. Repeating the command resumes completed compatible stages.

## Results

The summary table contains one row per input sample.

| Output | Contents |
| --- | --- |
| `results/scores.tsv` | The three component scores (*T*, *A* and *V*), the composite screening score (*R*) and detection counts for each sample |
| Sample-level tables | Species detections, mutation matches, supporting fragments and VF read assignments |
| `results/run_provenance.json` | Software versions, reference checksums and the parameters used for the analysis |

A completed sample with no qualifying evidence receives a score of zero. A failed analysis has status `failed` and blank score fields. Treat these blanks as missing values.

### Example results and interpretation

The [illustrative results table](docs/example_scores.tsv) uses fictional values and a subset of the output columns.

- **Samples A and B** both score 6. Species priority (*T*) contributes 5 points in A, whereas VF evidence (*V*) contributes 5 points in B.
- **Sample C** scored zero. **Sample D** failed and should be excluded from the denominator when calculating detection frequency.

See the [workflow guide](docs/workflow.md) for guidance on comparing sample groups and interpreting the provenance record.

## Interpretation and limitations

- **Taxonomic compatibility** means that a compatible fungal taxon was detected in the same sample. Co-detection alone cannot establish which organism carried a sequence.
- **Functional evidence** reflects sequence matches. It cannot establish organism viability, gene expression, phenotypic resistance or virulence.
- **Score comparisons** depend on sequencing depth, sample characteristics and reference database coverage. A zero score does not rule out fungal hazards. The score is not calibrated to estimate infection probability or human health risk.

## Citations and acknowledgements

Please cite the databases, software and methods used in your analysis. We thank the teams who developed and maintain these resources.

### Citing FungalRiskMeta

Until the associated article is published, please cite FungalRiskMeta using the [GitHub repository URL](https://github.com/HongBaii/FungalRiskMeta) and specify the software version or commit identifier used in your analysis. Please also cite the original article once published.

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

## Copyright and permissions

Copyright © 2026 Hong Bai. All rights reserved.

No open-source licence is currently offered for new contributions to FungalRiskMeta. Previously granted licences remain in effect for the material they cover. For permission requests, please [contact the maintainer](#contact).

Third-party software and databases remain subject to their respective licences and terms of use.
