<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/fungalriskmeta-dark.svg">
    <img src="docs/assets/fungalriskmeta.svg" width="760" alt="FungalRiskMeta">
  </picture>
</h1>

<p align="center"><strong>Fungal surveillance in environmental metagenomes</strong></p>
<p align="center">
  <a href="#download">Download</a> ·
  <a href="#installation">Installation</a> ·
  <a href="#sample-table">Sample table</a> ·
  <a href="#using-the-example">Example</a> ·
  <a href="#understanding-the-score">Scoring</a> ·
  <a href="#results">Results</a> ·
  <a href="docs/workflow.md">Workflow guide</a> ·
  <a href="#interpretation-and-limitations">Limitations</a> ·
  <a href="#citations-and-acknowledgements">Citations</a> ·
  <a href="#contact">Contact</a>
</p>

![FungalRiskMeta v1.0](https://img.shields.io/badge/version-v1.0-2563a6)
![Python 3.8 or later](https://img.shields.io/badge/Python-3.8%2B-3776ab)

**FungalRiskMeta** screens paired-end metagenomes for fungal taxa, antifungal resistance (AFR)-associated substitutions and virulence factor (VF)-associated sequences. It compares functional matches with fungi detected by EukDetect2 in the same sample.

Two samples can have similar scores for different reasons. FungalRiskMeta reports each component separately so you can see which evidence contributes most to a sample’s score and prioritise samples for follow-up.

## Run the complete analysis

```bash
fungalriskmeta --samples samples.tsv --dbdir /path/to/databases --euk-db /path/to/eukdetect_database --outdir results --threads 20
```

Input reads should already be quality controlled. `samples.tsv` contains:

```tsv
sample_name	reads1	reads2
SAMPLE_01	/path/to/SAMPLE_01_clean_1.fastq	/path/to/SAMPLE_01_clean_2.fastq
SAMPLE_02	/path/to/SAMPLE_02_clean_1.fastq.gz	/path/to/SAMPLE_02_clean_2.fastq.gz
```

Plain and gzip FASTQ are accepted. Relative paths resolve from the sample-table directory. Original reads are retained. The command counts reads/bases, runs EukDetect2 and AFR/VF screening, evaluates compatibility and calculates scores. Repeating the command resumes completed compatible stages.


## Download

**[Download ZIP](https://github.com/HongBaii/FungalRiskMeta/archive/refs/heads/main.zip)** · [Browse the source](fungalriskmeta/) · [View the sample table](samples.tsv)

The ZIP contains the current `main` branch. Extract it and open `README.md` in the top-level folder. If you use Git, you can also download a working copy with the following command.

```bash
git clone https://github.com/HongBaii/FungalRiskMeta.git
```

The archive includes the Python source, [environment definition](environment.yml), [AFR and VF reference files](databases/) and documentation. The EukDetect2 marker database and sequencing reads are separate. The paths in `samples.tsv` are placeholders, so the file alone is not a runnable dataset.

## Installation

The Python package requires Python 3.8 or later. The supplied [Conda environment](environment.yml) specifies Python 3.10. If you only want to explore an example report, skip to [Using the example](#using-the-example).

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

Download and install EukDetect2 and its marker database from the [official EukDetect repository](https://github.com/allind/EukDetect#database-installation), and cite EukDetect as requested there. Specify the installed marker database with `--euk-db`; it is not redistributed or linked into our database directory. `--dbdir` contains only the authors' AFR/VF reference release and supporting metadata. Default analysis parameters are packaged with FungalRiskMeta, so users need not write a configuration file. See [database preparation and usage](docs/workflow.md) for details. Do not substitute the older development database under `resources/amr_db_v2/`.

## Sample table

Open [samples.tsv](samples.tsv) as a tab-separated text file. Each row represents one sample. Keep the header and column order shown below.

| Column | Meaning |
| --- | --- |
| `sample_name` | Unique sample identifier used in the results |
| `reads1` | Path to the first file of the paired reads |
| `reads2` | Path to the second file of the paired reads |

The example illustrates plain FASTQ and gzip-compressed FASTQ filenames. The paths beginning with `/path/to/` are illustrative. When saving the table from a spreadsheet, choose tab-separated text to preserve the three columns.

## Using the example

You can explore the score without installing software or downloading sequencing data. Open the [illustrative results table](docs/example_scores.tsv) in GitHub or a spreadsheet. It contains fictional values and a subset of the report columns.

1. **Check status.** Sample D failed. Its blank fields represent missing information. Sample C completed with a score of zero.
2. **Compare totals.** Samples A and B both have an `evidence_score` of 6.
3. **Read across the components.** Most of A’s score comes from species priority (*T*). Most of B’s comes from virulence factor evidence (*V*). Equal totals can therefore describe different evidence profiles.

For an existing analysis, open `results/scores.tsv` and use the [workflow guide](docs/workflow.md) to interpret the sample reports and provenance record.

## Understanding the score

The composite evidence score is **R = T + A + V**. The results table reports *R* as `evidence_score`.

| Component | Evidence | How it contributes |
| --- | --- | --- |
| **T** · Taxonomy | Fungal abundance and World Health Organization (WHO) priority | Fungal abundance (RPKSB) is log-transformed, weighted by species priority and summed across taxa. |
| **A** · Antifungal resistance | Fragments supporting resistance-associated substitutions | Fragments passing strict filters are deduplicated within canonical mutation groups. Species-level support receives full weight (1.0) and genus-only support receives half weight (0.5). |
| **V** · Virulence factors | Sequences matching VF-associated genes | Only species-level support qualifies. Each read end is assigned to a single target before normalisation and log transformation. |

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
