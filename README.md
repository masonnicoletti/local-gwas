# local-gwas
A reproducible setup for genome-wide association studies

![Manhattan plots with and without ancestry adjustment](docs/figures/manhattan.png)

## Overview

This repository is meant to serve as a template for running genome-wide association analyses on a local machine. It takes raw genotype data through variant and sample quality control, relatedness filtering, linkage-disequilibrium pruning, and principal component analysis, then tests every variant for association with a trait. The workflow was initially completed manually, then automated into a Nextflow pipeline that generates analysis results.

The goal of this project is to ensure that an analysis can be rerun or adapted to new genotype data and phenotypes without rewriting code. This project was built on a fully worked example using genotype data from the 1000 Genomes Project paired with a simulated quantitative trait with known causal variants.

## Data

**My data for this experiment:**

| | |
|---|---|
| Source | [1000 Genomes Project, Phase 3](https://www.internationalgenome.org/) (release 20130502) |
| Retrieved | 2026-11-20 |
| Region | Chromosome 22 |
| Reference build | GRCh37 (hs37d5) |
| Samples | 2,504 individuals from 26 populations |
| Variants | 1,103,547 records |
| Phenotype | Simulated quantitative trait with 10 causal variants explaining 30% of trait variance |

**Data Files**

| Input | Format | Parameter | Required | 
|---|---|---|---|
| Genotypes | bgzipped VCF with a `.tbi` index | `--vcf` | [x] |
| Dataset name | Prefix used for all output files | `--id` | [x] |
| Phenotype | Tab-separated: `#IID` column plus one trait column | `--pheno` | [x] |
| Answer key | CSV of causal variants (simulated traits only) | `--key` | [ ] |

## Software

| Tool | Version | Role in this project | Documentation |
|---|---|---|---|
| PLINK 2 | 2.0.0-b.1.4 | Command-line tool for quality control and analysis of genomic data | [cog-genomics.org/plink/2.0](https://www.cog-genomics.org/plink/2.0/) |
| PLINK 1.9 | 1.9.0 | Command-line tool for legacy files | [cog-genomics.org/plink](https://www.cog-genomics.org/plink/) |
| bcftools | 1.25 | Command-line tool for inspecting, filtering, and summarizing VCF files | [samtools.github.io/bcftools](https://samtools.github.io/bcftools/bcftools.html) |
| Nextflow | 26.10.7 | Workflow manager for bioinformatics data | [nextflow.io/docs](https://www.nextflow.io/docs/latest/) |
| OpenJDK | 21 | Java runtime required by Nextflow | [openjdk.org](https://openjdk.org/) |
| Python | 3.12 | Scripting for phenotype simulation, plotting, and reporting | [docs.python.org](https://docs.python.org/3/) |
| pandas / NumPy / SciPy / Matplotlib | 3.1 / 2.5 / 1.18 / 3.11 | Libraries for data handling, statistics, and figures | [pandas](https://pandas.pydata.org/docs/) · [NumPy](https://numpy.org/doc/) · [SciPy](https://docs.scipy.org/doc/scipy/) · [Matplotlib](https://matplotlib.org/stable/) |
| Miniforge (conda) | 26.9 | Package and environment manager, using conda-forge and Bioconda | [conda-forge/miniforge](https://github.com/conda-forge/miniforge) · [Bioconda](https://bioconda.github.io/) |

The full environment is defined in [`envs/gwas.yml`](envs/gwas.yml). Each pipeline run writes the exact tool versions it used to `results/pipeline/report/versions.txt`. Developed and tested on macOS (Apple silicon, arm64).

## Project layout

```
local-gwas/
├── data/                     
│   ├── raw/                  #   downloaded inputs
│   └── processed/            #   intermediate files from manual analysis
├── bcftools-scripts/         # small bcftools scripts for exploring VCF files
│   ├── inspect/               
│   ├── samples/ 
│   ├── stats/   
│   ├── subset/ 
│   ├── variants/   
│   └── lib.sh
├── workflow/                 # Nextflow pipeline
│   ├── main.nf               #   processes and workflow definition
│   ├── nextflow.config       #   parameters and settings
│   ├── bin/                  
│   ├── assets/               
│   └── toy/   
├── work/                     # Nextflow's working directories
├── params/                   # parameter file per analysis
├── envs/                     # conda environment
├── scripts/                  # standalone scripts
│   ├── nf.sh                 
│   ├── validate_pipeline.sh      
│   └── ...                   
├── results/                  # pipeline outputs
├── logs/                     # Nextflow logs, reports, and timeline
├── docs/                     # extended walkthrough, data reference, and figures
└── README.md

local-gwas/
├── README.md
├── envs/                     # conda environment 
├── params/                   # parameter file for analysis
├── workflow/                 # Nextflow pipeline
│   ├── main.nf               #   processes and workflow definition
│   ├── nextflow.config       #   default parameters and report settings
│   ├── bin/                  
│   ├── assets/               
│   └── toy/                  
├── scripts/                  # standalone scripts
│   ├── nf.sh                 
│   ├── validate_pipeline.sh  
│   └── ...                   
├── bcftools-scripts/         # small bcftools scripts for exploring VCF files
│   ├── lib.sh                
│   ├── inspect/              
│   ├── samples/              
│   ├── variants/             
│   ├── stats/                
│   └── subset/               
├── docs/                     # walkthrough, data reference, and figures
│
│   [Generated, not tracked]
├── data/
│   ├── raw/                  #   downloaded inputs
│   └── processed/            #   intermediate files from manual analysis
├── results/                  # analysis and pipeline outputs
├── logs/                     # Nextflow logs, reports, and timeline
└── work/                     # Nextflow task directories
```

## Project Phases

| Step | Phase | Goal |
|---|---|---|
| 1 | Setup | Reproducible software environment |
| 2 | Prep data | Convert raw VCF to analysis format |
| 3 | Quality control | Remove unreliable variants and related samples |
| 4 | Population structure | Measure ancestry as principal components |
| 5 | Phenotype simulation | Generate trait data |
| 6 | Association testing | Test variants against the phenotype |
| 7 | Stress test | Correct for confounding |
| 8 | Pipeline setup | Automate steps 2-6 and validated |

File-by-file outputs are in [docs/processed_data.md](docs/processed_data.md).

### 1. Setup
**Goal:** build the software environment.
- Install Miniforge and create the environment from `envs/gwas.yml`.
- Verify that `plink2`, `bcftools`, and `nextflow` run, and that Java comes from the environment.
- Exclude data, results, and Nextflow working files from git.

**Output:** an activated `gwas` environment with pinned versions.

### 2. Prep data
**Goal:** understand the raw data and convert it to PLINK 2 format.
- Download the VCF, its index, and sample metadata (population labels).
- Inspect the header, samples, and variant types with bcftools.
- Convert to PLINK 2 format, keeping biallelic SNPs and assigning unique `chr:pos:ref:alt` IDs.

**Output:** `.pgen/.pvar/.psam` fileset.

### 3. Quality control
**Goal:** remove variants and samples that would produce unreliable or misleading results.
- **Variant QC:** filter on missingness and minor allele frequency. Examine Hardy-Weinberg equilibrium within ancestry groups, not in the pooled sample.
- **Sample QC:** check per-sample missingness and heterozygosity, and remove one member of each related pair.

**Output:** an analysis-ready, unrelated dataset.

### 4. Population structure
**Goal:** capture ancestry so it can be adjusted for in association tests.
- Prune variants in linkage disequilibrium so correlated blocks don't dominate.
- Run PCA on the pruned variants and plot the top components by population.

**Output:** principal components (`.eigenvec`) and variance per component (`.eigenval`).

### 5. Phenotype simulation
**Goal:** create a trait whose causal variants are known, so results can be checked against the truth.
- Pick causal variants at random from common, pruned variants.
- Assign effect sizes so the variants explain a chosen share of trait variance, then add noise.
- Save the answer key separately.

**Output:** phenotype file and causal-variant answer key.

**If real data is available, skip this phase and supply a measured phenotype.**

### 6. Association testing
**Goal:** test every variant for association with the trait.
- Run linear regression per variant, without covariates and with principal components.
- Make Manhattan and QQ plots and compute the genomic inflation factor (λ).
- Compare hits against the answer key, if one exists.

**Output:** per-variant results, plots, and a summary table.

### 7. Stress test
**Goal:** see what confounding by population structure looks like and how well the correction works.
- Simulate a trait with no genetic effect, driven only by population-level environment.
- Run association with no covariates, with increasing numbers of PCs, and with population labels.

**Output:** comparison of λ and false positives across covariate choices.

### 8. Pipeline setup
**Goal:** automate phases 2–6 so the analysis reruns with one command.
- Port each manual step into a Nextflow process, one stage at a time.
- Expose thresholds as parameters and record tool versions with every run.
- Validate a clean run against the manual reference values, then confirm that `-resume` reruns only what changed.

**Output:** `workflow/main.nf`, a parameter file per analysis, and a validation script.
