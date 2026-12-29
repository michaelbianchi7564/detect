<div align="center">

# 🧬🐍 DETECT 🐍🧬

### **D**ifferential **E**xpression **T**ranscriptomic **E**valuation and **C**lustering **T**ool

[![Workflow: Snakemake](https://img.shields.io/badge/Workflow-Snakemake-emerald?style=flat-square)](https://snakemake.github.io)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg?style=flat-square)](https://www.gnu.org/licenses/agpl-3.0)
[![Version](https://img.shields.io/badge/Version-v1.1.2-green?style=flat-square)](https://github.com/michaelbianchi7564/detect)
---

A scalable, reproducible **Snakemake pipeline** for genome-referenced differential expression analysis, unsupervised clustering, and automated heatmap generation.

</div>

---
## 1. 🧬 OVERVIEW

This repository contains a fully automated, end-to-end, and highly reproducible **RNA-seq pipeline** built using **Snakemake**, **Conda**, and **R**.

Designed following the FAIR data principles (Findable, Accessible, Interoperable and Reusable), the pipeline clearly separates workflow logic and user data. Researchers can shift from raw sequencing reads to statistical differential expression, unsupervised gene clustering, and publication-ready visualizations without modifying the underlying codebase.

### Core Philosophy & Architecture
* **Zero-Code Execution:** Users interact exclusively with localized configuration files and data directories. In this manner the pipeline logic remains unmodified and standardized.
* **Isolated Environments:** Software dependencies are managed automatically through isolated Conda environments and R package versions, allowing the pipeline to run reproducibly.
* **On-the-fly Data Validation:** Using the R `cli` package, the pipeline performs rigorous structural checks on metadata, sample name consistency, and count matrix integrity, aborting early with informative alerts if blocking anomalies are detected.
* **Run Autonomy**: The pipeline architecture permits complete isolation between different projects. Each run needs a dedicated subdirectory, so independent datasets can be processed using distinct configuration profiles without risk of overwriting previous results.
* **Gene-Level Quantitation & Integrity:** The pipeline works strictly at the **gene-level**. By passing unique feature identifiers from `featureCounts`.

### Pipeline Workflow & Integrated Software
This workflow integrates widely used bioinformatics tools into a single reproducible pipeline, from raw sequencing reads to differential expression, gene clustering and publication-ready results:

`FASTQ` → `FastQC` / `fastp` → `HISAT2` → `Samtools` → `featureCounts` → `DESeq2` (R) → Clustering & Heatmaps

1. **Quality Control & Trimming:**
* `FastQC` for raw read quality control.
* `fastp` for ultra-fast, automated adapter trimming and quality filtering.
2. **Alignment & Quantification:**
* `HISAT2` for splice-aware genomic alignment.
* `samtools` & `Picard` for structural BAM sorting, indexing, and alignment metrics extraction.
* `featureCounts` (Subread) for rapid genomic feature-level quantification.
3. **Differential Expression & Clustering (R):**
* `DESeq2` for robust differential expression analysis, utilizing `ashr` for log2 fold-change shrinkage.
* `ggplot2` & `pheatmap` for automated generation of PCA plots, Volcano plots, and expression heatmaps.
* `dynamicTreeCut` for unsupervised hierarchical clustering and automated gene cluster assignment.

### Input & Output at first glance
* **Inputs:** Raw paired-end `FASTQ` files, a sample `metadata.tsv`, a `config.yaml`, and reference genomes files (`FASTA` / `GTF` / `GFF`).
* **Outputs:** Results in `XLSX` and `CSV` tables for differential expression, detailed `PDF` plots for visual inspection, and R objects (`.rds`) to allow immediate downstream customization in R.

## 2. 📋 REQUIREMENTS

Before installing and running the pipeline, ensure your system meets the following prerequisites:

### Operating System & Compatibility
The underlying bioinformatic binaries (such as `HISAT2`, `SamTools`, and `Subread`) are natively compiled for Linux architectures.
* **Linux (Highly Recommended):** Fully tested and natively supported.
* **Windows:** Not natively supported. Windows users can run the pipeline perfectly by enabling **WSL2** (Windows Subsystem for Linux) and installing Miniconda inside the Linux subsystem.
* **MacOS:** Not natively supported on Apple silicon (M1/M2/M3/M4) due to missing ARM64 binaries for legacy bioinformatic tools on Bioconda. Intel-based Macs may work.

### Hardware Resource Allocations
* **CPU Cores:** The execution script provides dynamic core allocation. By default, it allocates **4 cores** if no parameter is provided, but it can scale up to match your hardware capacity.
* **Memory (RAM):** A minimum of 16GB RAM is recommended. Depending on the size of your reference genome and data, 32GB or more is highly preferred to handle the alignment index (`HISAT2`) efficiently.

### Software Requirements
* **Miniconda:** A working installation of Miniconda (or Anaconda) is required to manage and build the workflow's isolated software environments.

## 3. 🧬 REFERENCE GENOME PREPARATION

Before launching a new run, you must manually place your reference sequence and annotation files into a dedicated subfolder of `reference_genomes/`, named after your organism (e.g. `reference_genomes/organism1/`). The folder name must match the `species` value in your `config.yaml`. To ensure a correct integration with the alignment and quantification rules, follow this mandatory naming convention:
1. **Reference Genome:** Save the genomic assembly file in FASTA format as `genome.fna`.
2. **Annotation File (GFF):** Save the corresponding structural gene annotation in GFF format as `annotation.gff`.
3. **Annotation File (GTF):** Save the corresponding structural gene annotation in GTF format as `annotation.gtf`.

Your project tree for references must look exactly like this:

```text
reference_genomes/
└── organism1/        # One folder per organism (matches `species` in config.yaml)
    ├── genome.fna        # Reference genome (FASTA)
    ├── annotation.gff    # Gene Annotation (GFF)
    └── annotation.gtf    # Gene Annotation (GTF)
```

## 4. 🚀 QUICK START

To give both quick environment verification and full biological validation, the repository provides two distinct testing tiers located in the `tests/`directory.

### Option A: 2-Minutes Quick-Start (Recommended)
To verify that all pipeline dependencies, paths, and Snakemake rules are correctly configured, you can run a mini-test using a pre-subsampled *E. coli* dataset.

Step 1. **Prepare the test dataset:**
```bash
chmod +x tests/download_quickstart_data.sh
./tests/download_quickstart_data.sh
```

Step 2: **Launch the quick-test run:**
`bash ./run_pipeline.sh E_coli_test 4`

### Option B: Full Biological Benchmark and Validation

This pipeline has been rigorously validated using part of a public *Escherichia coli* RNA-seq dataset from the NCBI Short Read Archive (SRA), across the following accessions: `SRR35290504`, `SRR35290506`, `SRR35290507`, `SRR35290509`, `SRR35290510`, and `SRR35290512`.

> **Prerequisites:** Replicating this full benchmark requires `sra-tools` (providing `fasterq-dump`) and `gffread` to be pre-installed and available in your active environment:
> ```bash
> conda activate snakemake
> conda install -c bioconda -c conda-forge sra-tools gffread -y
> ```

To download the raw data and run the complete biological analysis (approx 2-3 hours total execution time, depending on your hardware specs):

### Step 1: Download the Test Dataset
Run the automated download script. It pulls the complete reference files, build the `.gtf` annotation, and fetch the raw dataset from the NCBI Cloud Storage mirror directly into `runs/E_coli_benchmark/DATA/`:
```bash
chmod +x download_full_benchmark_data.sh
./download_full_benchmark_data.sh
```

### Step 2: Launch the Benchmark Run
Once the FASTQ files are downloaded and compressed into the data directory, launch the pipeline wrapper script. The script automatically locates the configuration and metadata profiles dedicated to the `E_coli_benchmark` dataset:

```bash
# Run the test pipeline specifying 8 CPU cores
./run_pipeline.sh E_coli_benchmark 8
```

### Step 3: Inspect the results
The execution will take approximately 2 or 3 hours to complete, depending on your hardware specs and the reference genome build process. Once finished, you can inspect the generated quality reports, differential expression tables (`.xlsx` and `.csv`), and visualization plots (`.pdf`) in the output directory:

```bash
ls -lh runs/E_coli_benchmark/results/
```

## 5. 📁  REPOSITORY ARCHITECTURE

The structure of this repository is designed to maintain a strict separation between pipeline logic, configuration parameters, and run-specific execution data. This layout allows the pipeline to be portable and easily adaptable to new datasets.

```text
.
├── config/
│   └── config.yaml                 # Global pipeline parameters and software settings
├── reference_genomes/              # Contains reference genomes
│   ├── organism1/                  # Each folder contains reference genome and annotation files of a species
│   │   ├── genome.fna              # Reference genome (FASTA)
│   │   ├── annotation.gff          # Annotation file (GFF)
│   │   └── annotation.gtf          # Annotation file (GTF)
├── runs/                           # Isolated run environments
│   ├── E_coli_test/                # Standard Quick-Start run directory
│   │   ├── DATA/                   # Input FASTQ files (subsampled)
│   │   ├── config.yaml             # Run-specific configuration
│   │   ├── results/                # Pipeline's outputs
│   │   └── metadata.tsv            # Experimental design & sample mapping sheet
├── scripts/                        # Helper scripts for downstream analyses
│   ├── Differential_Expression_Analysis.R  # DESeq2 integration & plotting script
│   └── utils.py                    # Python utility functions
├── tests/                          # Validation and setup scripts
│   ├── download_quickstart_data.sh      # Stages the ~5MB Quick-Start dataset
│   └── download_full_benchmark_data.sh  # Stages the full biological SRA dataset
├── workflow/                       # Core Snakemake pipeline logic
│   ├── envs/                       # Isolated Conda environment definition files
│   │   ├── fastp.yaml              # Quality filtering (fastp) env
│   │   ├── hisat2.yaml             # Alignment (HISAT2) env
│   │   ├── R.yaml                  # R/DESeq2 env
│   │   └── subread.yaml            # Quantitation (featureCounts) env
│   └── RNA_seq.smk                 # Master Snakefile defining the workflow rules
├── CHANGELOG.md                    
├── CITATION.cff
├── LICENSE
├── README.md                       # Project documentation and quick-start guide
└── run_pipeline.sh                 # Master execution wrapper bash script

```

### Architecture Highlights
* `workflow/RNA_seq.smk`: The core of the pipeline. It defines the logical flow of execution from raw FASTQ pre-processing to gene expression counts.
* `workflow/envs`: To guarantee absolute reproducibility, each rule of this pipeline is run inside an isolated Conda environment defined by these `.yaml` files.
* `config/config.yaml`: Contains global configuration (e.g. reference genome, software flags, and tool parameters). It is designed to avoid hardcoding of settings inside the rules.
* `runs/`: Every test, benchmark, or project runs inside its own subdirectory under `runs/`. This prevents data clashing and guarantees that the root repository remains clean. Each run directory carries its own `DATA/`, `config.yaml`, and `metadata.tsv` files. 

## 6. ⚙️ CONFIGURATION & METADATA

To run the pipeline on your biological dataset, you only need to configure two files within your run directory (e.g. `runs/your_experiment/`): the sample metadata file (`metadata.tsv`) and the run-specific configuration file (`config.yaml`).

### A. The Metadata File (`metadata.tsv`)
This pipeline uses a tab-separated values (`tsv`) file to map raw FASTQ files to their respective biological conditions. This file must be placed directly in your run folder.

#### Format Requirements:
* **Format:** Tab-separated (commas or semicolons are not accepted).
* **Required Columns:**
    * `SAMPLE`: The prefix of your FASTQ files, representing their ID.
    * `CONDITION`: The experimental condition.

#### Example `metadata.tsv`:
```
SAMPLE  CONDITION
sample_1	CTRL
sample_2	CTRL
sample_3	CTRL
sample_4	TREATED
sample_5	TREATED
sample_6	TREATED
```

### B. The Configuration Parameters (`config.yaml`)
The pipeline behavior is controlled through a two-level system. Default parameters are located in `config/config.yaml`, while run-specific parameters can be customized in `runs/your_run/config.yaml`.
Instead of editing the global pipeline defaults in `config/config.yaml`, copy the template to your run directory and modify only the necessary.

```bash
cp config/config.yaml runs/your_run/config.yaml
```

Open your local `runs/your_run/config.yaml` and update the essential paths and reference settings:

``` yaml
run_name: "your_run"           # MANDATORY: must match the folder name in runs/
species: "organism1"           # Must match the folder name in reference_genomes/
input_dir: "DATA"              # Folder containing your FASTQ files inside the run directory
reference_condition: "CTRL"    # The Reference/control group for DESeq2 contrasts. log2FC = condition / reference

reference:
  genome: "genome.fna"
  annotation: "annotation.gff"
  annotation_tab: "annotation.gtf"
```
If `run_name` is empty or different from the run folder name, `run_pipeline.sh` stops with an explicit message before starting.

## 7. ⚡ PIPELINE EXECUTION MODE

The execution of the pipeline is standardized through the wrapper script `run_pipeline.sh`. This script manages environment initialization and automated parameter passing to Snakemake.

### A. Dry-Run
To validate your updated config files, paths, and sample naming conventions without triggering heavy computation, perform a dry-run:
```bash
# General syntax: ./run_pipeline.sh <run_name> <cores> --dry-run
./run_pipeline.sh E_coli_benchmark 4 --dry-run
```

### B. Full Pipeline Run
To launch the actual computation:
```bash
./run_pipeline.sh <run_name> <cores>
```

## 8. 📊 DETAILED OUTPUT ARCHITECTURE

At the end of the execution, all processed files are structured inside your dedicated run directory.

```text
runs/your_run_name/results/
├── QC/                              # FastQC reports of raw reads
├── TRIMMING/                        # fastp output and QC after trimming
│   └── QC/                          # FastQC reports of trimmed reads
├── ALIGNMENT/                       # Coordinate-sorted BAM files and .bai indexes
├── QUANTIFICATION/                  # counts.txt, counts.txt.summary
├── MULTIQC_REPORT/                  # multiqc_report.html
└── DIFF_EXPR/
    ├── rds_files/                   # DESeq2 objects
    ├── tables/                      # <condition>_VS_<control>.csv, significative_genes.xlsx,
    │                                # log2FC_matrix, vsdata_matrix, cluster_assignment
    └── plots/                       # PCA, volcano plots, heatmaps, hierarchical clustering
```

Contrasts are named `<condition>_VS_<control>`. A positive log2FC means higher expression in the condition (e.g. `TREATED`) than in the reference (`CTRL`).

## 9. 🔧 TROUBLESHOOTING NOTES

### A. Automatic Dot Rectification
During data acquisition, R's native `read.delim` automatically converts non-standard characters (e.g., `/`) with dots (`.`) in column names. The script `scripts/Differential_Expression_Analysis.R` handles this behaviour by matching the converted column names using regular expressions. 

```R
correct_pattern <- paste0("^runs\\.", config$run_name, "\\.", config$output_dir, "\\.ALIGNMENT\\.(.*)\\.bam$")
colnames(counts) <- sub(correct_pattern, "\\1", colnames(counts))
```

This guarantees that column identification perfectly matches your `metadata.tsv`sample list.

## 10. 💬 SUPPORT & CONTACT
If you encounter any issues, broken links, or bugs while running **DETECT**, please feel free to:
* Open an **[issue](http://github.com/michaelbianchi7564/detect/issues)** directly on this repository
* Contact me at: `bianchi1994@libero.it` or `bianchimichael1994@gmail.com`

*Note: Benchmark download scripts are currently undergoing maintenance for updated dataset URLs and will be updated in upcoming releases*

## 11. 📜 LICENSE & CITATION
### Copyright & Dual-Licensing Model
**Copyright (c) 2026 Michael Bianchi** (`bianchi1994@libero.it`)

Detect is dual-licensed to accommodate both academic/open-source research and commercial enterprise applications:

1. **Academic & Non-Commercial Use:** Released under the **[GNU Affero General Public License v3.0 (AGPLv3)](LICENSE)**. You are free to run, study, share, and modify this pipeline for research purposes. Any derivative work or network-accessible service using modified code must make its source code available under AGPLv3.
2. **Commercial & Enterprise Use:** Requires a **Commercial License** to exempt your organization from AGPLv3 copyleft and network source-sharing obligations.

For commercial licensing terms, annual/monthly subscription plans, pilot runs, or enterprise consulting, contact: **`bianchi1994@libero.it`**

### Citation
If you use this pipeline architecture, automated wrapper script, or downstream DESeq2 components in your publication or research project, please cite this repository:

* **Bianchi, M.** (2026). *DETECT: Automated and Isolated End-to-End RNA-seq Pipeline using Snakemake and DESeq2*. GitHub Repository: [https://github.com/michaelbianchi7564/detect](https://github.com/michaelbianchi7564/detect)
