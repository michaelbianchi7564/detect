# Changelog

All notable changes to the **DETECT** pipeline will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## [Unreleased]

### Planned for future releases:
- **Dynamic FASTQ input Discovery:** Support for flexible sample naming suffixes (`_1`/`_2`, `_R1`/`_R2`) and configurable trimming bypass (`skip_trimming: true`).
- **Config Sync Protection:** Automated `config.yaml` replication check within `run_pipeline.sh` to prevent accidental overwrites.
- **DAG & Report Visualization:** Automatic generation of Snakemake HTML execution reports and rule graph exports (`dag.pdf`).
- **Container Support:** Docker and Singularity container support (`v1.2.0`).
- **Metrics Integration:** Picard `CollectRnaSeqMetrics` integration (`v1.2.0`).

---

## [1.1.2] - 2026-12-28

### Fixed
- **Helper Functions Packaging:** `scripts/utils.py` did not include the fixes announced in earlier releases.
- **log2FC Heatmap:** `heatmap_conditions_log2FC.pdf` used the previous contrast direction (reference / condition) and column labels. It now follows the same orientation as the result tables and volcano plots (`condition / reference`, e.g. `TREATED_VS_CTRL`).

### Known Issues
- **log2FC Heatmap Scale:** The log2FC heatmap uses shrunken values and a colour scale not centred at zero; planned for `v1.2.0`.

---

## [1.1.1] - 2026-11-22

### Fixed
- **featureCounts Paired-End Handling:** Removed redundant hard-coded paired-end flags to ensure clean and correct argument generation directly from the configuration file.
- **DESeq2 Multithreading:** Explicitly passed configured thread counts to the `differential_exp` execution environment, enabling parallel processing in DESeq2.
- **Run Name Validation:** Added early validation in the wrapper and Snakefile when `run_name` is missing, empty, or mismatched with the run directory, reporting a clear error message instead of failing later on wrong paths.
- **Heatmap Formatting:** Fixed `heatmap_conditions_vst.pdf` file naming and A4 page sizing to match the other heatmaps.
- **Volcano Plots Options:** Fixed the Log2FC option handling on volcano plots while keeping raw log2FC values in result tables and matrices.
- **Contrast Standardization:** Differential expression contrasts are now computed as `condition vs control` (e.g. `TREATED_VS_CTRL`). log2FC signs are reversed compared with v1.1.0 and earlier, and per-comparison outputs (tables, sheets, matrix columns, volcano plots) are named accordingly.

### Known Issues
- **MultiQC Coverage:** Currently limited to `Picard` metrics; `FastQC`, `fastp`, and `featureCounts` integration is planned for `v1.2.0`

---

## [1.1.0] - 2026-11-01

### Added
- **MultiQC Integration:** Added a new `multiqc` rule generating a single interactive HTML report (`MULTIQC_REPORT/multiqc_report.html`) summarizing QC and alignment metrics, included in `rule all`.
- **featureCounts Log Redirection:** Correction of shell logic to capture execution logs (`2> featureCounts.log`)

### Changed
- **License Governance:** Officially migrated repository license from GPLv3 to **AGPLv3** (`AGPL-3.0-or-later`) to close cloud execution loopholes and enforce proper commercial licensing for enterprise R&D.
- **Repository Metadata:** Updated `README.md` and `CITATION.cff` to reflect the personal IP authorship, personal contact channels, and AGPLv3/Commercial dual-licensing structure.
- **Wrapper Script:** Shared snakemake arguments are now defined once in `run_pipeline.sh`, and the Snakemake output is also logged to a temporary file for error detection.

### Fixed
- **Pipeline Execution Lock:** Resolved Snakemake execution locking behavior to ensure recovery and prevent file locks after interrupted runs.
- **Interrupted Run Recovery:** Added `--rerun-incomplete` to regenerate incomplete files after an abrupt interruption.
- **fastq Extra Parameters:** Fixed `dict_to_cli` emitting a literal `--extra` option and duplicating the `--extra` flags, which made fastp fail.

---

## [1.0.0] - 2026-07-25

### Added
- Initial release of DETECT pipeline.
- Core Snakemake rules for FASTQ quality control (`fastp`), genome alignment (`HISAT2`), read counting (`featureCounts`), and differential expression analysis (`DESeq2`).
- Automated heatmap generation and gene clustering script in R.
