# Metagenomics VIRGO2 to CST Workflow

## Overview

This workflow processes metagenomic fastq data through quality control, contamination removal, taxonomic profiling, and community state type (CST) classification.

## Pipeline Steps

```
Raw Fastq Files
    ↓
[fastp] → Quality Control & Trimming
    ↓
[cleanifier] → Remove Human Contamination
    ↓
[VIRGO2] → Viral/Host Detection & Taxonomic Mapping
    ├─→ Mapping (01_map)
    ├─→ Compilation (02_compile)
    └─→ Taxonomy (03_taxonomy)
    ↓
[VALENCIA] → CST Classification
    ↓
[VISTA] → Community State Type Analysis
    ↓
Final Results
```

## Modules

The workflow uses 5 reusable Snakemake modules:

| Module | Purpose | Input | Output |
|--------|---------|-------|--------|
| **fastp** | Quality control and trimming | Raw fastq files | Trimmed sequences |
| **cleanifier** | Human contamination removal | Trimmed sequences | Cleaned sequences |
| **virgo2** | Viral/host detection & taxonomy | Cleaned sequences | Relative abundance |
| **valencia_cst** | CST classification | VIRGO2 relative abundance | CST assignments |
| **vista_improved** | Community analysis | VIRGO2 summary | mgCST results |

## Quick Start

### Prerequisites

1. Conda environment with Snakemake:
```bash
conda activate snakemake
```

2. Sample list file (one sample per line):
```
sample1
sample2
sample3
```

3. Input fastq files in the format:
```
raw_data/sample1.R1.fq.gz
raw_data/sample1.R2.fq.gz
...
```

### Running the Workflow

```bash
# Navigate to workflow directory
cd /local/scratch/neris/snakemake-modules-hub/workflows/10_mg_fastq2CST_VIRGO2

# Edit config.yml with your paths
nano config.yml

# Run with Snakemake
snakemake --configfile config.yml --cores 16 --use-conda

# Dry-run to check before execution
snakemake --dry-run --configfile config.yml
```

## Configuration

Edit `config.yml` to set:

```yaml
# Input/Output
sample_file: data/samples.list
input_dir: data/raw_data
out_dir: results

# Parameters
fastp_min_length: 55
pairend_extension_pattern: .R{read}.fq.gz

# Databases
cleanifyer_index: path/to/cleanifier_index
speciateIT_valencia_ref: VALENCIA2_CST_centroids.csv

# Resources
threads: 16
fastp_threads: 8
cleanifier_threads: 16
virgo2_threads: 16
```

## Output Structure

```
results/
├── fastp/              # FastP QC reports
│   ├── sample1_report.json
│   ├── sample1_report.html
│   └── ...
├── cleanifier/         # Cleaned sequences
│   ├── sample1.cleanifier.R1.fastq.gz
│   ├── sample1.cleanifier.R2.fastq.gz
│   └── qc/
│       └── sample1.cleanifier.seqkit_stats.txt
├── VIRGO2/             # VIRGO2 results
│   ├── 01_map/         # Mapping results
│   │   └── sample*.VOG_counts.out
│   ├── 02_compile/     # Compiled results
│   │   └── dataset.summary.NR.txt
│   └── 03_taxonomy/    # Taxonomic profiles
│       ├── dataset.relAbund.csv
│       └── dataset.readCount.csv
├── VALENCIA/           # CST classification
│   └── dataset.VALENCIA.CST.csv
└── VISTA/              # Community analysis
    ├── VISTA.log
    ├── norm_counts_genes_*.csv
    ├── mgCST_heatmap_*.pdf
    └── ...
```

## Key Output Files

- **`dataset.VALENCIA.CST.csv`**: CST assignments for each sample
- **`dataset.relAbund.csv`**: Relative abundance matrix (VIRGO2)
- **`dataset.readCount.csv`**: Read count matrix (VIRGO2)
- **`VISTA.log`**: Indicator of successful VISTA completion
- **FastP reports**: HTML quality control reports per sample

## Advanced Usage

### Running Individual Modules

You can run specific modules independently:

```bash
# Run only FastP QC
snakemake fastp_all --configfile config.yml

# Run only contamination removal
snakemake cleanifier_all --configfile config.yml

# Run only VIRGO2
snakemake virgo2_all --configfile config.yml

# Run only CST classification
snakemake valencia_all --configfile config.yml

# Run only VISTA analysis
snakemake vista_all --configfile config.yml
```

### Troubleshooting

**Issue:** Module not found
- Ensure relative paths in module imports are correct from your location

**Issue:** Missing input files
- Check config.yml paths point to actual files
- Verify sample_file exists and contains valid sample names

**Issue:** Conda environment errors
- Ensure Snakemake uses `--use-conda` flag
- Check internet connection for downloading packages

## Citations

- FastP: Chen et al., 2018
- VIRGO2: Custom implementation
- VALENCIA: Ravel et al., 2011
- VISTA: Custom implementation

## Module Documentation

For detailed module documentation:
- See [MODULES_QUICK_REFERENCE.md](../../MODULES_QUICK_REFERENCE.md)
- See [REFACTORING_SUMMARY.md](../../REFACTORING_SUMMARY.md)
