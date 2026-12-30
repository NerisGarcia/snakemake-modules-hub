# VALENCIA CST Module

This module performs Vaginal Lactobacillus Community State Type (CST) classification using VALENCIA on VIRGO2 relative abundance data.

## Inputs

- `virgo2_relabund_file`: Path to the VIRGO2 relative abundance CSV file (e.g., `dataset.relAbund.csv`)

## Outputs

- `{dataset}.VALENCIA.CST.csv`: CST classification results for each sample
- `{dataset}.VALENCIA.CST.plot.pdf`: Visualization plot of CST results

## Configuration

Required config parameters:
- `virgo2_relabund_file`: Path to VIRGO2 relAbund.csv file
- `out_dir`: Output directory
- `dataset_name`: Name of the dataset
- `speciateIT_valencia_ref` (optional): Path to VALENCIA reference file (uses bundled default if not provided)
- `valencia_script` (optional): Path to Valencia_v1.2.py script (uses bundled default if not provided)

## Functionality

The module performs the following steps:

1. **correct_virgo_taxa_names**: Corrects taxonomy names in the VIRGO2 relative abundance file
   - Adds `sampleID` header if missing
   - Converts `Candidatus_Lachnocurva_vaginae` to `Ca_Lachnocurva_vaginae`

2. **run_valencia**: Runs VALENCIA classification
   - Classifies samples into CST groups
   - Generates metagenome-level predictions
   - Produces PDF visualization

## Dependencies

- Python >= 3.8
- scipy, numpy, pandas
- Valencia_v1.2.py script
- VALENCIA reference database
