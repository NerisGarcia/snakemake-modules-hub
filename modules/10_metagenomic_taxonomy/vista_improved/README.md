# VISTA Module

This module runs VISTA (Vaginal community state type analysis) on VIRGO2 compiled results to perform metagenomic community state type (mgCST) analysis.

## Inputs

- `virgo2_summary_file`: Path to the VIRGO2 summary output file (e.g., `dataset.summary.NR.txt`)

## Outputs

- `{dataset}/VISTA.log`: Log file indicating successful completion
- `norm_counts_genes_{dataset}.csv`: Normalized gene counts
- `norm_counts_mgSs_mgCST_{dataset}.csv`: Normalized mgCST counts
- `relabund_w_mgCSTs_{dataset}.csv`: Relative abundance with mgCSTs
- `mgCST_heatmap_{dataset}.pdf`: Heatmap visualization
- Other VISTA analysis outputs

## Configuration

Required config parameters:
- `virgo2_summary_file`: Path to VIRGO2 summary.NR.txt file
- `out_dir`: Output directory
- `dataset_name`: Name of the dataset

## Dependencies

- R environment with necessary packages (ggplot2, reshape2, gridExtra, etc.)
- run_VISTA.R script in the working directory
