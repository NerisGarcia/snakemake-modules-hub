# assembly_qc_filter

Filter assemblies using QUAST and CheckM2 results, and plot those metrics
alongside BUSCO results. This module reads existing reports; it does not run
QUAST, CheckM2 or BUSCO.

## Input

- `sample_file`: one sample ID per line; blank lines and `#` comments are ignored.
- `input_file`: tab-separated sample metadata with unique `id` and `Data_type`
  columns. Each listed sample must have a nonempty `Data_type`. Samples whose
  type is exactly `MAG` are excluded from the QUAST reference population;
  all other types are treated as isolates. At least one isolate is required.
- `quast_dir`: contains `{sample}.quast.transposed_report.tsv`.
- `checkm2_dir`: contains `{sample}/quality_report.tsv`, with a `Name`
  matching the sample ID.
- `busco_dir`: contains `{sample}_busco_full_table.tsv` for **one** BUSCO
  lineage. Select the directory for the desired lineage.

All three reports are required for every listed sample. Missing or malformed
reports stop the workflow rather than passing samples with incomplete data.
If an upstream assembly pipeline summary contains failed samples, remove them
from the list first; this module does not consume that summary.

## Filtering

As in the original QC script, QUAST thresholds are the isolate median plus
or minus `assembly_qc_filter.mad_multiplier` times R's scaled `mad()`; the
lower bound for contigs is zero. They are applied to all samples, including
MAGs. The metrics are contigs, total length, GC, complete predicted unique
genes, and complete and partial predicted genes at 0 bp. Values equal to a
bound pass. A zero MAD yields equal median bounds except for contigs.

CheckM2 completeness must be at least `checkm2_min_completeness`, and
contamination must be at most `checkm2_max_contamination` (percentages).
The example values are not universal recommendations; set them for your
dataset. BUSCO status counts are reported and plotted, **never used to
filter**. Like the original script, BUSCO counts are counts of full-table
rows, so duplicated BUSCO entries may contribute multiple rows.

## Output

Under `out_dir/assembly_qc_filter/`:

- `{dataset_name}_assembly_qc_summary.tsv`: metrics, metadata and `PASS` or
  semicolon-separated failing metrics for every sample.
- `{dataset_name}_assembly_qc_filtering_thresholds.tsv`: isolate medians,
  MADs and applied bounds, including the CheckM2 cutoffs.
- `{dataset_name}.qc_passed.accessions.txt` and
  `{dataset_name}.qc_passed.noMAGs.accessions.txt`: passing sample IDs.
- `{dataset_name}_assembly_qc_plots.pdf`: ranked QUAST, CheckM2 and BUSCO
  plots colored by isolate/MAG and shaped by overall pass/fail. Red lines
  show applied filtering bounds; BUSCO has none.

## Usage

Edit [config.yaml](config.yaml), then run from the project directory:

```bash
snakemake --snakefile modules/02_assembly/assembly_qc_filter/Snakefile \
  --configfile modules/02_assembly/assembly_qc_filter/config.yaml \
  --use-conda --cores 1
```

The Conda environment is defined in [environment.yaml](environment.yaml).
Paths are relative to the Snakemake working directory. When imported as a
Snakemake module, pass the same configuration keys.
