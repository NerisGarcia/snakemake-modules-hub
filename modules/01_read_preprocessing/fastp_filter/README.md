# fastp_filter

Quality control and filtering module for fastq files using fastp. This module performs both QC assessment and read filtering.

`sample_file` lists sample IDs. Paired inputs are found beneath `input_dir` using `pairend_extension_pattern` (`{read}` is 1 or 2) and `input_extension`. Filtering flags are configured in `fastp.extra_args`; there are no additional fixed filtering flags.

`out_dir/fastp_filter` contains `{sample}.fastp_filter.R1{input_extension}` and `{sample}.fastp_filter.R2{input_extension}`, a combined `{sample}.fastp_filter.unpaired{input_extension}`, and JSON, HTML, and TSV reports. The intermediate unpaired R1/R2 files are managed as temporary outputs.

For raw QC comparison, pair this with `fastp_qc` module.

``` bash
snakemake --snakefile modules/01_read_preprocessing/fastp_filter/Snakefile \
  --configfile modules/01_read_preprocessing/fastp_filter/config.yaml --use-conda --cores 8
```