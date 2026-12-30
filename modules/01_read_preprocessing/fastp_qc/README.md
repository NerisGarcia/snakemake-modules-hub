# fastp_qc

Quality control module for fastq files using fastp. This module performs quality assessment **without filtering** (or minimal filtering). It's used to generate QC reports on raw or intermediate reads.

`sample_file` lists sample IDs. Paired inputs are found beneath `input_dir` using `pairend_extension_pattern` (`{read}` is 1 or 2) and `input_extension`. Filtering flags in `fastp.extra_args` should be minimal (e.g., adapter detection only); no aggressive filtering is applied.

`out_dir/fastp_qc` contains `{sample}.fastp_qc.R1{input_extension}` and `{sample}.fastp_qc.R2{input_extension}`, a combined `{sample}.fastp_qc.unpaired{input_extension}`, and JSON, HTML, and TSV reports. The intermediate unpaired R1/R2 files are managed as temporary outputs.

For comparison with filtered reads, pair this with `fastp_filter` module.

``` bash
snakemake --snakefile modules/01_read_preprocessing/fastp_qc/Snakefile \
  --configfile modules/01_read_preprocessing/fastp_qc/config.yaml --use-conda --cores 8
```