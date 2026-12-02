# BUSCO

List one sample ID per line in `sample_file`. Inputs are selected from
`input_dir` using `{sample}{input_extension}`. Set `busco_lineage_path` to
the directory of a complete, already-downloaded lineage dataset, and set
`threads` in the config. For example:

```yaml
busco_lineage_path: /path/to/lineages/bacteria_odb12.2
```

BUSCO runs offline and does not download or update datasets. Download the
dataset beforehand, and do not modify it while jobs are running. Relative
paths are resolved from the Snakemake working directory. The short summary
and full table for each sample are written under
`out_dir/BUSCO/<lineage-directory-name>`.

```bash
snakemake --snakefile modules/02_assembly/busco/Snakefile \
  --configfile modules/02_assembly/busco/config.yaml --use-conda --cores 8
```
