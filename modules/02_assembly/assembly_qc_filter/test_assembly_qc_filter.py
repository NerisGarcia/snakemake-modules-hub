"""End-to-end tests for assembly QC filtering."""

import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[3]
SNAKEMAKE = shutil.which("snakemake")
RSCRIPT = shutil.which("Rscript")


@unittest.skipUnless(SNAKEMAKE and RSCRIPT, "Snakemake and Rscript are required")
class AssemblyQcFilterTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        (self.root / "samples.txt").write_text("a\nb\nc\nm\n")
        (self.root / "metadata.tsv").write_text(
            "id\tData_type\na\tIsolate\nb\tIsolate\nc\tIsolate\nm\tMAG\n"
        )
        self.quast = self.root / "quast"
        self.checkm = self.root / "checkm"
        self.busco = self.root / "busco" / "bacteria_odb12"
        self.quast.mkdir()
        self.busco.mkdir(parents=True)
        for sample, contigs, completeness, contamination in (
            ("a", 10, 90, 5),
            ("b", 12, 89.99, 110),
            ("c", 14, 100, 5.01),
            ("m", 16, 100, 0),
        ):
            (self.quast / f"{sample}.quast.transposed_report.tsv").write_text(
                "Assembly\t# contigs\tTotal length\tGC (%)\t"
                "# predicted genes (unique)\t# predicted genes (>= 0 bp)\n"
                f"{sample}\t{contigs}\t1000\t40\t100\t98 + 2 part\n"
            )
            (self.checkm / sample).mkdir(parents=True)
            (self.checkm / sample / "quality_report.tsv").write_text(
                "Name\tCompleteness\tContamination\n"
                f"{sample}\t{completeness}\t{contamination}\n"
            )
            (self.busco / f"{sample}_busco_full_table.tsv").write_text(
                "# lineage bacteria_odb12\n# Busco id\tStatus\n"
                "gene1\tMissing\ngene2\tMissing\n"
            )
        self.config = {
            "dataset_name": "example",
            "sample_file": str(self.root / "samples.txt"),
            "input_file": str(self.root / "metadata.tsv"),
            "quast_dir": str(self.quast),
            "checkm2_dir": str(self.checkm),
            "busco_dir": str(self.busco),
            "out_dir": str(self.root / "out"),
            "assembly_qc_filter": {
                "mad_multiplier": 1,
                "checkm2_min_completeness": 90,
                "checkm2_max_contamination": 5,
            },
        }

    def run_workflow(self):
        configfile = self.root / "config.json"
        configfile.write_text(json.dumps(self.config))
        return subprocess.run(
            [SNAKEMAKE, "--snakefile",
             str(ROOT / "modules/02_assembly/assembly_qc_filter/Snakefile"),
             "--configfile", str(configfile), "--directory", str(self.root),
             "--cores", "1"],
            capture_output=True, text=True,
        )

    def test_isolate_mad_checkm_bounds_and_busco_plot_only(self):
        result = self.run_workflow()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        output = self.root / "out/assembly_qc_filter"
        with (output / "example_assembly_qc_summary.tsv").open() as handle:
            rows = {row["Assembly"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(rows["a"]["assembly_flags"], "PASS")
        self.assertEqual(rows["a"]["BUSCO_Missing"], "2")
        self.assertEqual(
            rows["b"]["assembly_flags"], "CheckM2_Completeness; CheckM2_Contamination"
        )
        self.assertEqual(rows["c"]["assembly_flags"], "CheckM2_Contamination")
        self.assertEqual(rows["m"]["assembly_flags"], "contigs")
        self.assertEqual((output / "example.qc_passed.accessions.txt").read_text(), "a\n")
        self.assertEqual((output / "example.qc_passed.noMAGs.accessions.txt").read_text(), "a\n")
        with (output / "example_assembly_qc_filtering_thresholds.tsv").open() as handle:
            thresholds = {row["metric"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(float(thresholds["contigs"]["median"]), 12)
        self.assertAlmostEqual(float(thresholds["contigs"]["upper_threshold"]), 14.9652)
        self.assertEqual(float(thresholds["contigs"]["lower_threshold"]), 0)
        self.assertNotIn("BUSCO_Missing", thresholds)
        self.assertGreater((output / "example_assembly_qc_plots.pdf").stat().st_size, 0)

    def test_missing_and_invalid_reports_fail(self):
        (self.busco / "m_busco_full_table.tsv").unlink()
        result = self.run_workflow()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("m_busco_full_table.tsv", result.stdout + result.stderr)
        (self.busco / "m_busco_full_table.tsv").write_text("gene\tComplete\n")
        (self.checkm / "a/quality_report.tsv").write_text(
            "Name\tCompleteness\tContamination\na\tNA\t0\n"
        )
        result = self.run_workflow()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Invalid Completeness", result.stdout + result.stderr)

    def test_configured_multiplier_changes_quast_filtering(self):
        self.config["assembly_qc_filter"]["mad_multiplier"] = 3.5
        result = self.run_workflow()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        output = self.root / "out/assembly_qc_filter"
        self.assertEqual(
            (output / "example.qc_passed.accessions.txt").read_text(), "a\nm\n"
        )
        self.assertEqual(
            (output / "example.qc_passed.noMAGs.accessions.txt").read_text(), "a\n"
        )
