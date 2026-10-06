#!/usr/bin/env python3
"""Checkout wrapper and production prefit gates, not full CNV pipeline runs."""

import csv
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


class HrdPipelineTests(unittest.TestCase):
    def test_pipeline_flag_is_optional_and_recognized(self):
        help_result = subprocess.run([str(ROOT / "run_sequenza_redesign.sh"), "--help"],
                                     capture_output=True, text=True, timeout=10)
        self.assertEqual(help_result.returncode, 0)
        self.assertIn("--hrd", help_result.stdout)
        result = subprocess.run([str(ROOT / "run_sequenza_redesign.sh"), "--hrd", "--no-memory-limit"],
                                capture_output=True, text=True, timeout=10)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--sex is required", result.stderr)

    def test_actual_pipeline_prefit_autosome_gate(self):
        # Execute the actual embedded prefit check without CNV fitting.
        runner = (ROOT / "run_sequenza_redesign.sh").read_text()
        gate = runner.split("# Refuse chromosome-restricted runs", 1)[1]
        code = gate.split("<<'RS'\n", 1)[1].split("\nRS\n", 1)[0]
        with tempfile.TemporaryDirectory(prefix="hrd pipeline ") as directory:
            manifest = Path(directory) / "partitions.tsv"
            fields = ["chromosome", "selected", "analyzable", "data_rows"]
            rows = [dict(chromosome=f"chr{i}", selected="TRUE", analyzable="TRUE", data_rows="1")
                    for i in range(1, 23)]
            for case in ["complete", "missing", "unselected", "unanalyzable", "empty"]:
                with self.subTest(case=case):
                    changed = [dict(row) for row in rows]
                    if case == "missing":
                        changed = changed[1:]
                    elif case == "unselected":
                        changed[0]["selected"] = "FALSE"
                    elif case == "unanalyzable":
                        changed[0]["analyzable"] = "FALSE"
                    elif case == "empty":
                        changed[0]["data_rows"] = "0"
                    with manifest.open("w", newline="") as handle:
                        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
                        writer.writeheader()
                        writer.writerows(changed)
                    result = subprocess.run(["Rscript", "--vanilla", "-", str(manifest)], input=code,
                                            capture_output=True, text=True, timeout=15)
                    self.assertEqual(result.returncode == 0, case == "complete", result.stderr)
                    if case != "complete":
                        self.assertIn("missing: chr1", result.stderr)

    def test_missing_package_is_reported_before_preprocessing(self):
        runner = (ROOT / "run_sequenza_redesign.sh").read_text()
        self.assertLess(runner.index('"${script_dir}/run_hrd.sh" --version'),
                        runner.index("# sequenza_core preprocessing"))
        with tempfile.TemporaryDirectory(prefix="hrd empty library ") as library:
            env = dict(os.environ, SCARHRD_R_LIB=library)
            result = subprocess.run([str(ROOT / "run_hrd.sh"), "--version"],
                                    capture_output=True, text=True, timeout=15, env=env)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("scarHRDcore is not installed", result.stderr)
            self.assertIn("install_hrd.sh", result.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
