#!/usr/bin/env python3
"""Tiny, offline CLI contract tests; standard library and R only."""

import csv
import hashlib
import io
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "run_hrd.sh"
FIELDS = ["SampleID", "Chromosome", "Start_position", "End_position", "total_cn", "A_cn", "B_cn"]


class HrdCliTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="hrd cli ")
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        with (ROOT / "tests/fixtures/scarhrd-upstream/test2.txt").open() as handle:
            self.rows = list(csv.DictReader(handle, delimiter="\t"))
        # Documented test-only derivative, same changes as test-hrd.R.
        del self.rows[166]
        for row in self.rows:
            if row["Chromosome"] == "chr7" and row["Start_position"] == "95971510":
                row["Start_position"] = "95971511"
        self.input = self.work / "segments with spaces.tsv"
        self.write(self.input, self.rows)

    def write(self, path, rows, fields=FIELDS):
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    def run_cli(self, *args, success=True, default=True, env=None):
        command = [str(RUNNER)]
        if default:
            command += ["--input", str(self.input), "--format", "generic", "--assembly", "hg38"]
        command += list(map(str, args))
        result = subprocess.run(command, cwd=self.work, capture_output=True, text=True, timeout=15, env=env)
        self.assertEqual(result.returncode == 0, success, result.stdout + result.stderr)
        return result

    def parsed(self, result):
        return list(csv.DictReader(io.StringIO(result.stdout), delimiter="\t"))

    def test_help_and_argument_errors(self):
        self.assertIn("Segment-only", self.run_cli("--help", default=False).stdout)
        for args, text in [([], "--input is required"), (["--input"], "missing value"),
                           (["--bogus"], "unknown argument"),
                           (["--input", "x", "--input", "y"], "duplicate argument")]:
            with self.subTest(args=args):
                self.assertIn(text, self.run_cli(*args, default=False, success=False).stderr)
        self.assertIn("--force requires", self.run_cli("--force", success=False).stderr)

    def test_generic_stdout_and_provenance(self):
        result = self.run_cli()
        row = self.parsed(result)[0]
        self.assertEqual([row[k] for k in ["HRD_LOH", "TAI", "LST", "HRD_sum"]], ["25", "35", "33", "93"])
        self.assertEqual(row["scope"], "all_autosomes")
        self.assertEqual(row["assembly"], "grch38")
        self.assertEqual(row["input_md5"], hashlib.md5(self.input.read_bytes()).hexdigest())
        self.assertEqual(row["engine_md5"], hashlib.md5((ROOT / "src/hrd/hrd.R").read_bytes()).hexdigest())
        self.assertEqual(self.run_cli().stdout, result.stdout)

    def test_sequenza_adapter_and_required_sample(self):
        mapping = dict(zip(["chromosome", "start.pos", "end.pos", "CNt", "A", "B"], FIELDS[1:]))
        rows = [{new: row[old] for new, old in mapping.items()} for row in self.rows]
        self.write(self.input, rows, list(mapping))
        args = ["--input", self.input, "--format", "sequenza", "--assembly", "hg38"]
        self.assertIn("sample_id", self.run_cli(*args, default=False, success=False).stderr)
        row = self.parsed(self.run_cli(*args, "--sample-id", "case ; $(not executed)", default=False))[0]
        self.assertEqual(row["SampleID"], "case ; $(not executed)")
        self.assertEqual(row["HRD_sum"], "93")
        self.assertEqual(row["input_format"], "sequenza")

    def test_multi_sample_and_quoted_identifiers(self):
        second = []
        for original in self.rows:
            row = dict(original, SampleID='sample "two"', total_cn="2", A_cn="1", B_cn="1")
            second.append(row)
        self.write(self.input, self.rows + second)
        result = {r["SampleID"]: r for r in self.parsed(self.run_cli())}
        self.assertEqual(result['sample "two"']["HRD_sum"], "0")
        self.assertEqual(result["SamplePatient1"]["HRD_sum"], "93")

    def test_no_addon_libraries_or_default_packages_needed(self):
        env = dict(os.environ, R_LIBS_USER=str(self.work / "absent"), R_LIBS_SITE="",
                   R_DEFAULT_PACKAGES="base")
        self.assertEqual(self.parsed(self.run_cli(env=env))[0]["HRD_sum"], "93")

    def test_output_force_and_failed_run_preserves_previous_result(self):
        output = self.work / "scores.tsv"
        self.run_cli("--output", output)
        before = output.read_bytes()
        self.assertIn("already exists", self.run_cli("--output", output, success=False).stderr)
        self.run_cli("--output", output, "--force")
        self.assertEqual(output.read_bytes(), before)
        self.rows[0]["total_cn"] = "100"
        self.write(self.input, self.rows)
        self.assertIn("total_cn must equal", self.run_cli("--output", output, "--force", success=False).stderr)
        self.assertEqual(output.read_bytes(), before)
        self.assertEqual(list(self.work.glob(".scores.tsv.*")), [])

    def test_invalid_input_never_commits_new_output(self):
        self.rows[0]["B_cn"] = "NA"
        self.write(self.input, self.rows)
        output = self.work / "scores.tsv"
        self.run_cli("--output", output, success=False)
        self.assertFalse(output.exists())

    def test_competing_writers_cannot_replace_without_force(self):
        output = self.work / "race.tsv"
        command = [str(RUNNER), "--input", str(self.input), "--format", "generic",
                   "--assembly", "hg38", "--output", str(output)]
        children = [subprocess.Popen(command, cwd=self.work, stdout=subprocess.PIPE,
                                     stderr=subprocess.PIPE, text=True) for _ in range(2)]
        for child in children:
            try:
                child.communicate(timeout=15)
            except subprocess.TimeoutExpired:
                child.kill()
                child.communicate()
                self.fail("HRD writer timed out")
        self.assertEqual(sorted(child.returncode for child in children), [0, 1])
        with output.open() as handle:
            self.assertEqual(list(csv.DictReader(handle, delimiter="\t"))[0]["HRD_sum"], "93")
        self.assertEqual(list(self.work.glob(".race.tsv.*")), [])

    def test_protect_input_symlinks_and_directories(self):
        original = self.input.read_bytes()
        self.assertIn("overwrite input", self.run_cli("--output", self.input, "--force", success=False).stderr)
        alias = self.work / "link.tsv"
        alias.symlink_to(self.input)
        self.assertIn("symlink", self.run_cli("--output", alias, "--force", success=False).stderr)
        self.assertIn("directory", self.run_cli("--output", self.work, "--force", success=False).stderr)
        self.assertEqual(self.input.read_bytes(), original)

    def test_missing_output_parent(self):
        self.run_cli("--output", self.work / "absent" / "scores.tsv", success=False)
        self.assertFalse((self.work / "absent").exists())

    def test_partial_scores_require_explicit_opt_in(self):
        self.write(self.input, [r for r in self.rows if r["Chromosome"] == "chr1"])
        self.assertIn("missing autosomes", self.run_cli(success=False).stderr)
        result = self.run_cli("--allow-partial")
        self.assertIn("not a genome-wide", result.stderr)
        row = self.parsed(result)[0]
        self.assertEqual(row["scope"], "partial_autosomes")
        self.assertEqual(row["n_autosomes"], "1")
        self.assertEqual(len(row["missing_autosomes"].split(",")), 21)

    def test_bed_conversion(self):
        for row in self.rows:
            row["Start_position"] = str(int(row["Start_position"]) - 1)
        self.write(self.input, self.rows)
        result = self.parsed(self.run_cli("--coordinates", "0-based-half-open"))[0]
        self.assertEqual(result["HRD_sum"], "93")
        self.assertEqual(result["input_coordinates"], "0-based-half-open")

    def test_assembly_is_required_and_never_guessed(self):
        self.assertIn("--assembly is required", self.run_cli("--input", self.input, "--format", "generic",
                                                           default=False, success=False).stderr)
        self.assertIn("assembly must", self.run_cli("--input", self.input, "--format", "generic",
                                                     "--assembly", "mouse", default=False, success=False).stderr)

    def test_rectangular_input_and_named_columns(self):
        for content, message in [
            ("a\tb\n1\t2\n", "missing columns"),
            ("a\tb\n1\t2\t3\n", "rectangular TSV"),
            ("a\tb\n1\n", "rectangular TSV"),
            ("a\tb\n", "rectangular TSV"),
            ("a\tb\n1\t2\n\n", "rectangular TSV"),
        ]:
            with self.subTest(content=content):
                self.input.write_text(content)
                self.assertIn(message, self.run_cli(success=False).stderr)

    def test_generic_id_cannot_be_silently_overridden(self):
        self.assertIn("only for sequenza", self.run_cli("--sample-id", "new", success=False).stderr)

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
        # Execute the actual embedded prefit check, without CNV fitting or
        # pretending this is an end-to-end production pipeline test.
        runner = (ROOT / "run_sequenza_redesign.sh").read_text()
        gate = runner.split("# Refuse chromosome-restricted runs", 1)[1]
        code = gate.split("<<'RS'\n", 1)[1].split("\nRS\n", 1)[0]
        manifest = self.work / "partitions.tsv"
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
                self.write(manifest, changed, fields)
                result = subprocess.run(["Rscript", "--vanilla", "-", str(manifest)], input=code,
                                        capture_output=True, text=True, timeout=15)
                self.assertEqual(result.returncode == 0, case == "complete", result.stderr)
                if case != "complete":
                    self.assertIn("missing: chr1", result.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
