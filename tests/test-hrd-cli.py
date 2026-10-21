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


# Explicit installed artifacts, so this suite can be copied and run without a checkout.
RUNNER = Path(os.environ["SCARHRD_TEST_RUNNER"]).resolve()
FIXTURES = Path(os.environ["SCARHRD_TEST_FIXTURES"]).resolve()
ENGINE_MD5 = "e8ca2468bce1f1ea6ea83b64f1c884b3"
FIELDS = ["SampleID", "Chromosome", "Start_position", "End_position", "total_cn", "A_cn", "B_cn"]
ASCAT_FIELDS = ["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"]


def ascat_rows(rows):
    mapping = dict(zip(ASCAT_FIELDS, FIELDS[:4] + FIELDS[5:]))
    return [{new: row[old] for new, old in mapping.items()} for row in rows]


class HrdCliTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="hrd cli ")
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        with (FIXTURES / "test2.txt").open() as handle:
            self.rows = list(csv.DictReader(handle, delimiter="\t"))
        # Documented test-only derivative, same changes as package tests/scoring.R.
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
        help_text = self.run_cli("--help", default=False).stdout
        self.assertIn("Segment-only", help_text)
        self.assertIn("generic|sequenza|ascat", help_text)
        for args, text in [([], "--input is required"), (["--input"], "missing value"),
                           (["--bogus"], "unknown argument"),
                           (["--input", "x", "--input", "y"], "duplicate argument")]:
            with self.subTest(args=args):
                self.assertIn(text, self.run_cli(*args, default=False, success=False).stderr)
        self.assertIn("--force requires", self.run_cli("--force", success=False).stderr)

    def test_version(self):
        result = self.run_cli("--version", default=False)
        self.assertRegex(result.stdout.strip(), r"^scarHRDcore [0-9]+(?:[.-][0-9]+)*$")
        self.assertEqual(result.stderr, "")

    def test_generic_stdout_and_provenance(self):
        result = self.run_cli()
        row = self.parsed(result)[0]
        self.assertEqual([row[k] for k in ["HRD_LOH", "TAI", "LST", "HRD_sum"]], ["25", "35", "33", "93"])
        self.assertEqual(row["scope"], "all_autosomes")
        self.assertEqual(row["assembly"], "grch38")
        self.assertEqual(row["input_md5"], hashlib.md5(self.input.read_bytes()).hexdigest())
        self.assertEqual(row["engine_md5"], ENGINE_MD5)
        self.assertEqual(row["package_version"], self.run_cli("--version", default=False).stdout.split()[1])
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

    def test_ascat_matches_generic_and_preserves_sample_ids_and_provenance(self):
        rows = [dict(row, SampleID="001") for row in self.rows]
        rows += [dict(row, SampleID='sample "two"', total_cn="2", A_cn="1", B_cn="1")
                 for row in self.rows]
        rows += [dict(rows[0], Chromosome="23", Start_position="1", End_position="1000",
                      total_cn="NA", A_cn="NA", B_cn="NA")]
        source = self.work / "case.segments.txt"
        # Reordered columns and extra raw estimates must not affect named mapping.
        ascat = [dict(row, nAraw="0.5", Ploidy="99") for row in ascat_rows(rows)]
        self.write(source, ascat, list(reversed(ASCAT_FIELDS)) + ["nAraw", "Ploidy"])
        self.write(self.input, rows)
        before = source.read_bytes()
        for assembly in ["hg38", "hg19"]:
            with self.subTest(assembly=assembly):
                expected = self.parsed(self.run_cli("--input", self.input, "--format", "generic",
                                                   "--assembly", assembly, default=False))
                result = self.parsed(self.run_cli("--input", source, "--format", "ascat",
                                                 "--assembly", assembly, default=False))
                self.assertEqual([row["SampleID"] for row in result], ["001", 'sample "two"'])
                for actual, generic in zip(result, expected):
                    self.assertEqual(actual["input_format"], "ascat")
                    self.assertEqual(actual["input_md5"], hashlib.md5(before).hexdigest())
                    self.assertEqual({k: v for k, v in actual.items() if k not in ["input_format", "input_md5"]},
                                     {k: v for k, v in generic.items() if k not in ["input_format", "input_md5"]})
        self.assertEqual(source.read_bytes(), before)

    def test_ascat_requires_named_columns_and_its_own_sample_ids(self):
        rows = ascat_rows(self.rows)
        self.write(self.input, rows, ASCAT_FIELDS)
        args = ["--input", self.input, "--format", "ascat", "--assembly", "hg38"]
        self.assertIn("only for sequenza", self.run_cli(*args, "--sample-id", "override",
                                                       default=False, success=False).stderr)
        for fields, message in [(ASCAT_FIELDS[:-1], "missing columns: nMinor"),
                                (ASCAT_FIELDS + ["nMajor"], "duplicate column")]:
            self.write(self.input, rows, fields)
            self.assertIn(message, self.run_cli(*args, default=False, success=False).stderr)
        self.write(self.input, [{"AberrantCellFraction": "0.7", "Ploidy": "2"}],
                   ["AberrantCellFraction", "Ploidy"])
        self.assertIn("missing columns", self.run_cli(*args, default=False, success=False).stderr)

    def test_ascat_invalid_calls_preserve_output_without_rounding_or_imputation(self):
        rows = ascat_rows(self.rows)
        output = self.work / "ascat-scores.tsv"
        args = ["--input", self.input, "--format", "ascat", "--assembly", "hg38", "--output", output]
        self.write(self.input, rows, ASCAT_FIELDS)
        self.run_cli(*args, default=False)
        before = output.read_bytes()
        for changes in [{"nMinor": "NA"}, {"nMajor": "bad"}, {"nMajor": "Inf"},
                        {"nMajor": "201"}, {"nMajor": "-1", "nMinor": "2"},
                        {"nMajor": "0.5", "nMinor": "0.5"}]:
            with self.subTest(changes=changes):
                invalid = [dict(row) for row in rows]
                invalid[0].update(changes)
                self.write(self.input, invalid, ASCAT_FIELDS)
                self.assertIn("finite integers", self.run_cli(*args, "--force", default=False,
                                                              success=False).stderr)
                self.assertEqual(output.read_bytes(), before)
                self.assertEqual(list(self.work.glob(".ascat-scores.tsv.*")), [])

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

if __name__ == "__main__":
    unittest.main(verbosity=2)
