#!/usr/bin/env python3
"""Offline builder guards; real Conda/Nextflow scoring is tested separately."""

import os
from pathlib import Path
import subprocess
import tempfile
import unittest


BUILDER = Path(__file__).resolve().parents[1] / "build_hrd_conda.sh"


class CondaBuildGuards(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="hrd-conda-guards-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.output = self.root / "new-output"

    def run_builder(self, *args):
        env = dict(os.environ, CONDA_EXE=str(self.root / "missing-conda"))
        return subprocess.run([str(BUILDER), *map(str, args)], cwd=self.root,
                              env=env, text=True, capture_output=True, timeout=10)

    def test_help_needs_no_conda(self):
        result = self.run_builder("--help")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("environment.yml", result.stdout)

    def test_invalid_arguments_fail(self):
        for args in [("--unknown",), ("--outdir",), ("--conda",), ("--conda", "--help")]:
            with self.subTest(args=args):
                self.assertNotEqual(self.run_builder(*args).returncode, 0)

    def test_missing_conda_creates_no_outputs(self):
        result = self.run_builder("--outdir", self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("required command not found", result.stderr)
        self.assertFalse(self.output.exists())

    def test_failing_tool_preflight_creates_no_outputs(self):
        result = self.run_builder("--outdir", self.output, "--conda", "/bin/false")
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.output.exists())

    def test_existing_output_is_untouched(self):
        self.output.mkdir()
        before = self.output.stat()
        result = self.run_builder("--outdir", self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("refusing existing output path", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])
        self.assertEqual(self.output.stat().st_mtime_ns, before.st_mtime_ns)

    def test_dangling_output_symlink_is_untouched(self):
        target = self.root / "absent"
        self.output.symlink_to(target)
        result = self.run_builder("--outdir", self.output)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("refusing existing output path", result.stderr)
        self.assertTrue(self.output.is_symlink())
        self.assertFalse(target.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
