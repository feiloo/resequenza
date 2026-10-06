#!/usr/bin/env python3
"""Small real-install tests of the artifact and Linux convenience helpers."""

import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
ARTIFACT = Path(os.environ["SCARHRD_TEST_TARBALL"]).resolve()


class HrdInstallTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix="hrd distribution ")
        cls.addClassCleanup(cls.temp.cleanup)
        cls.work = Path(cls.temp.name)
        # Only the tarball, checksum and helper are present here: no source tree.
        cls.installer = cls.work / "install_hrd.sh"
        shutil.copy2(ROOT / "install_hrd.sh", cls.installer)
        cls.tarball = cls.work / ARTIFACT.name
        shutil.copy2(ARTIFACT, cls.tarball)
        shutil.copy2(str(ARTIFACT) + ".sha256", str(cls.tarball) + ".sha256")
        cls.prefix = cls.work / "installed prefix's space ~+~"
        result = cls.install(cls.prefix)
        if result.returncode:
            raise AssertionError(result.stdout + result.stderr)
        cls.launcher = cls.prefix / "bin/hrd-score"

    @classmethod
    def install(cls, prefix, *extra, tarball=None):
        return subprocess.run([str(cls.installer), "--prefix", str(prefix), "--tarball",
                               str(tarball or cls.tarball), *extra], cwd=cls.work,
                              capture_output=True, text=True, timeout=60)

    def test_standalone_tarball_and_quoted_prefix(self):
        result = subprocess.run([str(self.launcher), "--version"], cwd=self.work,
                                capture_output=True, text=True, timeout=15)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertRegex(result.stdout, r"^scarHRDcore [0-9]")
        self.assertFalse((self.work / "src").exists())
        self.assertFalse((self.prefix / "lib/R/library/scarHRDcore/tests").exists())
        with tarfile.open(self.tarball) as archive:
            names = archive.getnames()
        self.assertIn("scarHRDcore/tests/scoring.R", names)
        self.assertIn("scarHRDcore/inst/UPSTREAM-LICENSE", names)
        self.assertFalse(any(name.endswith((".so", ".o", ".a")) for name in names))

    def test_source_install_one_step(self):
        with tempfile.TemporaryDirectory(dir=self.work) as directory:
            prefix = Path(directory) / "local source install"
            result = subprocess.run([str(ROOT / "install_hrd.sh"), "--prefix", str(prefix)],
                                    cwd=self.work, capture_output=True, text=True, timeout=60)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn("[OK] Built:", result.stdout)
            self.assertTrue((prefix / "bin/hrd-score").is_file())

    def test_launcher_pins_library_and_survives_symlink(self):
        with tempfile.TemporaryDirectory(dir=self.work) as directory:
            work = Path(directory)
            shadow = work / "shadow/scarHRDcore"
            shadow.mkdir(parents=True)
            (shadow / "DESCRIPTION").write_text("Package: scarHRDcore\nVersion: 99.0\n")
            alias = work / "cli link"
            alias.symlink_to(self.launcher)
            env = dict(os.environ, R_LIBS=str(shadow.parent), R_LIBS_USER=str(shadow.parent),
                       R_LIBS_SITE="", SCARHRD_R_LIB=str(work / "missing"), R_DEFAULT_PACKAGES="base")
            result = subprocess.run([str(alias), "--version"], cwd=work,
                                    capture_output=True, text=True, timeout=15, env=env)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertNotIn("99.0", result.stdout)

    def test_existing_install_needs_explicit_force(self):
        before = self.launcher.read_bytes()
        refused = self.install(self.prefix)
        self.assertNotEqual(refused.returncode, 0)
        self.assertIn("already exists", refused.stderr)
        self.assertEqual(self.launcher.read_bytes(), before)
        upgraded = self.install(self.prefix, "--force")
        self.assertEqual(upgraded.returncode, 0, upgraded.stdout + upgraded.stderr)
        self.assertEqual(self.launcher.read_bytes(), before)

    def test_checksum_mismatch_is_not_repaired_even_with_force(self):
        with tempfile.TemporaryDirectory(dir=self.work) as directory:
            bad = Path(directory) / self.tarball.name
            data = self.tarball.read_bytes() + b"corrupt-test-copy"
            bad.write_bytes(data)
            sidecar = Path(str(bad) + ".sha256")
            shutil.copy2(str(self.tarball) + ".sha256", sidecar)
            before = self.launcher.read_bytes()
            result = self.install(self.prefix, "--force", tarball=bad)
            self.assertNotEqual(result.returncode, 0)
            for expected in ["checksum mismatch", "Expected:", "Actual:", str(bad),
                             hashlib.sha256(data).hexdigest(), "Manual quarantine"]:
                self.assertIn(expected, result.stderr)
            self.assertEqual(bad.read_bytes(), data)
            self.assertEqual(self.launcher.read_bytes(), before)

    def test_wrong_package_identity_is_rejected_before_install(self):
        with tempfile.TemporaryDirectory(dir=self.work) as directory:
            bad = Path(directory) / "wrong-package.tar.gz"
            data = b"Package: notScarHRDcore\nVersion: 0.1.0\nNeedsCompilation: no\n"
            with tarfile.open(bad, "w:gz") as archive:
                info = tarfile.TarInfo("scarHRDcore/DESCRIPTION")
                info.size = len(data)
                archive.addfile(info, io.BytesIO(data))
            prefix = Path(directory) / "not-installed"
            result = self.install(prefix, tarball=bad)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(prefix.exists())

    def test_symlink_targets_and_directory_escape_are_refused(self):
        with tempfile.TemporaryDirectory(dir=self.work) as directory:
            work = Path(directory)
            target = work / "keep.txt"
            target.write_text("unchanged")
            for suffix in ["bin/hrd-score", "lib/R/library/scarHRDcore"]:
                with self.subTest(target=suffix):
                    prefix = work / suffix.replace("/", "-")
                    link = prefix / suffix
                    link.parent.mkdir(parents=True)
                    link.symlink_to(target)
                    result = self.install(prefix, "--force")
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("symlink target", result.stderr)
            prefix = work / "escape"
            prefix.mkdir()
            (prefix / "bin").symlink_to(work, target_is_directory=True)
            result = self.install(prefix, "--force")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("escape the prefix", result.stderr)
            self.assertEqual(target.read_text(), "unchanged")

    def test_protected_prefixes_fail_before_writes(self):
        # Use the repository copy so its primary-data/root guards are exercised.
        for prefix in ["/", str(Path.home()), str(ROOT), str(ROOT / "primary_testdata/hrd")]:
            with self.subTest(prefix=prefix):
                result = subprocess.run([str(ROOT / "install_hrd.sh"), "--prefix", prefix,
                                         "--tarball", str(self.tarball), "--force"],
                                        capture_output=True, text=True, timeout=15)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("protected directory", result.stderr)

    def test_builder_refuses_existing_artifact(self):
        before = hashlib.sha256(ARTIFACT.read_bytes()).hexdigest()
        result = subprocess.run([str(ROOT / "build_hrd.sh"), "--outdir", str(ARTIFACT.parent)],
                                capture_output=True, text=True, timeout=15)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("refusing to overwrite", result.stderr)
        self.assertEqual(hashlib.sha256(ARTIFACT.read_bytes()).hexdigest(), before)


if __name__ == "__main__":
    unittest.main(verbosity=2)
