#!/usr/bin/env python3
"""Small real-tool and injected-failure tests; never touch primary test data.

SEQUENZA_TEST_R_LIBRARY must name an installed current-source R package.
Optional SEQUENZA_TEST_SCRATCH controls the parent of owned temporary fixtures.
Run: PYTHONDONTWRITEBYTECODE=1 python3 tests/test-pipeline-failures.py
"""
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest


REPO = Path(__file__).resolve().parents[1]


class PipelineFailures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        for tool in ("samtools", "bgzip", "tabix", "Rscript"):
            if shutil.which(tool) is None:
                raise RuntimeError(f"Required real tool missing: {tool}")
        cls.library = Path(os.environ["SEQUENZA_TEST_R_LIBRARY"]).resolve(strict=True)
        if not (cls.library / "sequenza" / "DESCRIPTION").is_file():
            raise RuntimeError("Current-source sequenza package is required")

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(
            prefix="pipeline-failure-", dir=os.environ.get("SEQUENZA_TEST_SCRATCH"))
        self.addCleanup(self.temporary.cleanup)
        self.work = Path(self.temporary.name)
        self.reference = self.work / "reference.fa"
        self.reference.write_text(">chr1\n" + "ACGT" * 500 + "\n>chr2\n" + "ACGT" * 500 + "\n")
        self.command(["samtools", "faidx", str(self.reference)])
        sam = self.work / "reads.sam"
        lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:2000", "@SQ\tSN:chr2\tLN:2000"]
        for chrom in ("chr1", "chr2"):
            for read in range(20):
                lines.append("\t".join([f"{chrom}-read-{read}", "0", chrom, "101", "60",
                    "100M", "*", "0", "0", "ACGT" * 25, "I" * 100]))
        sam.write_text("\n".join(lines) + "\n")
        self.bam = self.work / "reads.bam"
        self.command(["samtools", "view", "-b", "-o", str(self.bam), str(sam)])
        self.command(["samtools", "index", str(self.bam)])
        self.output = self.work / "output.pileup.gz"
        self.driver = self.work / "native.R"
        self.driver.write_text("""args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[[1]]), .libPaths()))
library(sequenza)
stopifnot(normalizePath(find.package('sequenza')) ==
          normalizePath(file.path(args[[1]], 'sequenza')))
sequenza:::sequenza_core_run_mpile2seqz_binning(
    normal=args[[2]], tumor=args[[3]], out_prefix=args[[4]],
    reference=args[[5]], tabix=args[[6]], reference_profile='none',
    chromosome_selection='intersection', nproc=2L, window=1L, gc_window=1L)
""")

    def command(self, args, check=True, **kwargs):
        result = subprocess.run(args, capture_output=True, timeout=30, **kwargs)
        if check and result.returncode:
            self.fail(f"Command failed ({result.returncode}): {args}\n{result.stderr.decode(errors='replace')}")
        return result

    def executable(self, name, body):
        path = self.work / name
        path.write_text(f"#!{sys.executable}\n" + body)
        path.chmod(0o755)
        return path

    def compute_args(self, *extra):
        return ["bash", str(REPO / "compute_pileup.sh"),
            "--bam", str(self.bam), "--reference", str(self.reference),
            "--output", str(self.output), "--chromosome", "chr1", "--chromosome", "chr2",
            "--threads", "2", "--min-free-gb", "0", "--no-memory-limit", *map(str, extra)]

    def assert_uncommitted(self):
        for suffix in ("", ".tbi", ".csi", ".cache-key", ".sha256"):
            self.assertFalse(Path(str(self.output) + suffix).exists(), suffix)

    def native_inputs(self, malformed=None, sample="normal", tail=""):
        inputs_dir = Path(tempfile.mkdtemp(prefix="native-inputs-", dir=self.work))
        row = "chr1\t101\tA\t20\t" + "." * 20 + "\t" + "I" * 20 + "\n"
        valid = "".join(row.replace("\t101\t", f"\t{position}\t").replace(
            "\tA\t20", f"\t{'ACGT'[(position - 1) % 4]}\t20")
            for position in range(101, 201))
        paths = []
        for label in ("normal", "tumor"):
            path = inputs_dir / f"{label}.pileup.gz"
            data = malformed if label == sample and malformed is not None else valid
            if label == sample:
                data += tail
            path.write_bytes(self.command(["bgzip", "-c"], input=data.encode()).stdout)
            self.command(["tabix", "-s", "1", "-b", "2", "-e", "2", str(path)])
            paths.append(path)
        return paths

    def native_args(self, inputs, tabix="tabix"):
        self.prefix = self.work / "native.seqz"
        return ["Rscript", "--vanilla", str(self.driver), str(self.library),
            *map(str, inputs), str(self.prefix), str(self.reference), str(tabix)]

    def test_real_bam_to_pileup_matches_direct_samtools(self):
        self.command(self.compute_args())
        observed = self.command(["bgzip", "-dc", str(self.output)]).stdout
        expected = b"".join(self.command(["samtools", "mpileup", "--input-fmt-option", "nthreads=1",
            "-r", chrom, "-f", str(self.reference), "-q", "20", "-Q", "20", str(self.bam)]).stdout
            for chrom in ("chr1", "chr2"))
        self.assertEqual(observed, expected)
        self.assertTrue(observed)
        self.command(["sha256sum", "-c", str(self.output) + ".sha256"], cwd=self.work)
        rows = [line.split(b"\t") for line in observed.splitlines()]
        at_150 = [row for row in rows if row[1] == b"150"]
        self.assertEqual(len(at_150), 2)
        self.assertTrue(all(row[2] == b"C" and row[3] == b"20" for row in at_150))

    def test_fast_parallel_workers_keep_output_order(self):
        worker = self.executable("samtools-fast", "import sys\nchrom = sys.argv[sys.argv.index('-r') + 1]\nprint(chrom + '\\t1\\tA\\t1\\t.\\tI')\n")
        extra = ["--samtools", worker, "--threads", "4"]
        for chromosome in range(3, 17):
            extra.extend(["--chromosome", f"chr{chromosome}"])
        self.command(self.compute_args(*extra))
        rows = self.command(["bgzip", "-dc", str(self.output)]).stdout.splitlines()
        self.assertEqual([row.split(b"\t")[0] for row in rows],
                         [f"chr{chromosome}".encode() for chromosome in range(1, 17)])
        self.command(["sha256sum", "-c", str(self.output) + ".sha256"], cwd=self.work)

    def test_worker_exit_does_not_commit_pileup(self):
        failing = self.executable("samtools-failure", "import sys\nprint('injected worker failure', file=sys.stderr)\nsys.exit(17)\n")
        result = self.command(self.compute_args("--samtools", failing), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"injected worker failure", result.stderr)
        self.assert_uncommitted()

    def test_compressor_enospc_does_not_commit_pileup(self):
        failing = self.executable("bgzip-enospc", "import errno, sys\nsys.stdin.buffer.read(16)\nraise OSError(errno.ENOSPC, 'injected no space left on device')\n")
        result = self.command(self.compute_args("--bgzip", failing), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"injected no space left", result.stderr)
        self.assert_uncommitted()

    def test_disk_reserve_fails_before_output(self):
        result = self.command(self.compute_args("--min-free-gb", "999999"), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"insufficient free disk", result.stderr)
        self.assert_uncommitted()

    def test_native_rejects_missing_pileup_column(self):
        inputs = self.native_inputs("chr1\t101\tA\t20\t" + "." * 20 + "\n")
        result = self.command(self.native_args(inputs), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"exactly 6 tab-separated fields", result.stderr)
        self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())

    def test_native_rejects_nonnumeric_depth(self):
        inputs = self.native_inputs("chr1\t101\tA\tbad\t.\tI\n")
        result = self.command(self.native_args(inputs), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"failed to parse pileup row fields", result.stderr)
        self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())

    def test_native_rejects_truncated_qualities(self):
        inputs = self.native_inputs("chr1\t101\tA\t20\t" + "." * 20 + "\tI\n")
        result = self.command(self.native_args(inputs), check=False)
        self.assertNotEqual(result.returncode, 0,
            "Malformed pileup with 20 quality-bearing bases but one quality was accepted; "
            f"published_manifest={Path(str(self.prefix) + '.partitions.tsv').is_file()}")
        self.assertIn(b"truncated qualities", result.stderr)
        self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())
        self.assertFalse(Path(str(self.prefix) + "_chr1").exists())

    def test_native_rejects_malformed_tumor_qualities(self):
        inputs = self.native_inputs("chr1\t101\tA\t20\t" + "." * 20 + "\tI\n", sample="tumor")
        result = self.command(self.native_args(inputs), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"truncated qualities", result.stderr)
        self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())

    def test_native_rejects_excess_qualities(self):
        inputs = self.native_inputs("chr1\t101\tA\t1\t.\tII\n")
        result = self.command(self.native_args(inputs), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"excess qualities", result.stderr)
        self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())

    def test_native_rejects_truncated_indel(self):
        inputs = self.native_inputs("chr1\t101\tA\t1\t.+2A\tI\n")
        result = self.command(self.native_args(inputs), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"indel", result.stderr)
        self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())

    def test_native_rejects_malformed_unmatched_tail(self):
        # The first unmatched row is valid; the following bad row must be read
        # even after the other sample reached EOF during reference preflight.
        tail = "chr1\t205\tA\t1\t.\tI\nchr1\t209\tA\t2\t..\tI\n"
        for sample in ("normal", "tumor"):
            with self.subTest(sample=sample):
                inputs = self.native_inputs(sample=sample, tail=tail)
                result = self.command(self.native_args(inputs), check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(b"chr1:209", result.stderr)
                self.assertIn(b"truncated qualities", result.stderr)
                self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())

    def test_native_accepts_markers_indels_skips_and_zero_depth(self):
        inputs = self.native_inputs(
            "chr1\t101\tA\t6\t^].+3A*#-2nn$#<>Nn\tIIIIII\n"
            "chr1\t201\tA\t0\t*\t*\n")
        self.command(self.native_args(inputs))
        self.assertTrue(Path(str(self.prefix) + ".partitions.tsv").is_file())

    def test_native_valid_input_publishes_manifest(self):
        inputs = self.native_inputs()
        self.command(self.native_args(inputs))
        self.assertTrue(Path(str(self.prefix) + ".partitions.tsv").is_file())
        self.assertGreater(Path(str(self.prefix) + "_chr1").stat().st_size, 1024)

    def test_native_file_size_limit_does_not_publish_manifest(self):
        inputs = self.native_inputs()
        def limit_size():
            resource.setrlimit(resource.RLIMIT_FSIZE, (1024, 1024))
            signal.signal(signal.SIGXFSZ, signal.SIG_DFL)
        result = self.command(self.native_args(inputs), check=False, preexec_fn=limit_size)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(Path(str(self.prefix) + ".partitions.tsv").exists())

    @staticmethod
    def active(pid):
        try:
            return Path(f"/proc/{pid}/stat").read_text().split(")", 1)[1].split()[0] != "Z"
        except FileNotFoundError:
            return False

    def interrupt_pileup(self, whole_group, signum=signal.SIGTERM, stubborn=False):
        marker = self.work / "workers"
        child_code = f"""import os, pathlib, signal, time
if {stubborn!r}:
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
with pathlib.Path({str(marker)!r}).open('a') as stream:
    stream.write(str(os.getpid()) + '\\n')
time.sleep(120)
"""
        sleeper = self.executable("samtools-sleep", f"""import subprocess, sys
subprocess.Popen([sys.executable, '-c', {child_code!r}])
exec({child_code!r})
""")
        compressor = self.executable("bgzip-sleep", child_code)
        log = self.work / "interruption.log"
        with log.open("wb") as stream:
            process = subprocess.Popen(self.compute_args("--samtools", sleeper, "--bgzip", compressor),
                stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
            workers = []
            try:
                deadline = time.monotonic() + 10
                while not marker.exists() and time.monotonic() < deadline:
                    if process.poll() is not None:
                        self.fail(log.read_text())
                    time.sleep(0.02)
                self.assertTrue(marker.exists(), "worker did not start")
                # Both samtools stand-ins, their children, and both compressors.
                while len(marker.read_text().splitlines()) < 6 and time.monotonic() < deadline:
                    time.sleep(0.02)
                workers = [int(value) for value in marker.read_text().splitlines()]
                self.assertEqual(len(workers), 6, "not all worker descendants started")
                if whole_group:
                    os.killpg(process.pid, signum)
                else:
                    process.send_signal(signum)
                process.wait(timeout=5)
                self.assertEqual(process.returncode, 128 + signum)
                self.assert_uncommitted()
                self.assertFalse(list(self.work.glob(".output.pileup.gz.parts.*")))
                deadline = time.monotonic() + 2
                while any(self.active(pid) for pid in workers) and time.monotonic() < deadline:
                    time.sleep(0.02)
                self.assertFalse(any(self.active(pid) for pid in workers),
                    "worker processes survived termination of the pileup runner; "
                    f"active_workers={[pid for pid in workers if self.active(pid)]}")
            finally:
                # New worker groups intentionally do not share the runner's
                # group. Clean up recorded stand-ins too on any test failure.
                if marker.exists():
                    workers = [int(value) for value in marker.read_text().splitlines()]
                for pid in workers:
                    if self.active(pid):
                        try:
                            os.kill(pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait(timeout=5)

    def test_process_group_interrupt_cleans_up_workers(self):
        self.interrupt_pileup(whole_group=True)

    def test_parent_interrupt_cleans_up_workers(self):
        self.interrupt_pileup(whole_group=False)

    def test_parent_sigint_cleans_up_workers(self):
        self.interrupt_pileup(whole_group=False, signum=signal.SIGINT)

    def test_parent_interrupt_kills_workers_ignoring_sigterm(self):
        self.interrupt_pileup(whole_group=False, stubborn=True)

    def test_worker_failure_stops_sibling_jobs(self):
        marker = self.work / "sibling"
        worker = self.executable("samtools-failing-peer", f"""import os, pathlib, sys, time
marker = pathlib.Path({str(marker)!r})
if sys.argv[sys.argv.index('-r') + 1] == 'chr1':
    deadline = time.monotonic() + 10
    while not marker.exists() and time.monotonic() < deadline:
        time.sleep(0.02)
    print('injected peer failure', file=sys.stderr)
    sys.exit(17)
marker.write_text(str(os.getpid()))
time.sleep(120)
""")
        log = self.work / "peer-failure.log"
        with log.open("wb") as stream:
            process = subprocess.Popen(self.compute_args("--samtools", worker),
                stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                process.wait(timeout=15)
                self.assertNotEqual(process.returncode, 0)
                self.assertIn("injected peer failure", log.read_text())
                self.assertTrue(marker.exists())
                self.assertFalse(self.active(int(marker.read_text())), "sibling survived worker failure")
                self.assert_uncommitted()
                self.assertFalse(list(self.work.glob(".output.pileup.gz.parts.*")))
            finally:
                if marker.exists() and self.active(int(marker.read_text())):
                    try:
                        os.kill(int(marker.read_text()), signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait(timeout=5)

    def test_parent_interrupt_stops_indexer(self):
        marker = self.work / "indexer"
        indexer = self.executable("tabix-sleep", f"""import os, pathlib, time
pathlib.Path({str(marker)!r}).write_text(str(os.getpid()))
time.sleep(120)
""")
        log = self.work / "indexer-interruption.log"
        with log.open("wb") as stream:
            process = subprocess.Popen(self.compute_args("--tabix", indexer),
                stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                deadline = time.monotonic() + 10
                while not marker.exists() and time.monotonic() < deadline:
                    self.assertIsNone(process.poll(), log.read_text())
                    time.sleep(0.02)
                self.assertTrue(marker.exists(), "indexer did not start")
                process.send_signal(signal.SIGTERM)
                process.wait(timeout=5)
                self.assertEqual(process.returncode, 143)
                self.assertFalse(self.active(int(marker.read_text())))
                self.assert_uncommitted()
                self.assertFalse(list(self.work.glob(".output.pileup.gz.parts.*")))
            finally:
                if marker.exists() and self.active(int(marker.read_text())):
                    try:
                        os.kill(int(marker.read_text()), signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait(timeout=5)


if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(PipelineFailures)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() and result.testsRun and not result.skipped else 1)
