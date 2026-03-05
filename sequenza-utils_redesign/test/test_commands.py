import unittest
import sys
import os
import glob
import io
import multiprocessing as mp
from contextlib import redirect_stderr
import sequenza.main
from test import ensure_test_data_cache, file_required_for_tests


class TestCommands(unittest.TestCase):

    @staticmethod
    def _seqz_part(prefix, chromosome):
        chr_name = str(chromosome)
        if not chr_name.startswith('chr'):
            chr_name = 'chr%s' % chr_name
        return '%s_%s' % (prefix, chr_name)

    @staticmethod
    def _semaphore_unavailable():
        try:
            mp.Lock()
            return False
        except PermissionError as exc:
            return getattr(exc, 'errno', None) == 13

    def setUp(self):
        ensure_test_data_cache()
        self.mpn = file_required_for_tests('mpileup', 'testnorm.pileup.gz')
        self.mpt = file_required_for_tests('mpileup', 'testtum.pileup.gz')
        self.ref_fasta = file_required_for_tests('fasta', 'subset.fa.gz')

        self.seqz_pipe_bin200 = file_required_for_tests('tmp', 'test_pipe_bin200.seqz')
        self.seqz_pipe_bin200_parallel = file_required_for_tests('tmp', 'test_pipe_bin200_parallel.seqz')
        self.seqz_pipe_bin50 = file_required_for_tests('tmp', 'test_pipe_bin50.seqz')
        self.seqz_pipe_bin_part12 = file_required_for_tests('tmp', 'test_pipe_bin50_part_12.seqz')
        self.argv = sys.argv

        for out_file in (
                self.seqz_pipe_bin200,
                self.seqz_pipe_bin200_parallel,
                self.seqz_pipe_bin50,
                self.seqz_pipe_bin_part12):
            for suffix in ('', '.tbi', '.csi'):
                try:
                    os.remove(out_file + suffix)
                except FileNotFoundError:
                    pass
            for part_file in glob.glob(out_file + '_chr*'):
                try:
                    os.remove(part_file)
                except FileNotFoundError:
                    pass

        required = [self.mpn, self.mpt, self.ref_fasta]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))

    def test_pileup_seqz(self):
        # Primary redesign workflow: combined in-memory conversion + binning.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-C', '12',
                    '-o', self.seqz_pipe_bin200]
        sequenza.main.main()
        self.assertEqual(os.path.isfile(
            self._seqz_part(self.seqz_pipe_bin200, '12')), True)

    def test_pileup_seqz_region(self):
        # Primary redesign workflow: combined in-memory conversion + binning.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '50', '--parallel', '1', '-C', '12', '-o', self.seqz_pipe_bin_part12]
        sequenza.main.main()
        self.assertEqual(os.path.isfile(
            self._seqz_part(self.seqz_pipe_bin_part12, '12')), True)

    def test_seqz_binning(self):
        # Use the combined command instead of two-step preprocessing.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '50', '--parallel', '1', '-C', '12',
                    '-o', self.seqz_pipe_bin50]
        sequenza.main.main()
        self.assertEqual(os.path.isfile(
            self._seqz_part(self.seqz_pipe_bin50, '12')), True)

    def test_mpile2seqz_binning_auto_requires_chr_prefix(self):
        # Test fixtures use numeric chromosome names (7/12/17). Automatic
        # region selection now requires chr-prefixed naming.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-o', self.seqz_pipe_bin200]
        with redirect_stderr(io.StringIO()):
            rc = sequenza.main.main()
        self.assertEqual(rc, 20)

    def test_mpile2seqz_binning(self):
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-C', '12',
                    '-o', self.seqz_pipe_bin200]
        sequenza.main.main()

        part_file = self._seqz_part(self.seqz_pipe_bin200, '12')
        self.assertEqual(os.path.isfile(part_file), True)
        with open(part_file, 'rt') as fh:
            header = fh.readline().strip()
        self.assertTrue(header.startswith('chromosome\tposition'))

    def test_mpile2seqz_binning_parallel(self):
        # Serial and parallel merged-mode outputs must be identical.
        regions = ['7', '12', '17']
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '-C'] + regions + ['--parallel', '1',
                    '-o', self.seqz_pipe_bin200]
        sequenza.main.main()

        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '-C'] + regions + ['--parallel', '2',
                    '-o', self.seqz_pipe_bin200_parallel]
        with redirect_stderr(io.StringIO()):
            rc = sequenza.main.main()
        if rc != 0:
            if self._semaphore_unavailable():
                self.skipTest('multiprocessing semaphores unavailable in environment')
            self.fail('parallel run failed with exit code %s' % rc)

        for region in regions:
            left_part = self._seqz_part(self.seqz_pipe_bin200, region)
            right_part = self._seqz_part(self.seqz_pipe_bin200_parallel, region)
            self.assertEqual(os.path.isfile(left_part), True)
            self.assertEqual(os.path.isfile(right_part), True)
            with open(left_part, 'rt') as left, open(right_part, 'rt') as right:
                self.assertEqual(left.read(), right.read())

    def tearDown(self):
        sys.argv = self.argv


if __name__ == '__main__':
    unittest.main()
