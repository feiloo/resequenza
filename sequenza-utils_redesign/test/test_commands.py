import unittest
import sys
import os
import gzip
import sequenza.commands


class TestCommands(unittest.TestCase):

    def setUp(self):
        self.mpn = 'test/data/mpileup/testnorm.pileup.gz'
        self.mpt = 'test/data/mpileup/testtum.pileup.gz'
        self.ref_fasta = 'test/data/fasta/subset.fa.gz'
        self.pregc50 = 'test/data/fasta/subset.gc50.gz'

        self.seqz_raw = 'test/data/tmp/test_mpi.seqz.gz'
        self.seqz_ref_bin200 = 'test/data/tmp/test_ref_bin200.seqz.gz'
        self.seqz_pipe_bin200 = 'test/data/tmp/test_pipe_bin200.seqz.gz'
        self.seqz_pipe_bin200_parallel = 'test/data/tmp/test_pipe_bin200_parallel.seqz.gz'
        self.seqz_pipe_bin50 = 'test/data/tmp/test_pipe_bin50.seqz.gz'
        self.seqz_pipe_bin_part12 = 'test/data/tmp/test_pipe_bin50_part_12.seqz.gz'
        self.argv = sys.argv

        required = [self.mpn, self.mpt, self.ref_fasta, self.pregc50]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))

    def test_pileup_seqz(self):
        # Primary redesign workflow: combined in-memory conversion + binning.
        sys.argv = ['commands', 'mpile2seqz_binning',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-o', self.seqz_pipe_bin200]
        sequenza.commands.main()
        self.assertEqual(os.path.isfile(self.seqz_pipe_bin200), True)
        self.assertEqual(os.path.isfile('%s.tbi' % self.seqz_pipe_bin200), True)

    def test_pileup_seqz_region(self):
        # Primary redesign workflow: combined in-memory conversion + binning.
        sys.argv = ['commands', 'mpile2seqz_binning',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '50', '--parallel', '1', '-C', '12', '-o', self.seqz_pipe_bin_part12]
        sequenza.commands.main()
        self.assertEqual(os.path.isfile(self.seqz_pipe_bin_part12), True)
        self.assertEqual(os.path.isfile('%s.tbi' % self.seqz_pipe_bin_part12), True)

    def test_seqz_binning(self):
        # Use the combined command instead of two-step preprocessing.
        sys.argv = ['commands', 'mpile2seqz_binning',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '50', '--parallel', '1', '-o', self.seqz_pipe_bin50]
        sequenza.commands.main()
        self.assertEqual(os.path.isfile(self.seqz_pipe_bin50), True)
        self.assertEqual(os.path.isfile('%s.tbi' % self.seqz_pipe_bin50), True)

    def test_mpile2seqz_binning(self):
        # Reference two-step pipeline output.
        sys.argv = ['commands', 'mpile2seqz',
                    '-gc', self.pregc50, '-t', self.mpt, '-n', self.mpn,
                    '-o', self.seqz_raw]
        sequenza.commands.main()
        sys.argv = ['commands', 'seqz_binning', '-w', '200',
                    '-s', self.seqz_raw, '-o', self.seqz_ref_bin200]
        sequenza.commands.main()

        # New in-memory pipeline output.
        sys.argv = ['commands', 'mpile2seqz_binning',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-o', self.seqz_pipe_bin200]
        sequenza.commands.main()

        self.assertEqual(os.path.isfile(self.seqz_pipe_bin200), True)
        self.assertEqual(os.path.isfile('%s.tbi' % self.seqz_pipe_bin200), True)

        with gzip.open(self.seqz_ref_bin200, 'rt') as left, \
                gzip.open(self.seqz_pipe_bin200, 'rt') as right:
            self.assertEqual(left.read(), right.read())

    def test_mpile2seqz_binning_parallel(self):
        # Serial and parallel merged-mode outputs must be identical.
        regions = ['7', '12', '17']
        sys.argv = ['commands', 'mpile2seqz_binning',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '-C'] + regions + ['--parallel', '1',
                    '-o', self.seqz_pipe_bin200]
        sequenza.commands.main()

        sys.argv = ['commands', 'mpile2seqz_binning',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '-C'] + regions + ['--parallel', '2',
                    '-o', self.seqz_pipe_bin200_parallel]
        try:
            sequenza.commands.main()
        except PermissionError as exc:
            if getattr(exc, 'errno', None) == 13:
                self.skipTest('multiprocessing semaphores unavailable in environment')
            raise

        self.assertEqual(os.path.isfile(self.seqz_pipe_bin200_parallel), True)
        self.assertEqual(
            os.path.isfile('%s.tbi' % self.seqz_pipe_bin200_parallel), True)

        with gzip.open(self.seqz_pipe_bin200, 'rt') as left, \
                gzip.open(self.seqz_pipe_bin200_parallel, 'rt') as right:
            self.assertEqual(left.read(), right.read())

    def tearDown(self):
        sys.argv = self.argv


if __name__ == '__main__':
    unittest.main()
