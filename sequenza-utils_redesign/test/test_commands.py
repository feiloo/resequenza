import unittest
import sys
import os
import sequenza.commands


class TestCommands(unittest.TestCase):

    def setUp(self):
        self.mpn = 'test/data/mpileup/testnorm.pileup.gz'
        self.mpt = 'test/data/mpileup/testtum.pileup.gz'
        self.pregc50 = 'test/data/fasta/subset.gc50.gz'

        self.seqz_mpi = 'test/data/tmp/test_mpi.seqz.gz'
        self.seqz_mpi_bin = 'test/data/tmp/test_mpi_bin200.seqz.gz'
        self.argv = sys.argv

        required = [self.mpn, self.mpt, self.pregc50]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))

    def test_pileup_seqz(self):
        sys.argv = ['commands', 'bam2seqz',
                    '-gc', self.pregc50, '-t', self.mpt, '-n', self.mpn,
                    '-o', self.seqz_mpi]
        sequenza.commands.main()
        self.assertEqual(os.path.isfile(self.seqz_mpi), True)
        self.assertEqual(os.path.isfile('%s.tbi' % self.seqz_mpi), True)

    def test_pileup_seqz_region(self):
        part_seqz = self.seqz_mpi.replace('.seqz.gz', 'part_12.seqz.gz')
        sys.argv = ['commands', 'bam2seqz',
                    '-gc', self.pregc50, '-t', self.mpt, '-n', self.mpn,
                    '-C', '12', '-o', part_seqz]
        sequenza.commands.main()
        self.assertEqual(os.path.isfile(part_seqz), True)
        self.assertEqual(os.path.isfile('%s.tbi' % part_seqz), True)

    def test_seqz_binning(self):
        sys.argv = ['commands', 'bam2seqz',
                    '-gc', self.pregc50, '-t', self.mpt, '-n', self.mpn,
                    '-o', self.seqz_mpi]
        sequenza.commands.main()
        sys.argv = ['commands', 'seqz_binning', '-w', '200',
                    '-s', self.seqz_mpi, '-o', self.seqz_mpi_bin]
        sequenza.commands.main()
        self.assertEqual(os.path.isfile(self.seqz_mpi_bin), True)
        self.assertEqual(os.path.isfile('%s.tbi' % self.seqz_mpi_bin), True)

    def tearDown(self):
        sys.argv = self.argv


if __name__ == '__main__':
    unittest.main()
