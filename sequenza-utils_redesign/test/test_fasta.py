import unittest
import os
from sequenza import misc
from sequenza.mpile2seqz_binning import iter_fasta_windows
from test import ensure_test_data_cache, file_required_for_tests


class TestFasta(unittest.TestCase):

    def test_fasta_read(self):
        ensure_test_data_cache()
        fasta_file = file_required_for_tests('fasta', 'subset.fa.gz')
        if not os.path.isfile(fasta_file):
            self.skipTest('missing test fixture: %s' % fasta_file)
        with misc.xopen(fasta_file, 'rt') as fa:
            test = iter_fasta_windows(fa, 6)
            for line in test:
                self.assertEqual(len(line), 4)
                last = line
            self.assertEqual(last, ('17', 49999, 50001, 'CTG'))
        with misc.xopen(fasta_file, 'rt') as fa:
            test = iter_fasta_windows(fa, 50)
            for line in test:
                self.assertEqual(len(line), 4)
                last = line
            self.assertEqual(last, ('17', 50001, 50001, 'G'))

if __name__ == '__main__':
    unittest.main()
