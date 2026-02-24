import unittest
import os
from sequenza import fasta, misc
from test import ensure_test_data_cache, file_required_for_tests


class TestFasta(unittest.TestCase):

    def test_fasta_read(self):
        ensure_test_data_cache()
        fasta_file = file_required_for_tests('fasta', 'subset.fa.gz')
        if not os.path.isfile(fasta_file):
            self.skipTest('missing test fixture: %s' % fasta_file)
        with misc.xopen(fasta_file, 'rt') as fa:
            test = fasta.Fasta(fa, 6)
            for line in test:
                if line:
                    self.assertEqual(len(line), 4)
                last = line
            self.assertEqual(last, ('17', 49999, 50001, 'CTG'))
        with misc.xopen(fasta_file, 'rt') as fa:
            test = fasta.Fasta(fa, 50)
            for line in test:
                if line:
                    self.assertEqual(len(line), 4)
                last = line
            self.assertEqual(last, ('17', 50001, 50001, 'G'))
            test.close()

if __name__ == '__main__':
    unittest.main()
