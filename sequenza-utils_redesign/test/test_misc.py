import unittest
import os
from sequenza import misc
import sequenza
from test import ensure_test_data_cache, file_required_for_tests


class TestMiscs(unittest.TestCase):

    def test_xopen(self):
        ensure_test_data_cache()
        file = file_required_for_tests('gc', 'summary_gc50.wig.gz')
        if not os.path.isfile(file):
            self.skipTest('missing test fixture: %s' % file)
        with misc.xopen(file, "rb") as gc:
            head = next(gc).strip()
        self.assertEqual(head, b'variableStep chrom=7 span=50')

    def test_countN(self):
        self.assertEqual(misc.countN('CCCCC', 'C'), 100)
        self.assertEqual(misc.countN('CCCCC', 'G'), 0)
        seq = 'AAACCCGGG'
        self.assertEqual(
            int(misc.countN(seq, 'C') + misc.countN(seq, 'G')), 66)

    def test_package_modules(self):
        mods = misc.package_modules(sequenza)
        self.assertEqual(type(mods), set)
        self.assertTrue('sequenza.mpile2seqz_binning' in mods)
        self.assertTrue('sequenza.main' in mods)
        self.assertFalse('sequenza.gc_wiggle' in mods)
        self.assertFalse('sequenza.mpile2seqz' in mods)
        self.assertFalse('sequenza.seqz_binning' in mods)

if __name__ == '__main__':
    unittest.main()
