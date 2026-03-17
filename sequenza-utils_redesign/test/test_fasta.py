import unittest
import os
from sequenza import misc
from sequenza import mpile2seqz_binning as mpile2seqz
from test import ensure_test_data_cache, file_required_for_tests, iter_fasta_windows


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

    def test_build_gc_windows_cpp_matches_python_reference(self):
        ensure_test_data_cache()
        fasta_file = file_required_for_tests('fasta', 'subset.fa.gz')
        if not os.path.isfile(fasta_file):
            self.skipTest('missing test fixture: %s' % fasta_file)

        regions = [
            mpile2seqz.RegionSpec(query='12', chromosome='chr12'),
            mpile2seqz.RegionSpec(query='17', chromosome='chr17'),
        ]
        py_gc = mpile2seqz.build_gc_windows_for_regions_python(
            fasta_file, 50, regions)
        cpp_gc = mpile2seqz.build_gc_windows_for_regions(
            fasta_file, 50, regions)

        self.assertEqual(sorted(py_gc.keys()), sorted(cpp_gc.keys()))
        for chromosome in sorted(py_gc.keys()):
            py_starts, py_values = py_gc[chromosome]
            cpp_starts, cpp_values = cpp_gc[chromosome]
            self.assertEqual(list(py_starts), list(cpp_starts))
            self.assertEqual(list(py_values), list(cpp_values))

if __name__ == '__main__':
    unittest.main()
