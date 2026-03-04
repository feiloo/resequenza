import unittest
import os
from sequenza import misc
from sequenza import mpile2seqz_binning as mpile2seqz
from test import ensure_test_data_cache, file_required_for_tests


class TestIzip(unittest.TestCase):

    def test_coordinate_zip(self):
        ensure_test_data_cache()
        normal_path = file_required_for_tests('mpileup', 'testnorm.pileup.gz')
        tumor_path = file_required_for_tests('mpileup', 'testtum.pileup.gz')
        gc_path = file_required_for_tests('gc', 'summary_gc50.wig.gz')
        required = [normal_path, tumor_path, gc_path]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))
        with misc.xopen(normal_path, 'rt') \
                as normal, \
                misc.xopen(tumor_path, 'rt') \
                as tumor, \
                misc.xopen(gc_path, 'rt') \
                as gc:
            nor_tum = mpile2seqz.zip_coordinates(mpile2seqz.split_coordinates(
                normal), mpile2seqz.split_coordinates(tumor))
            nor_tum_gc = mpile2seqz.zip_coordinates(
                nor_tum, self.wig_coordinates(gc))
            res = nor_tum_gc.next()
            self.assertEqual(res[1][2], '60')
            self.assertEqual(res[1][0].split('\t')[0],
                             res[1][1].split('\t')[0])
            self.assertEqual(res[0][1], 223)
            res = next(nor_tum_gc)
            self.assertEqual(res[1][2], '60')
            self.assertEqual(res[1][0].split('\t')[0],
                             res[1][1].split('\t')[0])
            self.assertEqual(res[0][1], 224)
            nor_tum_gc.close()

    @staticmethod
    def wig_coordinates(wig_file):
        chromosome = None
        span = None
        for line in wig_file:
            line = line.strip()
            if line == '':
                continue
            if line.startswith('variableStep'):
                tokens = line.split()
                chromosome = tokens[1].split('chrom=')[1]
                span = int(tokens[2].split('span=')[1])
                continue
            position, value = line.split('\t', 1)
            start = int(position)
            end = start + span
            yield ((chromosome, start, end), (value,))


if __name__ == '__main__':
    unittest.main()
