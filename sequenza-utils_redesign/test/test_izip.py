import unittest
import os
from itertools import zip_longest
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
            res = next(nor_tum_gc)
            self.assertEqual(res[1][2], '60')
            self.assertEqual(res[1][0].split('\t')[0],
                             res[1][1].split('\t')[0])
            self.assertEqual(res[0][1], 223)
            res = next(nor_tum_gc)
            self.assertEqual(res[1][2], '60')
            self.assertEqual(res[1][0].split('\t')[0],
                             res[1][1].split('\t')[0])
            self.assertEqual(res[0][1], 224)

    def test_three_way_zip_matches_nested_pipeline(self):
        ensure_test_data_cache()
        normal_path = file_required_for_tests('mpileup', 'testnorm.pileup.gz')
        tumor_path = file_required_for_tests('mpileup', 'testtum.pileup.gz')
        gc_path = file_required_for_tests('gc', 'summary_gc50.wig.gz')
        required = [normal_path, tumor_path, gc_path]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))

        sentinel = object()
        compared = 0
        with misc.xopen(normal_path, 'rt') as normal_old, \
                misc.xopen(tumor_path, 'rt') as tumor_old, \
                misc.xopen(gc_path, 'rt') as gc_old, \
                misc.xopen(normal_path, 'rt') as normal_new, \
                misc.xopen(tumor_path, 'rt') as tumor_new, \
                misc.xopen(gc_path, 'rt') as gc_new:
            mpup_old = mpile2seqz.zip_coordinates(
                mpile2seqz.split_coordinates(normal_old),
                mpile2seqz.split_coordinates(tumor_old),
            )
            input_zip_old = mpile2seqz.zip_coordinates(
                mpup_old,
                self.wig_coordinates(gc_old),
            )
            input_zip_new = mpile2seqz.build_input_zip(
                mpile2seqz.split_coordinates(normal_new),
                mpile2seqz.split_coordinates(tumor_new),
                self.wig_coordinates(gc_new),
                impl='three_way',
            )

            for old_item, new_item in zip_longest(
                    input_zip_old, input_zip_new, fillvalue=sentinel):
                self.assertNotEqual(old_item, sentinel)
                self.assertNotEqual(new_item, sentinel)
                self.assertEqual(old_item, new_item)
                compared += 1

        self.assertGreater(compared, 0)

    def test_default_input_zip_impl_is_three_way(self):
        self.assertEqual(mpile2seqz.INPUT_ZIP_IMPL, 'three_way')
        normal_coords = [self.pile_coord('chr1', 10, 'N10')]
        tumor_coords = [self.pile_coord('chr1', 10, 'T10')]
        gc_coords = [self.gc_coord('chr1', 1, 100, '60')]
        out_default = list(mpile2seqz.build_input_zip(
            iter(normal_coords), iter(tumor_coords), iter(gc_coords)))
        out_three_way = list(mpile2seqz.build_input_zip(
            iter(normal_coords), iter(tumor_coords), iter(gc_coords),
            impl='three_way'))
        self.assertEqual(out_default, out_three_way)

    def test_three_way_zip_empty_inputs(self):
        gc_coords = [self.gc_coord('chr1', 1, 100, '60')]
        normal_coords = [self.pile_coord('chr1', 10, 'N10')]
        tumor_coords = []
        out = self.assert_nested_and_single_zip_equal(
            normal_coords, tumor_coords, gc_coords)
        self.assertEqual(out, [])

        tumor_coords = [self.pile_coord('chr1', 10, 'T10')]
        gc_coords = []
        out = self.assert_nested_and_single_zip_equal(
            normal_coords, tumor_coords, gc_coords)
        self.assertEqual(out, [])

    def test_three_way_zip_boundary_end_is_exclusive(self):
        normal_coords = [
            self.pile_coord('chr1', 100, 'N100'),
            self.pile_coord('chr1', 109, 'N109'),
            self.pile_coord('chr1', 110, 'N110'),
        ]
        tumor_coords = [
            self.pile_coord('chr1', 100, 'T100'),
            self.pile_coord('chr1', 109, 'T109'),
            self.pile_coord('chr1', 110, 'T110'),
        ]
        gc_coords = [
            self.gc_coord('chr1', 100, 110, '60'),
            self.gc_coord('chr1', 110, 120, '61'),
        ]
        out = self.assert_nested_and_single_zip_equal(
            normal_coords, tumor_coords, gc_coords)
        self.assertEqual([x[0][1] for x in out], [100, 109, 110])
        self.assertEqual([x[1][2] for x in out], ['60', '60', '61'])

    def test_three_way_zip_chromosome_transition_and_missing_positions(self):
        normal_coords = [
            self.pile_coord('chr1', 5, 'N5'),
            self.pile_coord('chr1', 6, 'N6'),
            self.pile_coord('chr2', 1, 'N2_1'),
        ]
        tumor_coords = [
            self.pile_coord('chr1', 6, 'T6'),
            self.pile_coord('chr2', 1, 'T2_1'),
        ]
        gc_coords = [
            self.gc_coord('chr1', 1, 50, '50'),
            self.gc_coord('chr2', 1, 50, '51'),
        ]
        out = self.assert_nested_and_single_zip_equal(
            normal_coords, tumor_coords, gc_coords)
        self.assertEqual([(c[0], c[1]) for c, _ in out], [('chr1', 6), ('chr2', 1)])
        self.assertEqual([x[1][2] for x in out], ['50', '51'])

    def test_three_way_zip_tumor_exhaustion_stops_output(self):
        normal_coords = [
            self.pile_coord('chr1', 1, 'N1'),
            self.pile_coord('chr1', 2, 'N2'),
            self.pile_coord('chr1', 3, 'N3'),
        ]
        tumor_coords = [self.pile_coord('chr1', 1, 'T1')]
        gc_coords = [self.gc_coord('chr1', 1, 100, '60')]
        out = self.assert_nested_and_single_zip_equal(
            normal_coords, tumor_coords, gc_coords)
        self.assertEqual([(c[0], c[1]) for c, _ in out], [('chr1', 1)])

    def test_three_way_zip_gc_window_alignment(self):
        normal_coords = [
            self.pile_coord('chr1', 5, 'N5'),
            self.pile_coord('chr1', 15, 'N15'),
        ]
        tumor_coords = [
            self.pile_coord('chr1', 5, 'T5'),
            self.pile_coord('chr1', 15, 'T15'),
        ]
        gc_coords = [self.gc_coord('chr1', 10, 20, '62')]
        out = self.assert_nested_and_single_zip_equal(
            normal_coords, tumor_coords, gc_coords)
        self.assertEqual([(c[0], c[1]) for c, _ in out], [('chr1', 15)])
        self.assertEqual([x[1][2] for x in out], ['62'])

    def assert_nested_and_single_zip_equal(
            self, normal_coords, tumor_coords, gc_coords):
        old = list(mpile2seqz.build_input_zip(
            iter(normal_coords),
            iter(tumor_coords),
            iter(gc_coords),
            impl='nested',
        ))
        new = list(mpile2seqz.build_input_zip(
            iter(normal_coords),
            iter(tumor_coords),
            iter(gc_coords),
            impl='three_way',
        ))
        self.assertEqual(old, new)
        return old

    @staticmethod
    def pile_coord(chromosome, position, data):
        return ((chromosome, position, position + 1), (data,))

    @staticmethod
    def gc_coord(chromosome, start, end, value):
        return ((chromosome, start, end), (value,))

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
