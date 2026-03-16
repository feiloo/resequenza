import unittest
import os
import shutil
from array import array
from types import SimpleNamespace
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
            out = self.run_three_way_zip(
                list(mpile2seqz.split_coordinates(normal)),
                list(mpile2seqz.split_coordinates(tumor)),
                list(self.wig_coordinates(gc)),
            )
            res = out[0]
            self.assertEqual(res[1][2], 60)
            self.assertEqual(res[1][0][0], res[1][1][0])
            self.assertIsInstance(res[1][0][1], int)
            self.assertEqual(res[0][1], 223)
            res = out[1]
            self.assertEqual(res[1][2], 60)
            self.assertEqual(res[1][0][0], res[1][1][0])
            self.assertEqual(res[0][1], 224)

    def test_three_way_zip_real_data_is_nonempty(self):
        ensure_test_data_cache()
        normal_path = file_required_for_tests('mpileup', 'testnorm.pileup.gz')
        tumor_path = file_required_for_tests('mpileup', 'testtum.pileup.gz')
        gc_path = file_required_for_tests('gc', 'summary_gc50.wig.gz')
        required = [normal_path, tumor_path, gc_path]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))

        with misc.xopen(normal_path, 'rt') as normal, \
                misc.xopen(tumor_path, 'rt') as tumor, \
                misc.xopen(gc_path, 'rt') as gc:
            out = self.run_three_way_zip(
                list(mpile2seqz.split_coordinates(normal)),
                list(mpile2seqz.split_coordinates(tumor)),
                list(self.wig_coordinates(gc)),
            )
            self.assertGreater(len(out), 0)
            res = out[0]
            self.assertEqual(res[1][2], 60)
            self.assertEqual(res[1][0][0], res[1][1][0])
            self.assertEqual(res[0][1], 223)

    def test_split_coordinates_parses_record(self):
        line = 'chr1\t10\tA\t29\t.,.,\tFFFF\n'
        res = next(mpile2seqz.split_coordinates(iter([line])))
        self.assertEqual(res[0], ('chr1', 10))
        self.assertEqual(res[1][0], ('A', 29, '.,.,', 'FFFF'))

    def test_three_way_zip_empty_inputs(self):
        gc_coords = [self.gc_coord('chr1', 1, 100, '60')]
        normal_coords = [self.pile_coord('chr1', 10, 'N10')]
        tumor_coords = []
        out = self.run_three_way_zip(normal_coords, tumor_coords, gc_coords)
        self.assertEqual(out, [])

        tumor_coords = [self.pile_coord('chr1', 10, 'T10')]
        gc_coords = []
        out = self.run_three_way_zip(normal_coords, tumor_coords, gc_coords)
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
        out = self.run_three_way_zip(normal_coords, tumor_coords, gc_coords)
        self.assertEqual([x[0][1] for x in out], [100, 109, 110])
        self.assertEqual([x[1][2] for x in out], [60, 60, 61])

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
        out = self.run_three_way_zip(normal_coords, tumor_coords, gc_coords)
        self.assertEqual([(c[0], c[1]) for c, _ in out], [('chr1', 6), ('chr2', 1)])
        self.assertEqual([x[1][2] for x in out], [50, 51])

    def test_three_way_zip_tumor_exhaustion_stops_output(self):
        normal_coords = [
            self.pile_coord('chr1', 1, 'N1'),
            self.pile_coord('chr1', 2, 'N2'),
            self.pile_coord('chr1', 3, 'N3'),
        ]
        tumor_coords = [self.pile_coord('chr1', 1, 'T1')]
        gc_coords = [self.gc_coord('chr1', 1, 100, '60')]
        out = self.run_three_way_zip(normal_coords, tumor_coords, gc_coords)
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
        out = self.run_three_way_zip(normal_coords, tumor_coords, gc_coords)
        self.assertEqual([(c[0], c[1]) for c, _ in out], [('chr1', 15)])
        self.assertEqual([x[1][2] for x in out], [62])

    def test_iter_raw_seqz_lines_cpp_matches_python_reference(self):
        ensure_test_data_cache()
        if shutil.which('tabix') is None:
            self.skipTest('tabix not available')

        normal_path = file_required_for_tests('mpileup', 'testnorm.pileup.gz')
        tumor_path = file_required_for_tests('mpileup', 'testtum.pileup.gz')
        fasta_path = file_required_for_tests('fasta', 'subset.fa.gz')
        required = [normal_path, tumor_path, fasta_path]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))

        region = mpile2seqz.RegionSpec(query='12', chromosome='chr12')
        gc_windows = mpile2seqz.build_gc_windows_for_regions(
            fasta_path, 50, [region])
        args = SimpleNamespace(
            normal=normal_path,
            tumor=tumor_path,
            tabix='tabix',
            n=20,
            qlimit=20,
            qformat='sanger',
            hom=0.85,
            het=0.35,
            het_f=-0.1,
            gc_data=mpile2seqz.gc_data_for_region(gc_windows, region),
            gc_window=50,
        )

        py_lines = list(mpile2seqz.iter_raw_seqz_lines_python(args, [region.query]))
        cpp_lines = list(mpile2seqz.iter_raw_seqz_lines(args, [region.query]))
        self.assertEqual(cpp_lines, py_lines)

    def run_three_way_zip(self, normal_coords, tumor_coords, gc_coords):
        normal_by_chr = {}
        tumor_by_chr = {}
        gc_by_chr = {}

        for item in normal_coords:
            normal_by_chr.setdefault(item[0][0], []).append(item)
        for item in tumor_coords:
            tumor_by_chr.setdefault(item[0][0], []).append(item)
        for item in gc_coords:
            gc_by_chr.setdefault(item[0][0], []).append(item)

        chromosomes = sorted(
            set(gc_by_chr.keys()),
            key=mpile2seqz.chromosome_sort_key)
        out = []
        for chromosome in chromosomes:
            gc_chrom = gc_by_chr.get(chromosome, [])
            if len(gc_chrom) == 0:
                continue
            starts = array('I')
            values = array('B')
            gc_window = None
            for coord, data in gc_chrom:
                _, start, end = coord
                span = int(end) - int(start)
                if gc_window is None:
                    gc_window = span
                elif gc_window != span:
                    raise ValueError(
                        'mixed GC window sizes for chromosome %s' % chromosome)
                starts.append(int(start))
                values.append(int(data[0]))

            out.extend(list(mpile2seqz.zip_coordinates(
                iter(normal_by_chr.get(chromosome, [])),
                iter(tumor_by_chr.get(chromosome, [])),
                (chromosome, starts, values),
                gc_window=gc_window,
            )))
        return out

    @staticmethod
    def pile_coord(chromosome, position, data):
        return ((chromosome, position), (data,))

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
