import unittest
import os
from sequenza.misc import xopen
from sequenza import c_pileup
from test import ensure_test_data_cache, file_required_for_tests


class TestPileup(unittest.TestCase):

    def setUp(self):
        ensure_test_data_cache()
        normal_path = file_required_for_tests('mpileup', 'testnorm.pileup.gz')
        if not os.path.isfile(normal_path):
            self.skipTest('missing test fixture: %s' % normal_path)
        with xopen(normal_path, 'rt') as test:
            for line in test:
                if line.startswith('12\t240965\t'):
                    self.test_het = line
                if line.startswith('17\t41629\t'):
                    self.test_mut = line
        self.test_het = self.test_het.split('\t')
        self.test_mut = self.test_mut.split('\t')

    def test_pileup_parser(self):
        test = c_pileup.acgt(pileup=self.test_het[4], quality=self.test_het[5],
                             depth=int(self.test_het[3]),
                             reference=self.test_het[2])
        self.assertEqual(test['Z'], [0, 29, 42, 0])
        self.assertEqual(test['A'], 0)
        self.assertEqual(test['C'], 36)
        self.assertEqual(test['G'], 44)
        self.assertEqual(test['T'], 0)

        test = c_pileup.acgt(pileup=self.test_mut[4], quality=self.test_mut[5],
                             depth=int(self.test_mut[3]),
                             reference=self.test_mut[2])
        self.assertEqual(test['Z'], [0, 2, 0, 1])
        self.assertEqual(test['A'], 0)
        self.assertEqual(test['C'], 16)
        self.assertEqual(test['G'], 0)
        self.assertEqual(test['T'], 13)


class TestPileupGrammar(unittest.TestCase):

    def test_malformed_qualities_and_markers_are_rejected(self):
        for bases, qualities in (
                ('.' * 20, 'I'), ('.', 'II'), ('<A', 'I'), ('#A', 'I'),
                ('^', 'I'), ('^I', 'I'), ('$A', 'I'), ('.$$', 'I'),
                ('.+', 'I'), ('.+0', 'I'), ('.+2A', 'I'),
                ('.+99999999999999999999A', 'I'), ('.-1*', 'I'),
                ('.', ' '), ('?', 'I')):
            with self.subTest(bases=bases, qualities=qualities):
                with self.assertRaises(ValueError):
                    c_pileup.acgt(pileup=bases, quality=qualities, depth=20,
                                  reference='C')

    def test_indels_and_read_markers_do_not_consume_qualities(self):
        result = c_pileup.acgt(pileup='^].+3A*#-2nn$A', quality='I!',
                              depth=2, reference='C')
        self.assertEqual([result[base] for base in 'ACGT'], [0, 1, 0, 0])

    def test_reverse_deletion_consumes_quality_without_counting(self):
        result = c_pileup.acgt(pileup='#A', quality='I!', depth=2, reference='C')
        self.assertEqual([result[base] for base in 'ACGT'], [0, 0, 0, 0])

    def test_zero_depth_and_text_line_endings(self):
        for bases, qualities, depth in (('*', '*', 0), ('', '', 0),
                                        ('.', '!\n', 1), ('.', '!\r\n', 1)):
            with self.subTest(bases=bases, qualities=qualities):
                result = c_pileup.acgt(pileup=bases, quality=qualities,
                                      depth=depth, reference='C')
                self.assertEqual([result[base] for base in 'ACGT'], [0, 0, 0, 0])

    def test_reference_skips_consume_quality_without_counting(self):
        for skip in ('<', '>'):
            with self.subTest(skip=skip):
                result = c_pileup.acgt(
                    pileup=skip + 'A',
                    quality='I!',
                    depth=2,
                    reference='C',
                    qlimit=53,
                )
                self.assertEqual(result['A'], 0)
                self.assertEqual(result['C'], 0)
                self.assertEqual(result['G'], 0)
                self.assertEqual(result['T'], 0)


if __name__ == '__main__':
    unittest.main()
