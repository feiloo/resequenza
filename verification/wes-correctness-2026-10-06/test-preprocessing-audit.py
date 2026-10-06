import importlib.util
from pathlib import Path
import unittest

spec = importlib.util.spec_from_file_location(
    "wes_audit", Path(__file__).with_name("check-preprocessing.py"))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class Reference:
    def fetch(self, chromosome, start, end):
        return "A" * (end - start + 1)

    def gc(self, chromosome, position):
        return 50


class OracleTests(unittest.TestCase):
    def test_reference_skips_consume_quality(self):
        for token in "<>*#":
            counts, _ = audit.parse_bases(("C", 2, token + "A", "I!"))
            self.assertEqual(counts, dict.fromkeys("ACGT", 0))

    def test_indel_and_read_markers_do_not_consume_quality(self):
        counts, strand = audit.parse_bases(("A", 2, "^].+2ttC$", "II"))
        self.assertEqual(counts, dict(A=1, C=1, G=0, T=0))
        self.assertEqual(strand, counts)

    def test_malformed_pileup_fails(self):
        for bases, qualities in [(".+2t", "I"), (".C", "I"), (".", "II")]:
            with self.subTest(bases=bases, qualities=qualities):
                with self.assertRaises(RuntimeError):
                    audit.parse_bases(("A", 2, bases, qualities))

    def test_heterozygous_expected_values(self):
        normal = ("A", 20, "." * 10 + "C" * 10, "I" * 20)
        tumor = ("A", 40, "." * 30 + "C" * 10, "I" * 40)
        self.assertEqual(audit.raw_seqz("chr1", 52, normal, tumor, Reference()),
                         ["chr1", 52, "A", 20, 40, 2.0, 0.75, 0.25,
                          "het", 50, 40, "AC", ".", "0"])

    def test_low_depth_is_excluded(self):
        self.assertIsNone(audit.raw_seqz("chr1", 1, ("A", 1, ".", "I"),
                                        ("A", 1, ".", "I"), Reference()))

    def test_reference_mismatch_fails(self):
        with self.assertRaises(RuntimeError):
            audit.raw_seqz("chr1", 1, ("A", 20, "." * 20, "I" * 20),
                           ("C", 20, "." * 20, "I" * 20), Reference())

    def test_wrong_gc_does_not_pass_comparison(self):
        row = ["chr1", 1, "N", 20, 40, 2.0, 1.0, 0, "hom", 50, 1, "N", ".", "0"]
        altered = list(row)
        altered[9] = 60
        with self.assertRaises(RuntimeError):
            audit.equal_rows(row, altered, "deliberately corrupted GC")


if __name__ == "__main__":
    unittest.main(verbosity=2)
