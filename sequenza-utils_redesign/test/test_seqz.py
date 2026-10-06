import random
import unittest

from sequenza.misc import ReferenceConsistencyError
from sequenza.seqz import (
    binned_seqz,
    binned_seqz_python,
    do_seqz,
    do_seqz_python,
    seqz_header,
)


class TestSeqz(unittest.TestCase):

    @staticmethod
    def pileup_record(ref, depth, pileup, quality):
        return (ref, depth, pileup, quality)

    @staticmethod
    def synthetic_pileup_record(ref, counts, forward_counts, low_quality_mask=None):
        bases = "ACGT"
        pileup = []
        quality = []
        for base, total, forward in zip(bases, counts, forward_counts):
            reverse = total - forward
            if base == ref:
                pileup.append("." * forward)
                pileup.append("," * reverse)
            else:
                pileup.append(base * forward)
                pileup.append(base.lower() * reverse)
            quality.append("I" * total)

        pileup_text = "".join(pileup)
        quality_text = list("".join(quality))
        if low_quality_mask is not None:
            for idx in low_quality_mask:
                if 0 <= idx < len(quality_text):
                    quality_text[idx] = "!"
        return (ref, len(pileup_text), pileup_text, "".join(quality_text))

    def assert_do_seqz_parity(self, data, **kwargs):
        self.assertEqual(do_seqz(data, **kwargs), do_seqz_python(data, **kwargs))

    @staticmethod
    def collect_binned_lines(chunks):
        lines = []
        for chunk in chunks:
            lines.extend(chunk.splitlines(True))
        return lines

    def assert_binned_seqz_parity(self, lines, window):
        self.assertEqual(
            self.collect_binned_lines(binned_seqz(iter(lines), window)),
            self.collect_binned_lines(binned_seqz_python(iter(lines), window)),
        )

    def test_do_seqz(self):
        self.normal = self.pileup_record(
            'T', 29, ',C.C,c,C,c,,,c,cCccC,c,,c,c,,',
            'BB/<FFFBFFFFFFBFFFF/7/7FBFFFF')
        self.tumor = self.pileup_record(
            'T', 46, 'c$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg',
            '/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</')
        data = (self.normal, self.tumor, '50')
        self.assert_do_seqz_parity(data)
        seqz_list = do_seqz(data)
        self.assertEqual(seqz_list[9], 'CT')
        self.normal = self.pileup_record(
            'T', 29, ',...,,,.,,,,,,,,.,,.,,,,,,,,,',
            'BB/<FFFBFFFFFFBFFFF/7/7FBFFFF')
        self.tumor = self.pileup_record(
            'T', 46, 'c$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg',
            '/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</')
        data = (self.normal, self.tumor, '50')
        self.assert_do_seqz_parity(data)
        seqz_list = do_seqz(data)
        self.assertEqual(seqz_list[9], 'T')
        self.assertEqual(seqz_list[10], 'C0.788')
        self.assertEqual(seqz_list[11], 'C0.231')

    def test_do_seqz_cpp_matches_python_reference_fuzz(self):
        rng = random.Random(0)
        for case_idx in range(250):
            ref = rng.choice("ACGT")
            normal_counts = [rng.randint(0, 12) for _ in range(4)]
            tumor_counts = [rng.randint(0, 12) for _ in range(4)]
            normal_forward = [rng.randint(0, count) for count in normal_counts]
            tumor_forward = [rng.randint(0, count) for count in tumor_counts]
            normal = self.synthetic_pileup_record(
                ref,
                normal_counts,
                normal_forward,
                [idx for idx in range(sum(normal_counts)) if rng.random() < 0.15],
            )
            tumor = self.synthetic_pileup_record(
                ref,
                tumor_counts,
                tumor_forward,
                [idx for idx in range(sum(tumor_counts)) if rng.random() < 0.15],
            )
            gc = rng.choice([13, 37, 50, "13", "37", "50"])
            params = {
                "depth_sum": rng.choice([0, 5, 20, 30]),
                "qlimit": rng.choice([33, 40, 53]),
                "hom_t": rng.choice([0.80, 0.85, 0.90]),
                "het_t": rng.choice([0.20, 0.25, 0.35]),
                "het_f": rng.choice([-0.2, -0.1, 0.1]),
            }
            data = (normal, tumor, gc)
            with self.subTest(case=case_idx, data=data, params=params):
                self.assert_do_seqz_parity(data, **params)

    def test_pre002_do_seqz_rejects_normal_tumor_reference_mismatch(self):
        data = (
            self.pileup_record('A', 1, '.', 'I'),
            self.pileup_record('C', 1, '.', 'I'),
            50,
        )
        with self.assertRaisesRegex(
                ReferenceConsistencyError,
                'normal/tumor reference-base mismatch'):
            do_seqz(data)
        with self.assertRaisesRegex(
                ValueError,
                'normal/tumor reference-base mismatch'):
            do_seqz_python(data)

    def test_pre004_malformed_qualities_are_rejected_before_depth_filter(self):
        valid = self.pileup_record('A', 20, '.' * 20, 'I' * 20)
        bad = self.pileup_record('A', 20, '.' * 20, 'I')
        for normal, tumor in ((bad, valid), (valid, bad)):
            with self.subTest(normal=normal, tumor=tumor):
                with self.assertRaisesRegex(ValueError, 'truncated qualities'):
                    do_seqz((normal, tumor, 50), depth_sum=1000)

    def test_header(self):
        header = seqz_header()
        self.assertEqual(len(header), 14)

    def test_binned_seqz_header_only(self):
        header_line = '\t'.join(seqz_header()) + '\n'
        self.assert_binned_seqz_parity([header_line], 50)
        out = self.collect_binned_lines(binned_seqz(iter([header_line]), 50))
        self.assertEqual(out, [header_line])

    def test_binned_seqz_cpp_matches_python_reference(self):
        header_line = '\t'.join(seqz_header()) + '\n'
        lines = [
            header_line,
            'chr1\t10\tA\t20\t22\t1.1\t0.6\t0.4\thom\t48\t20\tA\t.\t0\n',
            'chr1\t20\tA\t18\t21\t1.167\t0.7\t0.3\thet\t52\t18\tAC\tAG\t0\n',
            'chr1\t75\tA\t24\t18\t0.75\t0.8\t0.2\thom\t50\t24\tA\t.\t0\n',
            'chr2\t5\tC\t12\t12\t1.0\t1.0\t0\thom\t44\t12\tC\t.\t0\n',
        ]
        self.assert_binned_seqz_parity(lines, 50)

    def test_pre001_boundary_variant_uses_new_window_gc(self):
        header_line = '\t'.join(seqz_header()) + '\n'
        lines = [
            header_line,
            'chr1\t100\tA\t20\t20\t1.0\t1.0\t0\thom\t60\t20\tA\t.\t0\n',
            'chr1\t160\tG\t22\t22\t1.0\t0.7\t0.3\thet\t50\t22\tGA\t.\t0\n',
        ]
        expected = [
            header_line,
            'chr1\t100\tN\t20\t20\t1.0\t1.0\t0\thom\t60\t1\tN\t.\t0\n',
            'chr1\t160\tN\t22\t22\t1.0\t1.0\t0\thom\t50\t1\tN\t.\t0\n',
            'chr1\t160\tG\t22\t22\t1.0\t0.7\t0.3\thet\t50\t22\tGA\t.\t0\n',
        ]
        self.assertEqual(
            self.collect_binned_lines(binned_seqz_python(iter(lines), 50)),
            expected,
        )
        self.assertEqual(
            self.collect_binned_lines(binned_seqz(iter(lines), 50)),
            expected,
        )

    def test_pre001_chromosome_boundary_variant_uses_new_chromosome_gc(self):
        header_line = '\t'.join(seqz_header()) + '\n'
        lines = [
            header_line,
            'chr1\t100\tA\t20\t20\t1.0\t1.0\t0\thom\t60\t20\tA\t.\t0\n',
            'chr2\t1\tG\t22\t22\t1.0\t0.7\t0.3\thet\t40\t22\tGA\t.\t0\n',
        ]
        expected = [
            header_line,
            'chr1\t100\tN\t20\t20\t1.0\t1.0\t0\thom\t60\t1\tN\t.\t0\n',
            'chr2\t1\tN\t22\t22\t1.0\t1.0\t0\thom\t40\t1\tN\t.\t0\n',
            'chr2\t1\tG\t22\t22\t1.0\t0.7\t0.3\thet\t40\t22\tGA\t.\t0\n',
        ]
        self.assertEqual(
            self.collect_binned_lines(binned_seqz_python(iter(lines), 50)),
            expected,
        )
        self.assertEqual(
            self.collect_binned_lines(binned_seqz(iter(lines), 50)),
            expected,
        )

    def test_binned_seqz_cpp_matches_python_reference_fuzz(self):
        rng = random.Random(1)
        header_line = '\t'.join(seqz_header()) + '\n'
        chromosomes = ['chr1', 'chr2', 'chr3']
        for case_idx in range(100):
            lines = [header_line]
            for chromosome in chromosomes:
                position = 1
                for _ in range(rng.randint(3, 8)):
                    position += rng.randint(1, 40)
                    depth_normal = rng.randint(1, 60)
                    depth_tumor = rng.randint(1, 60)
                    depth_ratio = round(depth_tumor / float(depth_normal), 3)
                    gc = rng.randint(0, 100)
                    genotype = rng.choice(['hom', 'het'])
                    alleles_tumor = '.' if genotype == 'hom' and rng.random() < 0.7 else rng.choice(['AG', 'CT', 'A0.5:C0.5'])
                    lines.append(
                        '%s\t%i\tA\t%i\t%i\t%s\t0.6\t0.4\t%s\t%i\t%i\tA\t%s\t0\n' % (
                            chromosome,
                            position,
                            depth_normal,
                            depth_tumor,
                            depth_ratio,
                            genotype,
                            gc,
                            min(depth_normal, depth_tumor),
                            alleles_tumor,
                        )
                    )
            window = rng.choice([25, 50, 100])
            with self.subTest(case=case_idx, window=window):
                self.assert_binned_seqz_parity(lines, window)


if __name__ == '__main__':
    unittest.main()
