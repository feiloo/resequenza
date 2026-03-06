import unittest
from sequenza.seqz import do_seqz, seqz_header, binned_seqz


class TestSeqz(unittest.TestCase):

    @staticmethod
    def pileup_record(ref, depth, pileup, quality):
        return (ref, depth, pileup, quality)

    @staticmethod
    def pileup_line(ref, depth, pileup, quality):
        return '%s\t%s\t%s\t%s' % (ref, depth, pileup, quality)

    def test_do_seqz(self):
        self.normal = self.pileup_record(
            'T', 29, ',C.C,c,C,c,,,c,cCccC,c,,c,c,,',
            'BB/<FFFBFFFFFFBFFFF/7/7FBFFFF')
        self.tumor = self.pileup_record(
            'T', 46, 'c$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg',
            '/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</')
        data = (self.normal, self.tumor, '50')
        seqz_list = do_seqz(data)
        self.assertEqual(seqz_list[9], 'CT')
        self.normal = self.pileup_record(
            'T', 29, ',...,,,.,,,,,,,,.,,.,,,,,,,,,',
            'BB/<FFFBFFFFFFBFFFF/7/7FBFFFF')
        self.tumor = self.pileup_record(
            'T', 46, 'c$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg',
            '/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</')
        data = (self.normal, self.tumor, '50')
        seqz_list = do_seqz(data)
        self.assertEqual(seqz_list[9], 'T')
        self.assertEqual(seqz_list[10], 'C0.788')
        self.assertEqual(seqz_list[11], 'C0.231')
        data = (
            self.normal,
            self.tumor,
            '50',
            self.pileup_line(*self.tumor),
        )
        seqz_list = do_seqz(data)
        self.assertEqual(seqz_list[1], seqz_list[2])
        self.assertEqual(seqz_list[9], 'T')
        self.assertEqual(seqz_list[10], 'C0.788')
        self.assertEqual(seqz_list[11], 'C0.231')

    def test_header(self):
        header = seqz_header()
        self.assertEqual(len(header), 14)

    def test_binned_seqz_header_only(self):
        header_line = '\t'.join(seqz_header()) + '\n'
        out = list(binned_seqz(iter([header_line]), 50))
        self.assertEqual(out, [header_line])


if __name__ == '__main__':
    unittest.main()
