import unittest
import sys
import os
import glob
import io
import time
import tempfile
import textwrap
import multiprocessing as mp
from types import SimpleNamespace
from contextlib import redirect_stderr
import sequenza.main
import sequenza.misc
import sequenza.mpile2seqz_binning
from sequenza import c_seqz
from sequenza.misc import ReferenceConsistencyError
from test import ensure_test_data_cache, file_required_for_tests


def _run_reference_preflight_child(kwargs):
    c_seqz.run_mpile2seqz_binning(**kwargs)


class TestCanonicalRegionSelection(unittest.TestCase):

    @staticmethod
    def _regions(chromosomes):
        return [(chromosome, chromosome) for chromosome in chromosomes]

    def _resolve(self, normal, tumor):
        return c_seqz.resolve_region_selection(
            normal_regions=self._regions(normal),
            tumor_regions=self._regions(tumor),
            chromosome_selection='canonical24',
            normal_label='normal',
            tumor_label='tumor',
        )

    def test_canonical24_accepts_22_23_and_24_chromosome_inputs(self):
        autosomes = ['chr%s' % chromosome for chromosome in range(1, 23)]

        self.assertEqual(self._resolve(autosomes, autosomes),
                         self._regions(autosomes))
        self.assertEqual(self._resolve(autosomes + ['chrX', 'chrY'],
                                       autosomes + ['chrX']),
                         self._regions(autosomes + ['chrX']))
        self.assertEqual(self._resolve(autosomes + ['chrX', 'chrY'],
                                       autosomes + ['chrX', 'chrY']),
                         self._regions(autosomes + ['chrX', 'chrY']))

    def test_canonical24_rejects_a_missing_autosome(self):
        autosomes = ['chr%s' % chromosome for chromosome in range(1, 23)]
        with self.assertRaisesRegex(Exception, 'chr22'):
            self._resolve(autosomes, autosomes[:-1])


class TestReferenceConsistencyPreflight(unittest.TestCase):

    @staticmethod
    def _write_executable(path, body):
        with open(path, 'wt') as handle:
            handle.write(textwrap.dedent(body).lstrip())
        os.chmod(path, 0o755)

    def _fixture(self, tmpdir, normal_ref='A', tumor_ref='A', fasta='A'):
        normal = os.path.join(tmpdir, 'normal.pileup')
        tumor = os.path.join(tmpdir, 'tumor.pileup')
        reference = os.path.join(tmpdir, 'reference.fa')
        tabix = os.path.join(tmpdir, 'tabix')
        samtools = os.path.join(tmpdir, 'samtools')
        out_prefix = os.path.join(tmpdir, 'sample.seqz')

        with open(normal, 'wt') as handle:
            handle.write('chr1\t1\t%s\t1\t.\tI\n' % normal_ref)
        with open(tumor, 'wt') as handle:
            handle.write('chr1\t1\t%s\t1\t.\tI\n' % tumor_ref)
        with open(reference, 'wt') as handle:
            handle.write('>chr1\n%s\n' % fasta)
        with open(reference + '.fai', 'wt') as handle:
            handle.write('chr1\t%s\t6\t%s\t%s\n' % (
                len(fasta), len(fasta), len(fasta) + 1))

        self._write_executable(tabix, r'''
            #!/usr/bin/env python3
            import pathlib
            import sys

            args = sys.argv[1:]
            if args[0] == '-f':
                pathlib.Path(args[-1] + '.tbi').write_text('index\n')
            elif args[0] == '-l':
                print('chr1')
            else:
                path, region = args
                with open(path, 'rt') as handle:
                    for line in handle:
                        if line.startswith(region + '\t'):
                            sys.stdout.write(line)
        ''')
        self._write_executable(samtools, r'''
            #!/usr/bin/env python3
            import pathlib
            import sys

            pathlib.Path(sys.argv[0] + '.called').write_text('called\n')
            sys.exit(97)
        ''')
        return normal, tumor, reference, tabix, samtools, out_prefix

    def _parallel_fixture(self, tmpdir, chromosome_count=8):
        normal = os.path.join(tmpdir, 'normal.pileup')
        tumor = os.path.join(tmpdir, 'tumor.pileup')
        reference = os.path.join(tmpdir, 'reference.fa')
        tabix = os.path.join(tmpdir, 'tabix')
        samtools = os.path.join(tmpdir, 'samtools-must-not-run')
        out_prefix = os.path.join(tmpdir, 'parallel.seqz')
        regions = ['chr%s' % index
                   for index in range(1, chromosome_count + 1)]
        sequence_length = (1024 * 1024) + 1
        sequence = 'A' * sequence_length
        line_bases = 80
        fai_lines = []
        byte_offset = 0

        with open(reference, 'wt') as fasta_handle:
            for region in regions:
                header = '>%s\n' % region
                fasta_handle.write(header)
                byte_offset += len(header)
                sequence_offset = byte_offset
                for start in range(0, sequence_length, line_bases):
                    line = sequence[start:start + line_bases] + '\n'
                    fasta_handle.write(line)
                    byte_offset += len(line)
                fai_lines.append('%s\t%s\t%s\t%s\t%s\n' % (
                    region,
                    sequence_length,
                    sequence_offset,
                    line_bases,
                    line_bases + 1,
                ))
        with open(reference + '.fai', 'wt') as fai_handle:
            fai_handle.writelines(fai_lines)

        pileup_lines = []
        for region in regions:
            pileup_lines.extend([
                '%s\t1\tA\t1\t.\tI\n' % region,
                '%s\t%s\tA\t1\t.\tI\n' % (region, sequence_length),
            ])
        for path in (normal, tumor):
            with open(path, 'wt') as pileup_handle:
                pileup_handle.writelines(pileup_lines)

        self._write_executable(tabix, r'''
            #!/usr/bin/env python3
            import pathlib
            import sys

            args = sys.argv[1:]
            if args[0] == '-f':
                pathlib.Path(args[-1] + '.tbi').write_text('index\n')
            elif args[0] == '-l':
                seen = set()
                with open(args[-1], 'rt') as handle:
                    for line in handle:
                        region = line.split('\t', 1)[0]
                        if region not in seen:
                            print(region)
                            seen.add(region)
            else:
                path, region = args
                with open(path, 'rt') as handle:
                    for line in handle:
                        if line.startswith(region + '\t'):
                            sys.stdout.write(line)
        ''')
        self._write_executable(samtools, r'''
            #!/usr/bin/env python3
            import pathlib
            import sys

            pathlib.Path(sys.argv[0] + '.called').write_text('called\n')
            sys.exit(97)
        ''')
        return {
            'normal': normal,
            'tumor': tumor,
            'tabix': tabix,
            'samtools': samtools,
            'out_prefix': out_prefix,
            'reference': reference,
            'reference_profile': 'none',
            'regions': regions,
            'nproc': chromosome_count,
            'window': 1,
            'gc_window': 1024 * 1024,
        }, samtools, out_prefix, regions

    def _run(self, fixture, reference_profile='none'):
        normal, tumor, reference, tabix, samtools, out_prefix = fixture
        return c_seqz.run_mpile2seqz_binning(
            normal=normal,
            tumor=tumor,
            tabix=tabix,
            samtools=samtools,
            out_prefix=out_prefix,
            reference=reference,
            reference_profile=reference_profile,
            regions=['chr1'],
            nproc=1,
            window=1,
            gc_window=1,
        )

    def test_pre002_normal_tumor_mismatch_precedes_partition_commit(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = self._fixture(tmpdir, normal_ref='A', tumor_ref='C')
            partition = fixture[-1] + '_chr1'
            with open(partition, 'wt') as handle:
                handle.write('sentinel\n')
            with self.assertRaisesRegex(
                    ReferenceConsistencyError,
                    'normal/tumor reference-base mismatch at chr1:1'):
                self._run(fixture)
            with open(partition, 'rt') as handle:
                self.assertEqual(handle.read(), 'sentinel\n')

    def test_pre002_uses_htslib_without_invoking_samtools(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = self._fixture(tmpdir)
            self._run(fixture)
            self.assertFalse(os.path.exists(fixture[4] + '.called'))

    def test_parallel_preflight_uses_isolated_htslib_handles(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            kwargs, samtools, out_prefix, regions = self._parallel_fixture(tmpdir)
            context = mp.get_context('spawn')
            process = context.Process(
                target=_run_reference_preflight_child,
                args=(kwargs,),
            )
            process.start()
            process.join(30)
            if process.is_alive():
                process.terminate()
                process.join(5)
                self.fail('parallel reference preflight exceeded 30 seconds')
            self.assertEqual(process.exitcode, 0)
            self.assertFalse(os.path.exists(samtools + '.called'))
            for region in regions:
                self.assertTrue(os.path.isfile(out_prefix + '_' + region))

    def test_pre002_pileup_fasta_mismatch_precedes_partition_commit(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = self._fixture(
                tmpdir, normal_ref='A', tumor_ref='A', fasta='C')
            partition = fixture[-1] + '_chr1'
            with open(partition, 'wt') as handle:
                handle.write('sentinel\n')
            with self.assertRaisesRegex(
                    ReferenceConsistencyError,
                    'pileup/FASTA reference-base mismatch at chr1:1'):
                self._run(fixture)
            with open(partition, 'rt') as handle:
                self.assertEqual(handle.read(), 'sentinel\n')

    def test_pre002_grch38_profile_rejects_wrong_canonical_length(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = self._fixture(tmpdir)
            with self.assertRaisesRegex(
                    ReferenceConsistencyError,
                    'GRCh38 contig length mismatch for chr1'):
                self._run(fixture, reference_profile='grch38')

    def test_pre002_grch38_profile_accepts_canonical_primary_length(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = self._fixture(tmpdir)
            reference = fixture[2]
            with open(reference + '.fai', 'wt') as handle:
                handle.write('chr1\t248956422\t6\t1\t2\n')
            # This test exercises only profile-length acceptance. Keep the
            # synthetic one-base FASTA out of the base-fetch path rather than
            # claiming that it contains a full GRCh38 chr1 sequence.
            for pileup in fixture[:2]:
                with open(pileup, 'wt'):
                    pass
            self._run(fixture, reference_profile='grch38')
            self.assertTrue(os.path.isfile(fixture[-1] + '_chr1'))


class TestCommands(unittest.TestCase):

    @staticmethod
    def _seqz_part(prefix, chromosome):
        chr_name = str(chromosome)
        if not chr_name.startswith('chr'):
            chr_name = 'chr%s' % chr_name
        return '%s_%s' % (prefix, chr_name)

    @staticmethod
    def _semaphore_unavailable():
        try:
            mp.Lock()
            return False
        except PermissionError as exc:
            return getattr(exc, 'errno', None) == 13

    @staticmethod
    def _wait_for_part_file(path, timeout=2.0):
        deadline = time.time() + timeout
        last_header = ''
        while time.time() < deadline:
            if os.path.isfile(path):
                with open(path, 'rt') as fh:
                    last_header = fh.readline().strip()
                if last_header:
                    return last_header
            time.sleep(0.05)
        return last_header

    def setUp(self):
        ensure_test_data_cache()
        self.mpn = file_required_for_tests('mpileup', 'testnorm.pileup.gz')
        self.mpt = file_required_for_tests('mpileup', 'testtum.pileup.gz')
        self.ref_fasta = file_required_for_tests('fasta', 'subset.fa.gz')

        self.seqz_pipe_bin200 = file_required_for_tests('tmp', 'test_pipe_bin200.seqz')
        self.seqz_pipe_bin200_parallel = file_required_for_tests('tmp', 'test_pipe_bin200_parallel.seqz')
        self.seqz_pipe_bin50 = file_required_for_tests('tmp', 'test_pipe_bin50.seqz')
        self.seqz_pipe_bin_part12 = file_required_for_tests('tmp', 'test_pipe_bin50_part_12.seqz')
        self.argv = sys.argv

        for out_file in (
                self.seqz_pipe_bin200,
                self.seqz_pipe_bin200_parallel,
                self.seqz_pipe_bin50,
                self.seqz_pipe_bin_part12):
            for suffix in ('', '.tbi', '.csi'):
                try:
                    os.remove(out_file + suffix)
                except FileNotFoundError:
                    pass
            for part_file in glob.glob(out_file + '_chr*'):
                try:
                    os.remove(part_file)
                except FileNotFoundError:
                    pass

        required = [self.mpn, self.mpt, self.ref_fasta]
        missing = [p for p in required if not os.path.isfile(p)]
        if missing:
            self.skipTest('missing test fixtures: %s' % ', '.join(missing))

    def test_pileup_seqz(self):
        # Primary redesign workflow: combined in-memory conversion + binning.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-C', '12',
                    '-o', self.seqz_pipe_bin200]
        sequenza.main.main()
        header = self._wait_for_part_file(
            self._seqz_part(self.seqz_pipe_bin200, '12'))
        self.assertTrue(header.startswith('chromosome\tposition'))

    def test_pileup_seqz_region(self):
        # Primary redesign workflow: combined in-memory conversion + binning.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '50', '--parallel', '1', '-C', '12', '-o', self.seqz_pipe_bin_part12]
        sequenza.main.main()
        header = self._wait_for_part_file(
            self._seqz_part(self.seqz_pipe_bin_part12, '12'))
        self.assertTrue(header.startswith('chromosome\tposition'))

    def test_seqz_binning(self):
        # Use the combined command instead of two-step preprocessing.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '50', '--parallel', '1', '-C', '12',
                    '-o', self.seqz_pipe_bin50]
        sequenza.main.main()
        header = self._wait_for_part_file(
            self._seqz_part(self.seqz_pipe_bin50, '12'))
        self.assertTrue(header.startswith('chromosome\tposition'))

    def test_mpile2seqz_binning_auto_requires_chr_prefix(self):
        # Test fixtures use numeric chromosome names (7/12/17). Automatic
        # region selection now requires chr-prefixed naming.
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-o', self.seqz_pipe_bin200]
        with redirect_stderr(io.StringIO()):
            rc = sequenza.main.main()
        self.assertEqual(rc, 20)

    def test_filter_auto_regions_ignores_noncanonical_chr_contigs_with_warning(self):
        with redirect_stderr(io.StringIO()) as stderr:
            kept = sequenza.mpile2seqz_binning.filter_auto_regions(
                ['chr1', 'chrM', 'chr2', 'chrMT', 'chrX',
                 'chrUn_KI270442v1', 'chrEBV'],
                'test.pileup.gz',
                log=None,
            )
        self.assertEqual(kept, ['chr1', 'chr2', 'chrX'])
        self.assertIn(
            'Ignoring noncanonical chr-prefixed contigs',
            stderr.getvalue(),
        )
        self.assertIn('chrEBV', stderr.getvalue())
        self.assertIn('chrM', stderr.getvalue())
        self.assertIn('chrMT', stderr.getvalue())
        self.assertIn('chrUn_KI270442v1', stderr.getvalue())

    def test_filter_auto_regions_optionally_ignores_nonchr_contigs_with_warning(self):
        with redirect_stderr(io.StringIO()) as stderr:
            kept = sequenza.mpile2seqz_binning.filter_auto_regions(
                ['chr1', 'CMV', 'chr2', 'HPV16', 'chrX'],
                'test.pileup.gz',
                log=None,
                ignore_nonchr_contigs=True,
            )
        self.assertEqual(kept, ['chr1', 'chr2', 'chrX'])
        self.assertIn('Ignoring non-chr contigs', stderr.getvalue())
        self.assertIn('CMV', stderr.getvalue())
        self.assertIn('HPV16', stderr.getvalue())

    def test_tabix_list_chromosomes_missing_binary_raises_dependency_error(self):
        with self.assertRaises(sequenza.misc.DependencyError):
            sequenza.mpile2seqz_binning.tabix_list_chromosomes(
                '__definitely_missing_tabix_binary__',
                self.mpn,
            )

    def test_prepare_parallel_prerequisites_missing_binary_raises_dependency_error(self):
        args = SimpleNamespace(
            tabix='__definitely_missing_tabix_binary__',
            normal=self.mpn,
            tumor=self.mpt,
        )
        with self.assertRaises(sequenza.misc.DependencyError):
            sequenza.mpile2seqz_binning.prepare_parallel_prerequisites(args)

    def test_mpile2seqz_binning(self):
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '--parallel', '1', '-C', '12',
                    '-o', self.seqz_pipe_bin200]
        sequenza.main.main()

        part_file = self._seqz_part(self.seqz_pipe_bin200, '12')
        header = self._wait_for_part_file(part_file)
        self.assertTrue(header.startswith('chromosome\tposition'))

    def test_mpile2seqz_binning_parallel(self):
        # Serial and parallel merged-mode outputs must be identical.
        regions = ['7', '12', '17']
        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '-C'] + regions + ['--parallel', '1',
                    '-o', self.seqz_pipe_bin200]
        sequenza.main.main()

        sys.argv = ['main',
                    '--reference', self.ref_fasta, '-t', self.mpt, '-n', self.mpn,
                    '-w', '200', '-C'] + regions + ['--parallel', '2',
                    '-o', self.seqz_pipe_bin200_parallel]
        with redirect_stderr(io.StringIO()):
            rc = sequenza.main.main()
        if rc != 0:
            if self._semaphore_unavailable():
                self.skipTest('multiprocessing semaphores unavailable in environment')
            self.fail('parallel run failed with exit code %s' % rc)

        for region in regions:
            left_part = self._seqz_part(self.seqz_pipe_bin200, region)
            right_part = self._seqz_part(self.seqz_pipe_bin200_parallel, region)
            self.assertTrue(
                self._wait_for_part_file(left_part).startswith(
                    'chromosome\tposition'))
            self.assertTrue(
                self._wait_for_part_file(right_part).startswith(
                    'chromosome\tposition'))
            with open(left_part, 'rt') as left, open(right_part, 'rt') as right:
                self.assertEqual(left.read(), right.read())

    def tearDown(self):
        sys.argv = self.argv


class TestPartitionCleanup(unittest.TestCase):

    def test_cleanup_partition_outputs_matches_only_owned_files(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            prefix = os.path.join(tmpdir, 'sample.small.seqz')
            matching = [
                prefix + '_chr1',
                prefix + '_chr2',
                prefix + '_chr1.tmp.123.1',
            ]
            nonmatching = [
                prefix,
                prefix + '.log',
                prefix + '_chr_notes',
                prefix + '_chr1.notes',
                prefix + '_chr1.tmp.notes',
                os.path.join(tmpdir, 'other.small.seqz_chr1'),
            ]
            for path in matching + nonmatching:
                with open(path, 'wt') as fh:
                    fh.write('x\n')

            sequenza.mpile2seqz_binning.cleanup_partition_outputs(prefix)

            for path in matching:
                self.assertFalse(os.path.exists(path))
            for path in nonmatching:
                self.assertTrue(os.path.exists(path))

    def test_failed_partition_write_does_not_commit_partial_output(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            prefix = os.path.join(tmpdir, 'sample.small.seqz')
            region = SimpleNamespace(query='chr1', chromosome='chr1')
            with self.assertRaises(Exception):
                c_seqz.write_binned_seqz(
                    normal=os.path.join(tmpdir, 'normal.pileup.gz'),
                    tumor=os.path.join(tmpdir, 'tumor.pileup.gz'),
                    tabix=os.path.join(tmpdir, 'missing-tabix'),
                    out_prefix=prefix,
                    regions=[region],
                    gc_windows={'chr1': ([1], [50])},
                    nproc=1,
                    depth_sum=20,
                    qlimit=53,
                    hom_t=0.9,
                    het_t=0.25,
                    het_f=-0.2,
                    window=50,
                    gc_window=50,
                )

            self.assertFalse(os.path.exists(prefix + '_chr1'))
            self.assertEqual(glob.glob(prefix + '_chr1.tmp.*'), [])


if __name__ == '__main__':
    unittest.main()
