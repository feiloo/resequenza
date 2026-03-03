from contextlib import closing
from concurrent.futures import (
    ThreadPoolExecutor,
    ProcessPoolExecutor,
    as_completed,
)
from array import array
from types import SimpleNamespace
import os
import shutil
import subprocess

from sequenza.misc import countN, split_coordinates, xopen
from sequenza.fasta import Fasta
from sequenza.izip import zip_coordinates
from sequenza.seqz import binned_seqz, do_seqz, seqz_header
from sequenza.samtools import indexed_pileup


def canonical_chr_list():
    return ['chr%s' % x for x in list(range(1, 23)) + ['X', 'Y']]


def canonical_nochr_list():
    return [str(x) for x in list(range(1, 23)) + ['X', 'Y']]


def enforce_chr_naming_convention(chroms, label):
    nochr = [c for c in canonical_nochr_list() if c in set(chroms)]
    if not nochr:
        return
    raise Exception(
        'Detected non-chr chromosome naming in %s: %s. '
        'This workflow requires chr-prefixed canonical chromosomes '
        '(chr1..chr22, chrX, chrY). '
        'Please regenerate/reheader inputs to chr naming.'
        % (label, ', '.join(nochr)))


def add_mpile2seqz_binning_args(parser):
    parser_input = parser.add_argument_group(
        title='Input/Output',
        description='Input and output files.')
    parser_genotype = parser.add_argument_group(
        title='Genotype',
        description='Options regarding the genotype filtering.')
    parser_subset = parser.add_argument_group(
        title='Subset indexed files',
        description='Option regarding tabix and pileup indexes.')
    parser_qualitysets = parser.add_argument_group(
        title='Quality and Format',
        description='Options that change the quality threshold and format.')
    parser_binning = parser.add_argument_group(
        title='Binning',
        description='Options for seqz binning.')

    parser_input.add_argument(
        '-n', '--normal', dest='normal', required=True,
        help='Name of the indexed pileup file from the reference/normal sample')
    parser_input.add_argument(
        '-t', '--tumor', dest='tumor', required=True,
        help='Name of the indexed pileup file from the tumor sample')
    parser_input.add_argument(
        '--reference', '--fasta', dest='reference', required=True,
        help=('Reference FASTA used to build in-memory GC windows '
              'for preprocessing.'))
    parser_input.add_argument(
        '-o', '--output', dest='out', default='-',
        help=('Output prefix. This command writes one file per chromosome as '
              '<prefix>_chrXX. Default STDOUT is not supported.'))
    parser_input.add_argument(
        '-n2', '--normal2', dest='normal2', type=str, default=None,
        help=('Optional pileup file used to compute depth.normal and '
              'depth-ratio, instead of using the normal pileup.'))

    parser_subset.add_argument(
        "-C", '--chromosome', dest='chr', nargs="+", default=[],
        help=('Restrict processing to one or more chromosomes/regions. '
              'Format: chr or chr:start-end'))
    parser_subset.add_argument(
        '--parallel', dest='nproc', type=int,
        default=(os.cpu_count() or 1),
        help=('Number of chromosome workers. When >1, processing is '
              'parallelized across chromosomes/regions. '
              'Default is all available CPU cores.'))
    parser_subset.add_argument(
        '--chromosome-selection', dest='chromosome_selection',
        choices=['intersection', 'canonical24'], default='intersection',
        help=('Chromosome selection mode when --chromosome is not set. '
              '"intersection" (default): use canonical chr-prefixed '
              'intersection across inputs; "canonical24": use fixed '
              'chr1..chr22,chrX,chrY and require all to exist in inputs.'))
    parser_subset.add_argument(
        "-T", '--tabix', dest='tabix', type=str, default="tabix",
        help='Path of the tabix binary. Default "tabix"')

    parser_qualitysets.add_argument(
        '-q', '--qlimit', dest='qlimit', default=20, type=int,
        help='Minimum nucleotide quality score for inclusion in counts.')
    parser_qualitysets.add_argument(
        '-f', '--qformat', dest='qformat', default="sanger",
        help=('Quality format, options are "sanger" or "illumina". '
              'This adds an offset of 33 or 64 respectively to qlimit.'))
    parser_qualitysets.add_argument(
        '-N', dest='n', type=int, default=20,
        help='Threshold to filter positions by sum of read depth.')
    parser_genotype.add_argument(
        '--hom', dest='hom', type=float, default=0.9,
        help='Threshold to select homozygous positions. Default 0.9.')
    parser_genotype.add_argument(
        '--het', dest='het', type=float, default=0.25,
        help='Threshold to select heterozygous positions. Default 0.25.')
    parser_genotype.add_argument(
        '--het_f', dest='het_f', type=float, default=-0.2,
        help=('Threshold of forward strand frequency for trusting heterozygous '
              'calls. Default -0.2 (disabled).'))

    parser_binning.add_argument(
        '-w', '--window', dest='window', type=int, default=50,
        help='Window size used for binning the seqz output. Default 50.')
    parser_binning.add_argument(
        '--gc-window', dest='gc_window', type=int, default=50,
        help=('Window size used for GC wiggle generation from reference '
              'FASTA. Default 50.'))

    return parser


def mpile2seqz_binning_args(parser, argv):
    add_mpile2seqz_binning_args(parser)
    return parser.parse_args(argv)


def run_mpile2seqz_binning(args, log=None):
    if log is not None:
        log.log.info('Start mpile2seqz_binning')
    if args.out == '-':
        raise Exception(
            'mpile2seqz_binning requires --output prefix; STDOUT is not '
            'supported when emitting per-chromosome files.')

    prepare_parallel_prerequisites(args)
    regions = resolve_regions_for_parallel(args)
    args.gc_windows = build_gc_windows_for_regions(
        reference=args.reference,
        window=args.gc_window,
        regions=regions)
    cleanup_partition_outputs(args.out)

    if args.nproc > 1 and len(regions) >= 2:
        write_parallel_binned_seqz(args, regions)
    else:
        if args.nproc > 1 and len(regions) < 2:
            if log is not None:
                log.log.info(
                    'Parallel worker count set to %s but <2 regions were '
                    'available; running in serial mode.', args.nproc)
        write_serial_binned_seqz(args, regions)


def resolve_regions_for_parallel(args):
    if args.chr:
        return list(args.chr)

    tabix_bin = resolved_tabix_path(args.tabix)
    normal_chroms = tabix_list_chromosomes(tabix_bin, args.normal)
    tumor_chroms = tabix_list_chromosomes(tabix_bin, args.tumor)
    enforce_chr_naming_convention(normal_chroms, args.normal)
    enforce_chr_naming_convention(tumor_chroms, args.tumor)
    normal_set = set(normal_chroms)
    tumor_set = set(tumor_chroms)
    canonical = canonical_chr_list()
    if args.normal2:
        normal2_chroms = tabix_list_chromosomes(tabix_bin, args.normal2)
        enforce_chr_naming_convention(normal2_chroms, args.normal2)
        normal2_set = set(normal2_chroms)
    else:
        normal2_set = None

    if args.chromosome_selection == 'canonical24':
        missing = []
        miss_normal = [c for c in canonical if c not in normal_set]
        miss_tumor = [c for c in canonical if c not in tumor_set]
        if miss_normal:
            missing.append('%s missing: %s' % (args.normal, ', '.join(miss_normal)))
        if miss_tumor:
            missing.append('%s missing: %s' % (args.tumor, ', '.join(miss_tumor)))
        if normal2_set is not None:
            miss_normal2 = [c for c in canonical if c not in normal2_set]
            if miss_normal2:
                missing.append('%s missing: %s' % (
                    args.normal2, ', '.join(miss_normal2)))
        if missing:
            raise Exception(
                'chromosome-selection=canonical24 requires all canonical '
                'chr-prefixed chromosomes in every input. %s' %
                ' | '.join(missing))
        return canonical

    if normal2_set is None:
        regions = [chrom for chrom in canonical
                   if chrom in normal_set and chrom in tumor_set]
    else:
        regions = [chrom for chrom in canonical
                   if chrom in normal_set and chrom in tumor_set and chrom in normal2_set]
    if len(regions) == 0:
        raise Exception(
            'No canonical chr-prefixed chromosome intersection found across '
            'inputs. normal=%s tumor=%s%s' % (
                args.normal, args.tumor,
                (' normal2=%s' % args.normal2) if args.normal2 else ''))
    return regions


def write_parallel_binned_seqz(args, regions):
    tasks = build_region_tasks(args, regions)
    worker_count = max(1, min(args.nproc, len(tasks)))
    with ProcessPoolExecutor(max_workers=worker_count) as pool:
        futures = [pool.submit(_mpile2seqz_binning_region_worker, task)
                   for task in tasks]
        for future in as_completed(futures):
            future.result()


def write_serial_binned_seqz(args, regions):
    tasks = build_region_tasks(args, regions)
    for task in tasks:
        _mpile2seqz_binning_region_worker(task)


def normalize_chromosome_label(region):
    region = str(region)
    chromosome = region.split(':', 1)[0]
    if chromosome.startswith('chr'):
        suffix = chromosome[3:]
    else:
        suffix = chromosome
    if suffix == '':
        raise Exception('Invalid chromosome label: %s' % region)
    return 'chr%s' % suffix


def output_part_path(prefix, chromosome_label):
    return '%s_%s' % (prefix, chromosome_label)


def cleanup_partition_outputs(prefix):
    out_dir = os.path.dirname(prefix) or '.'
    base = os.path.basename(prefix) + '_chr'
    if not os.path.isdir(out_dir):
        return
    for name in os.listdir(out_dir):
        if not name.startswith(base):
            continue
        path = os.path.join(out_dir, name)
        if os.path.isfile(path):
            os.remove(path)


def build_region_tasks(args, regions):
    tasks = []
    seen_labels = set()
    for region in regions:
        if ':' in str(region):
            raise Exception(
                'Coordinate regions are not supported by mpile2seqz_binning '
                'output mode. Use whole chromosomes (e.g. chr1 or 1).')
        chromosome_label = normalize_chromosome_label(region)
        if chromosome_label in seen_labels:
            raise Exception(
                'Duplicate chromosome after normalization: %s' %
                chromosome_label)
        seen_labels.add(chromosome_label)
        gc_data = region_gc_data(args.gc_windows, region)
        out_path = output_part_path(args.out, chromosome_label)
        tasks.append((
            args.normal, args.tumor, args.normal2, args.tabix,
            args.n, args.qlimit, args.qformat, args.hom,
            args.het, args.het_f, args.window, region, out_path,
            gc_data, args.gc_window))
    return tasks


def _mpile2seqz_binning_region_worker(task):
    (normal, tumor, normal2, tabix, depth_n, qlimit, qformat, hom,
     het, het_f, window, region, out_path, gc_data, gc_window) = task
    args = SimpleNamespace(
        normal=normal, tumor=tumor, normal2=normal2, tabix=tabix,
        n=depth_n, qlimit=qlimit, qformat=qformat, hom=hom, het=het,
        het_f=het_f, gc_data=gc_data, gc_window=gc_window)
    out_dir = os.path.dirname(out_path)
    if out_dir != '':
        os.makedirs(out_dir, exist_ok=True)
    with xopen(out_path, 'wt') as out:
        binned = binned_seqz(iter_raw_seqz_lines(args, [region]), window)
        for line in binned:
            out.write(line)
    return out_path


def iter_raw_seqz_lines(args, regions):
    yield '\t'.join(map(str, seqz_header())) + '\n'
    qlimit = parse_qlimit(args.qlimit, args.qformat)
    gc_iter = iter_gc_windows(args.gc_data, args.gc_window)

    if args.normal2:
        with open_pileup(args.normal, args.tabix, regions) as normal, \
                open_pileup(args.tumor, args.tabix, regions) as tumor, \
                open_pileup(args.normal2, args.tabix, regions) as alt_normal:
            mpup = zip_coordinates(
                split_coordinates(normal), split_coordinates(tumor))
            mpup_gc = zip_coordinates(mpup, gc_iter)
            alt_mpup = zip_coordinates(mpup_gc, split_coordinates(alt_normal))
            for line in seqz_lines(
                    alt_mpup, args.n, qlimit, args.hom, args.het, args.het_f):
                yield line
    else:
        with open_pileup(args.normal, args.tabix, regions) as normal, \
                open_pileup(args.tumor, args.tabix, regions) as tumor:
            mpup = zip_coordinates(
                split_coordinates(normal), split_coordinates(tumor))
            mpup_gc = zip_coordinates(mpup, gc_iter)
            for line in seqz_lines(
                    mpup_gc, args.n, qlimit, args.hom, args.het, args.het_f):
                yield line


def parse_qlimit(qlimit, qformat):
    if qformat == 'sanger':
        return qlimit + 33
    if qformat == 'illumina':
        return qlimit + 64
    raise Exception(
        'Supported quality format are only "illumina" and "sanger"(default).')


def seqz_lines(input_zip, depth_sum, qlimit, hom_t, het_t, het_f):
    for coordinate, data in input_zip:
        chromosome, position, _ = coordinate
        seqz_line = do_seqz(
            data, depth_sum=depth_sum, qlimit=qlimit,
            hom_t=hom_t, het_t=het_t, het_f=het_f)
        if seqz_line:
            yield '%s\t%i\t%s\n' % (
                chromosome, position, '\t'.join(map(str, seqz_line)))


def open_pileup(file_name, tabix_bin, regions):
    if len(regions) == 0:
        return xopen(file_name, 'rt')
    return closing(indexed_pileup(
        pileup=file_name, tabix_bin=tabix_bin, regions=regions))


def region_gc_data(gc_windows, region):
    chromosome = str(region).split(':', 1)[0]
    if chromosome not in gc_windows:
        available = sorted(gc_windows.keys())
        if len(available) > 10:
            avail_preview = ', '.join(available[:10]) + ', ...'
        else:
            avail_preview = ', '.join(available)
        raise Exception(
            'No in-memory GC windows for chromosome %s in region %s. '
            'This usually means FASTA chromosome names do not match pileup '
            'chromosome names. Available FASTA chromosomes: %s'
            % (chromosome, region, avail_preview))
    return (chromosome, gc_windows[chromosome][0], gc_windows[chromosome][1])


def iter_gc_windows(gc_data, gc_window):
    chromosome, starts, gc_values = gc_data
    for start, gc in zip(starts, gc_values):
        yield ((chromosome, int(start), int(start) + gc_window), (int(gc),))


def resolved_tabix_path(tabix_bin):
    tabix_path = shutil.which(tabix_bin)
    if tabix_path is None:
        raise Exception(
            'Please install tabix or provide tabix path in the '
            'appropriate argument')
    return tabix_path


def prepare_parallel_prerequisites(args):
    tabix_bin = resolved_tabix_path(args.tabix)
    files = []
    for file_name in [args.normal, args.tumor, args.normal2]:
        if file_name and file_name not in files:
            files.append(file_name)

    workers = max(1, len(files))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(tabix_index_pileup, tabix_bin, file_name)
                   for file_name in files]
        for future in futures:
            future.result()


def build_gc_windows_for_regions(reference, window, regions):
    needed = set(str(region).split(':', 1)[0] for region in regions)
    gc_windows = {}
    with xopen(reference, 'rt') as fa_file:
        stream_fasta = Fasta(fa_file, window)
        for seq in stream_fasta:
            if not seq:
                continue
            chromosome, start, end, nucleotides = seq
            if chromosome not in needed:
                continue
            if (end - start + 1) != window:
                continue
            if (100 * nucleotides.count('N') / window) >= 50:
                continue
            gc = int(round(countN(nucleotides, 'G'), 0) +
                     round(countN(nucleotides, 'C'), 0))
            if chromosome not in gc_windows:
                gc_windows[chromosome] = (array('I'), array('B'))
            starts, values = gc_windows[chromosome]
            starts.append(start)
            values.append(gc)
    missing = [chrom for chrom in sorted(needed) if chrom not in gc_windows]
    if missing:
        raise Exception(
            'Missing GC windows for chromosomes from FASTA: %s' %
            ', '.join(missing))
    return gc_windows


def tabix_index_pileup(tabix_bin, file_name):
    proc = subprocess.run(
        [tabix_bin, '-f', '-s', '1', '-b', '2', '-e', '2', file_name],
        check=False, capture_output=True, text=True)
    if proc.returncode != 0:
        stderr = proc.stderr.strip()
        if stderr == '':
            stderr = 'unknown error'
        raise Exception(
            'tabix indexing failed for %s: %s' % (file_name, stderr))


def tabix_list_chromosomes(tabix_bin, file_name):
    proc = subprocess.run(
        [tabix_bin, '-l', file_name], check=False,
        capture_output=True, text=True)
    if proc.returncode != 0:
        stderr = proc.stderr.strip()
        if stderr == '':
            stderr = 'unknown error'
        raise Exception(
            'tabix list failed for %s: %s' % (file_name, stderr))
    return [x for x in proc.stdout.splitlines() if x.strip()]
