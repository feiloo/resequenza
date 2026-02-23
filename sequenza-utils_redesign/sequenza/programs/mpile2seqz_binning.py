from contextlib import closing
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import os
import shutil
import subprocess

from sequenza.misc import split_coordinates, xopen
from sequenza.izip import zip_coordinates
from sequenza.wig import Wiggle
from sequenza.seqz import binned_seqz, do_seqz, seqz_header
from sequenza.samtools import indexed_pileup, tabix_seqz


def add_parser(subparsers, module_name):
    if module_name in subparsers.choices:
        return subparsers.choices[module_name]
    return subparsers.add_parser(
        module_name, add_help=False,
        help=('Process paired indexed pileups and emit binned seqz directly, '
              'without writing intermediate raw seqz files.'))


def mpile2seqz_binning_args(parser, argv):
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
        '-gc', dest='gc', required=True,
        help='The GC-content wiggle file')
    parser_input.add_argument(
        '-o', '--output', dest='out', default='-',
        help=('Name of the output file. To use gzip compression name the '
              'file ending in .gz. Default STDOUT.'))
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

    return parser.parse_args(argv)


def mpile2seqz_binning(subparsers, module_name, argv, log):
    log.log.info('Start %s', module_name)
    args = mpile2seqz_binning_args(add_parser(subparsers, module_name), argv)

    if args.nproc > 1:
        regions = resolve_regions_for_parallel(args)
    else:
        regions = []

    if args.nproc > 1 and len(regions) >= 2:
        write_parallel_binned_seqz(args, regions)
    else:
        if args.nproc > 1 and len(regions) < 2:
            log.log.info(
                'Parallel worker count set to %s but <2 regions were '
                'available; running in serial mode.', args.nproc)
        with xopen(args.out, 'wt', bgzip=True) as out:
            binned = binned_seqz(iter_all_seqz_lines(args), args.window)
            out.write(next(binned))
            for line in binned:
                out.write(line)

    if args.out.endswith('.gz'):
        tabix_seqz(args.out, args.tabix)


def resolve_regions_for_parallel(args):
    if args.chr:
        return list(args.chr)

    tabix_bin = shutil.which(args.tabix)
    if tabix_bin is None:
        return []
    try:
        proc = subprocess.run(
            [tabix_bin, '-l', args.normal],
            check=False, capture_output=True, text=True)
    except OSError:
        return []
    if proc.returncode != 0:
        return []
    return [x for x in proc.stdout.splitlines() if x.strip()]


def write_parallel_binned_seqz(args, regions):
    tasks = [(
        args.normal, args.tumor, args.gc, args.normal2, args.tabix,
        args.n, args.qlimit, args.qformat, args.hom,
        args.het, args.het_f, args.window, region)
        for region in regions]

    with xopen(args.out, 'wt', bgzip=True) as out:
        with ThreadPoolExecutor(max_workers=args.nproc) as pool:
            for idx, chunk in enumerate(pool.map(
                    _mpile2seqz_binning_region_worker, tasks)):
                if idx == 0:
                    out.write(chunk)
                else:
                    out.write(drop_header(chunk))


def _mpile2seqz_binning_region_worker(task):
    (normal, tumor, gc, normal2, tabix, depth_n, qlimit, qformat, hom,
     het, het_f, window, region) = task
    args = SimpleNamespace(
        normal=normal, tumor=tumor, gc=gc, normal2=normal2, tabix=tabix,
        n=depth_n, qlimit=qlimit, qformat=qformat, hom=hom, het=het,
        het_f=het_f)
    out_lines = []
    binned = binned_seqz(iter_raw_seqz_lines(args, [region]), window)
    out_lines.append(next(binned))
    for line in binned:
        out_lines.append(line)
    return ''.join(out_lines)


def drop_header(text):
    _, sep, rest = text.partition('\n')
    if sep == '':
        return ''
    return rest


def iter_all_seqz_lines(args):
    regions = args.chr if args.chr else [None]
    first = True

    for region in regions:
        selected_regions = [] if region is None else [region]
        lines = iter_raw_seqz_lines(args, selected_regions)
        if first:
            for line in lines:
                yield line
            first = False
        else:
            # Skip repeated header when concatenating regions.
            next(lines, None)
            for line in lines:
                yield line


def iter_raw_seqz_lines(args, regions):
    yield '\t'.join(map(str, seqz_header())) + '\n'
    qlimit = parse_qlimit(args.qlimit, args.qformat)

    if args.normal2:
        with open_pileup(args.normal, args.tabix, regions) as normal, \
                open_pileup(args.tumor, args.tabix, regions) as tumor, \
                open_pileup(args.normal2, args.tabix, regions) as alt_normal, \
                xopen(args.gc, 'rt') as gc_file:
            mpup = zip_coordinates(
                split_coordinates(normal), split_coordinates(tumor))
            mpup_gc = zip_coordinates(mpup, Wiggle(gc_file))
            alt_mpup = zip_coordinates(mpup_gc, split_coordinates(alt_normal))
            for line in seqz_lines(
                    alt_mpup, args.n, qlimit, args.hom, args.het, args.het_f):
                yield line
    else:
        with open_pileup(args.normal, args.tabix, regions) as normal, \
                open_pileup(args.tumor, args.tabix, regions) as tumor, \
                xopen(args.gc, 'rt') as gc_file:
            mpup = zip_coordinates(
                split_coordinates(normal), split_coordinates(tumor))
            mpup_gc = zip_coordinates(mpup, Wiggle(gc_file))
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
