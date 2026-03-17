from contextlib import ExitStack
from concurrent.futures import (
    ThreadPoolExecutor,
    ProcessPoolExecutor,
    as_completed,
)
from dataclasses import dataclass
from array import array
from types import SimpleNamespace
from itertools import chain
import os
import shutil
import subprocess
import sys

from sequenza.misc import (
    ChromosomeNamingError,
    ChromosomeSelectionError,
    DependencyError,
    GCWindowError,
    OutputConfigurationError,
    QualityFormatError,
    RegionSpecificationError,
    TabixError,
    countN,
    indexed_pileup,
    xopen,
)
from sequenza.c_seqz import (
    build_gc_windows_for_regions as _build_gc_windows_for_regions_cpp,
    cleanup_partition_outputs as _cleanup_partition_outputs_cpp,
    raw_seqz_lines as _raw_seqz_lines_cpp,
    write_binned_seqz as _write_binned_seqz_cpp,
)
from sequenza.seqz import binned_seqz, do_seqz, seqz_header

_CHROMOSOME_KEY_SPECIAL = {
    'X': 23,
    'Y': 24,
    'M': 25,
    'MT': 25,
}

CANONICAL_SUFFIXES = [str(x) for x in list(range(1, 23)) + ['X', 'Y']]
CANONICAL_CHROMOSOMES = ['chr%s' % x for x in CANONICAL_SUFFIXES]


@dataclass(frozen=True)
class RegionSpec:
    query: str
    chromosome: str


def canonical_chr_list():
    return list(CANONICAL_CHROMOSOMES)


def is_noncanonical_chr_label(chromosome):
    chrom = str(chromosome)
    if not chrom.startswith('chr'):
        return False
    return chrom[3:] not in CANONICAL_SUFFIXES


def filter_auto_regions(region_names, source_label, log=None,
                        ignore_nonchr_contigs=False):
    kept = []
    ignored_noncanonical_chr = []
    ignored_nonchr = []
    for region in region_names:
        region = str(region)
        if is_noncanonical_chr_label(region):
            ignored_noncanonical_chr.append(region)
        elif ignore_nonchr_contigs and not region.startswith('chr'):
            ignored_nonchr.append(region)
        else:
            kept.append(region)

    if ignored_noncanonical_chr:
        message = (
            'Ignoring noncanonical chr-prefixed contigs in %s during '
            'automatic chromosome selection: %s'
            % (source_label, ', '.join(sorted(set(ignored_noncanonical_chr))))
        )
        if log is not None:
            log.warning(message)
        else:
            print('WARNING:', message, file=sys.stderr)

    if ignored_nonchr:
        message = (
            'Ignoring non-chr contigs in %s during automatic chromosome '
            'selection because --ignore-nonchr-contigs is set: %s'
            % (source_label, ', '.join(sorted(set(ignored_nonchr))))
        )
        if log is not None:
            log.warning(message)
        else:
            print('WARNING:', message, file=sys.stderr)

    return kept


def flush_windows(chrom, start, buffer, window, needed, gc_windows):
    while len(buffer) >= window:
        chunk = buffer[:window]
        if chrom in needed and (100 * chunk.count('N') / window) < 50:
            gc = int(round(countN(chunk, 'G'), 0) +
                     round(countN(chunk, 'C'), 0))
            if chrom not in gc_windows:
                gc_windows[chrom] = (array('I'), array('B'))
            starts, values = gc_windows[chrom]
            starts.append(start)
            values.append(gc)
        buffer = buffer[window:]
        start += window
    return start, buffer


def parse_pileup_record(line):
    chromosome, position, ref, depth, pileup, quality = (
        line.rstrip('\r\n').split('\t', 5)
    )
    return chromosome, int(position), (str(ref).upper(), int(depth), pileup, quality)


def split_coordinates(file_in):
    '''
    Parse mpileup rows once and return:
    ((chromosome, position), ((ref, depth, pileup, quality),))
    '''
    for line in file_in:
        chromosome, position, record = parse_pileup_record(line)
        yield ((chromosome, position), (record, ))


def chromosome_sort_key(chromosome):
    chrom = str(chromosome)
    bare = chrom[3:] if chrom.startswith('chr') else chrom
    if bare.isdigit():
        return (0, int(bare))
    if bare in _CHROMOSOME_KEY_SPECIAL:
        return (1, _CHROMOSOME_KEY_SPECIAL[bare])
    return (2, bare)


def interval_relation(position, start, end):
    if position < start:
        return -1
    if position >= end:
        return 1
    return 0


def zip_coordinates(normal_coords, tumor_coords, gc_data, gc_window):
    """
    Three-way coordinate zipper for normal/tumor/gc streams.

    Parameters:
    - normal_coords: iterator yielding pileup-like coordinate/data tuples
    - tumor_coords: iterator yielding pileup-like coordinate/data tuples
    - gc_data: tuple (chromosome, starts, gc_values)
    - gc_window: GC window size used to construct window coordinates
    """
    normal_it = iter(normal_coords)
    tumor_it = iter(tumor_coords)
    gc_chrom, starts, gc_values = gc_data

    normal_item = next(normal_it, None)
    tumor_item = next(tumor_it, None)
    if normal_item is None or tumor_item is None or len(starts) == 0:
        return

    for g_start_raw, g_value_raw in zip(starts, gc_values):
        g_start = int(g_start_raw)
        g_end = g_start + gc_window
        g_value = int(g_value_raw)

        for n_coord, n_data in chain((normal_item,), normal_it):
            normal_item = (n_coord, n_data)
            n_chr, n_pos = n_coord
            if n_chr != gc_chrom:
                raise RegionSpecificationError(
                    'zip_coordinates expects normal pileup rows only from %s; '
                    'saw %s' % (gc_chrom, n_chr))

            normal_vs_gc = interval_relation(n_pos, g_start, g_end)
            if normal_vs_gc < 0:
                # normal row is behind this GC window
                continue
            if normal_vs_gc > 0:
                # normal row is ahead of this GC window
                break

            for t_coord, t_data in chain((tumor_item,), tumor_it):
                tumor_item = (t_coord, t_data)
                t_chr, t_start = t_coord
                if t_chr != gc_chrom:
                    raise RegionSpecificationError(
                        'zip_coordinates expects tumor pileup rows only from %s; '
                        'saw %s' % (gc_chrom, t_chr))

                # A pileup row is a single genomic position, so model it here
                # as the half-open interval [t_start, t_start + 1).
                normal_vs_tumor = interval_relation(n_pos, t_start, t_start + 1)
                if normal_vs_tumor > 0:
                    # tumor row is behind current normal row
                    continue
                if normal_vs_tumor < 0:
                    # normal row is behind current tumor row
                    break

                yield (n_coord, n_data + t_data + (g_value,))
                break
            else:
                # Tumor iterator exhausted while catching up.
                return
        else:
            # Normal iterator exhausted while catching up.
            return


def parse_region_specs(regions, source_label, require_chr_prefix):
    """
    Parse whole-chromosome inputs into RegionSpec(query, chromosome).
    `query` preserves the caller label for tabix lookups.
    `chromosome` is always normalized to chr-prefixed canonical form.
    """
    seen = set()
    parsed = []
    nonprefixed = []

    for raw_region in regions:
        region = str(raw_region)
        if ':' in region:
            raise RegionSpecificationError(
                '%s contains coordinate region "%s". '
                'Only whole chromosomes are supported (chr1..chr22, chrX, '
                'chrY, or 1..22, X, Y).'
                % (source_label, region))

        query = region
        if query.startswith('chr'):
            suffix = query[3:]
        else:
            # Explicit user-selected chromosomes are allowed to bypass the
            # chr-prefix requirement as a small escape hatch. We are not yet
            # assuming that all additional/auxiliary chromosomes would follow
            # the same chr-prefixed naming convention.
            suffix = query
            if require_chr_prefix and suffix in CANONICAL_SUFFIXES:
                nonprefixed.append(query)
                continue

        if suffix not in CANONICAL_SUFFIXES:
            raise RegionSpecificationError(
                'Unsupported chromosome label "%s" in %s. '
                'Use canonical chromosomes: chr1..chr22, chrX, chrY '
                '(or 1..22, X, Y).'
                % (region, source_label))

        normalized = 'chr%s' % suffix
        if normalized in seen:
            raise RegionSpecificationError(
                'Duplicate chromosome after normalization in %s: %s'
                % (source_label, normalized))
        seen.add(normalized)
        parsed.append(RegionSpec(query=query, chromosome=normalized))

    if nonprefixed:
        raise ChromosomeNamingError(
            'Detected non-chr chromosome naming in %s: %s. '
            'This workflow requires chr-prefixed canonical chromosomes '
            '(chr1..chr22, chrX, chrY). '
            'Please regenerate/reheader inputs to chr naming.'
            % (source_label, ', '.join(nonprefixed)))

    return parsed


def run_mpile2seqz_binning(args, log=None):
    if log is not None:
        log.info('Start mpile2seqz_binning')
    if args.out == '-':
        raise OutputConfigurationError(
            'mpile2seqz_binning requires --output prefix; STDOUT is not '
            'supported when emitting per-chromosome files.')

    prepare_parallel_prerequisites(args)
    regions = resolve_regions_for_parallel(args, log=log)
    args.gc_windows = build_gc_windows_for_regions(
        reference=args.reference,
        window=args.gc_window,
        regions=regions)
    cleanup_partition_outputs(args.out)
    write_binned_seqz(args, regions, log=log)


def resolve_regions_for_parallel(args, log=None):
    if args.chr:
        return parse_region_specs(
            list(args.chr), '--chromosome', require_chr_prefix=False)

    tabix_bin = resolved_tabix_path(args.tabix)
    normal_region_names = filter_auto_regions(
        tabix_list_chromosomes(tabix_bin, args.normal),
        args.normal,
        log=log,
        ignore_nonchr_contigs=args.ignore_nonchr_contigs,
    )
    tumor_region_names = filter_auto_regions(
        tabix_list_chromosomes(tabix_bin, args.tumor),
        args.tumor,
        log=log,
        ignore_nonchr_contigs=args.ignore_nonchr_contigs,
    )
    normal_regions = parse_region_specs(
        normal_region_names,
        args.normal,
        require_chr_prefix=True)
    tumor_regions = parse_region_specs(
        tumor_region_names,
        args.tumor,
        require_chr_prefix=True)
    normal_set = {region.chromosome for region in normal_regions}
    tumor_set = {region.chromosome for region in tumor_regions}

    if args.chromosome_selection == 'canonical24':
        missing = []
        miss_normal = [c for c in CANONICAL_CHROMOSOMES if c not in normal_set]
        miss_tumor = [c for c in CANONICAL_CHROMOSOMES if c not in tumor_set]
        if miss_normal:
            missing.append('%s missing: %s' % (args.normal, ', '.join(miss_normal)))
        if miss_tumor:
            missing.append('%s missing: %s' % (args.tumor, ', '.join(miss_tumor)))
        if missing:
            raise ChromosomeSelectionError(
                'chromosome-selection=canonical24 requires all canonical '
                'chr-prefixed chromosomes in every input. %s' %
                ' | '.join(missing))
        return [
            RegionSpec(query=chromosome, chromosome=chromosome)
            for chromosome in CANONICAL_CHROMOSOMES
        ]

    regions = [chrom for chrom in CANONICAL_CHROMOSOMES
               if chrom in normal_set and chrom in tumor_set]
    if len(regions) == 0:
        raise ChromosomeSelectionError(
            'No canonical chr-prefixed chromosome intersection found across '
            'inputs. normal=%s tumor=%s' % (args.normal, args.tumor))
    return [RegionSpec(query=chromosome, chromosome=chromosome)
            for chromosome in regions]


def write_binned_seqz_python(args, regions, log=None):
    tasks = build_region_tasks(args, regions)
    worker_count = max(1, min(args.nproc, len(tasks)))
    if worker_count < 2:
        if args.nproc > 1 and len(tasks) < 2 and log is not None:
            log.info(
                'Parallel worker count set to %s but <2 regions were '
                'available; running in serial mode.', args.nproc)
        for task in tasks:
            _mpile2seqz_binning_region_worker(task)
        return

    with ProcessPoolExecutor(max_workers=worker_count) as pool:
        futures = [pool.submit(_mpile2seqz_binning_region_worker, task)
                   for task in tasks]
        for future in as_completed(futures):
            future.result()


def write_binned_seqz(args, regions, log=None):
    del log
    _write_binned_seqz_cpp(
        normal=args.normal,
        tumor=args.tumor,
        tabix=resolved_tabix_path(args.tabix),
        out_prefix=args.out,
        regions=regions,
        gc_windows=args.gc_windows,
        nproc=args.nproc,
        depth_sum=args.n,
        qlimit=parse_qlimit(args.qlimit, args.qformat),
        hom_t=args.hom,
        het_t=args.het,
        het_f=args.het_f,
        window=args.window,
        gc_window=args.gc_window,
    )


def output_part_path(prefix, chromosome_label):
    return '%s_%s' % (prefix, chromosome_label)


def cleanup_partition_outputs(prefix):
    _cleanup_partition_outputs_cpp(prefix)


def build_region_tasks(args, regions):
    tasks = []
    for region in regions:
        gc_data = gc_data_for_region(args.gc_windows, region)
        out_path = output_part_path(args.out, region.chromosome)
        tasks.append((
            args.normal, args.tumor, args.tabix,
            args.n, args.qlimit, args.qformat, args.hom,
            args.het, args.het_f, args.window, region.query, out_path,
            gc_data, args.gc_window))
    return tasks


def _mpile2seqz_binning_region_worker(task):
    (normal, tumor, tabix, depth_n, qlimit, qformat, hom,
     het, het_f, window, region, out_path, gc_data, gc_window) = task
    args = SimpleNamespace(
        normal=normal, tumor=tumor, tabix=tabix,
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


def iter_raw_seqz_lines_python(args, regions):
    yield '\t'.join(map(str, seqz_header())) + '\n'
    qlimit = parse_qlimit(args.qlimit, args.qformat)
    with ExitStack() as stack:
        normal = stack.enter_context(open_pileup(args.normal, args.tabix, regions))
        tumor = stack.enter_context(open_pileup(args.tumor, args.tabix, regions))
        input_zip = zip_coordinates(
            split_coordinates(normal),
            split_coordinates(tumor),
            args.gc_data,
            gc_window=args.gc_window,
        )
        for line in seqz_lines_python(
                input_zip, args.n, qlimit, args.hom, args.het, args.het_f):
            yield line


def parse_qlimit(qlimit, qformat):
    if qformat == 'sanger':
        return qlimit + 33
    if qformat == 'illumina':
        return qlimit + 64
    raise QualityFormatError(
        'Supported quality format are only "illumina" and "sanger"(default).')


def iter_raw_seqz_lines(args, regions):
    yield '\t'.join(map(str, seqz_header())) + '\n'
    qlimit = parse_qlimit(args.qlimit, args.qformat)
    with ExitStack() as stack:
        normal = stack.enter_context(open_pileup(args.normal, args.tabix, regions))
        tumor = stack.enter_context(open_pileup(args.tumor, args.tabix, regions))
        for line in _raw_seqz_lines_cpp(
                normal,
                tumor,
                args.gc_data,
                depth_sum=args.n,
                qlimit=qlimit,
                hom_t=args.hom,
                het_t=args.het,
                het_f=args.het_f,
                gc_window=args.gc_window):
            yield line


def seqz_lines_python(input_zip, depth_sum, qlimit, hom_t, het_t, het_f):
    for coordinate, data in input_zip:
        chromosome, position = coordinate
        seqz_line = do_seqz(
            data, depth_sum=depth_sum, qlimit=qlimit,
            hom_t=hom_t, het_t=het_t, het_f=het_f)
        if seqz_line:
            yield '%s\t%i\t%s\n' % (
                chromosome, position, '\t'.join(map(str, seqz_line)))


def open_pileup(file_name, tabix_bin, regions):
    if len(regions) == 0:
        raise RegionSpecificationError(
            'open_pileup requires at least one region; '
            'received an empty region list')
    return indexed_pileup(
        pileup=file_name, tabix_bin=tabix_bin, regions=regions)


def gc_data_for_region(gc_windows, region):
    chromosome = region.query
    if chromosome not in gc_windows:
        available = sorted(gc_windows.keys())
        if len(available) > 10:
            avail_preview = ', '.join(available[:10]) + ', ...'
        else:
            avail_preview = ', '.join(available)
        raise GCWindowError(
            'No in-memory GC windows for chromosome %s (normalized %s). '
            'This usually means FASTA chromosome names do not match pileup '
            'chromosome names. Available FASTA chromosomes: %s'
            % (region.query, region.chromosome, avail_preview))
    return (chromosome, gc_windows[chromosome][0], gc_windows[chromosome][1])


def resolved_tabix_path(tabix_bin):
    tabix_path = shutil.which(tabix_bin)
    if tabix_path is None:
        raise DependencyError(
            'Please install tabix or provide tabix path in the '
            'appropriate argument')
    return tabix_path


def prepare_parallel_prerequisites(args):
    tabix_bin = resolved_tabix_path(args.tabix)
    files = []
    for file_name in [args.normal, args.tumor]:
        if file_name and file_name not in files:
            files.append(file_name)

    workers = max(1, len(files))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(tabix_index_pileup, tabix_bin, file_name)
                   for file_name in files]
        for future in futures:
            future.result()


def build_gc_windows_for_regions_python(reference, window, regions):
    window = int(window)
    needed = {region.query for region in regions}
    gc_windows = {}
    with xopen(reference, 'rt') as fa_file:
        chrom = None
        start = 1
        buffer = ''
        for raw_line in fa_file:
            line = raw_line.strip()
            if line == '':
                continue
            if line.startswith('>'):
                start, buffer = flush_windows(
                    chrom, start, buffer, window, needed, gc_windows)
                chrom = line.lstrip('>').split()[0]
                start = 1
                buffer = ''
                continue
            buffer += line.upper()
            start, buffer = flush_windows(
                chrom, start, buffer, window, needed, gc_windows)
    missing = [chrom for chrom in sorted(needed) if chrom not in gc_windows]
    if missing:
        raise GCWindowError(
            'Missing GC windows for chromosomes from FASTA: %s' %
            ', '.join(missing))
    return gc_windows


def build_gc_windows_for_regions(reference, window, regions):
    return _build_gc_windows_for_regions_cpp(
        reference,
        int(window),
        regions,
    )


def run_tabix_command(tabix_bin, tabix_args, file_name, operation):
    proc = subprocess.run(
        [tabix_bin] + list(tabix_args) + [file_name],
        check=False, capture_output=True, text=True)
    if proc.returncode != 0:
        stderr = proc.stderr.strip()
        if stderr == '':
            stderr = 'unknown error'
        raise TabixError(
            'tabix %s failed for %s: %s' % (operation, file_name, stderr))
    return proc


def tabix_index_pileup(tabix_bin, file_name):
    run_tabix_command(
        tabix_bin=tabix_bin,
        tabix_args=['-f', '-s', '1', '-b', '2', '-e', '2'],
        file_name=file_name,
        operation='index',
    )


def tabix_list_chromosomes(tabix_bin, file_name):
    proc = run_tabix_command(
        tabix_bin=tabix_bin,
        tabix_args=['-l'],
        file_name=file_name,
        operation='list',
    )
    return [x for x in proc.stdout.splitlines() if x.strip()]
