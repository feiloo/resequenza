from contextlib import ExitStack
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
from sequenza.seqz import binned_seqz, do_seqz, seqz_header

_CHROMOSOME_KEY_SPECIAL = {
    'X': 23,
    'Y': 24,
    'M': 25,
    'MT': 25,
}

# Internal input-zip selector.
# Keep "nested" available for testing/equality checks.
INPUT_ZIP_IMPL = 'three_way'


def canonical_chr_list():
    return ['chr%s' % x for x in list(range(1, 23)) + ['X', 'Y']]


def canonical_nochr_list():
    return [str(x) for x in list(range(1, 23)) + ['X', 'Y']]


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


def split_coordinates(file_in):
    '''
    Generator to split a file that have chromosome and position
    as first two columns, keep the remaining part of the line
    as it is.
    The resulting object is a tuple: ((chromosome, position), (data, ))
    '''
    for line in file_in:
        chromosome, position, data = line.strip().split('\t', 2)
        position = int(position)
        yield ((chromosome, position, position + 1), (data, ))


def chromosome_sort_key(chromosome):
    chrom = str(chromosome)
    bare = chrom[3:] if chrom.startswith('chr') else chrom
    if bare.isdigit():
        return (0, int(bare))
    if bare in _CHROMOSOME_KEY_SPECIAL:
        return (1, _CHROMOSOME_KEY_SPECIAL[bare])
    return (2, bare)


def _zip_coordinates_generator(item1, item2):
    '''
    Merge two coordinate-sorted iterables by position overlap.
    Input items are tuples: ((chromosome, start, end), data_tuple).
    For each row in item1, emit when start falls in current item2 window.
    '''
    c1 = iter(item1)
    c2 = iter(item2)

    try:
        c2_coordinates, c2_data = next(c2)
    except StopIteration:
        return

    c2_chromosome, c2_start, c2_end = c2_coordinates

    for c1_coordinates, c1_data in c1:
        c1_chromosome, c1_start, _ = c1_coordinates
        c1_chrom_key = chromosome_sort_key(c1_chromosome)

        while True:
            c2_chrom_key = chromosome_sort_key(c2_chromosome)
            if c1_chrom_key < c2_chrom_key:
                # item1 chromosome is behind item2; advance item1
                break
            if c1_chrom_key > c2_chrom_key:
                # item2 chromosome is behind item1; advance item2
                try:
                    c2_coordinates, c2_data = next(c2)
                except StopIteration:
                    return
                c2_chromosome, c2_start, c2_end = c2_coordinates
                continue

            # Same chromosome: align by position.
            if c1_start < c2_start:
                break
            if c2_end <= c1_start:
                try:
                    c2_coordinates, c2_data = next(c2)
                except StopIteration:
                    return
                c2_chromosome, c2_start, c2_end = c2_coordinates
                continue
            yield (c1_coordinates, c1_data + c2_data)
            break


def zip_coordinates(item1, item2):
    return _zip_coordinates_generator(item1, item2)


def zip_coordinates2(normal_coords, tumor_coords, gc_iter):
    """
    Three-way coordinate zipper for normal/tumor/gc streams.
    Equivalent to:
      zip_coordinates(zip_coordinates(normal_coords, tumor_coords), gc_iter)
    """
    normal_it = iter(normal_coords)
    tumor_it = iter(tumor_coords)
    gc_it = iter(gc_iter)

    def next_or_none(iterator):
        try:
            return next(iterator)
        except StopIteration:
            return None

    tumor_item = next_or_none(tumor_it)
    gc_item = next_or_none(gc_it)
    if tumor_item is None or gc_item is None:
        return

    for n_coord, n_data in normal_it:
        n_chr, n_pos, _ = n_coord
        n_key = chromosome_sort_key(n_chr)

        while tumor_item is not None:
            (t_chr, t_start, t_end), t_data = tumor_item
            t_key = chromosome_sort_key(t_chr)
            if n_key < t_key or (n_key == t_key and n_pos < t_start):
                break
            if n_key > t_key or (n_key == t_key and n_pos >= t_end):
                tumor_item = next_or_none(tumor_it)
                continue
            break
        if tumor_item is None:
            return

        (t_chr, t_start, _), t_data = tumor_item
        t_key = chromosome_sort_key(t_chr)
        if n_key < t_key or (n_key == t_key and n_pos < t_start):
            continue

        while gc_item is not None:
            (g_chr, g_start, g_end), g_data = gc_item
            g_key = chromosome_sort_key(g_chr)
            if n_key > g_key or (n_key == g_key and n_pos >= g_end):
                gc_item = next_or_none(gc_it)
                continue
            if n_key < g_key or (n_key == g_key and n_pos < g_start):
                break
            yield (n_coord, n_data + t_data + g_data)
            break

        if gc_item is None:
            return


def build_input_zip(normal_coords, tumor_coords, gc_iter, impl=None):
    selected_impl = INPUT_ZIP_IMPL if impl is None else impl
    if selected_impl == 'three_way':
        return zip_coordinates2(normal_coords, tumor_coords, gc_iter)
    if selected_impl == 'nested':
        return zip_coordinates(
            zip_coordinates(normal_coords, tumor_coords), gc_iter)
    raise RuntimeError('Unsupported input zip implementation: %s'
                       % selected_impl)


def enforce_chr_naming_convention(chroms, label):
    nochr = [c for c in canonical_nochr_list() if c in set(chroms)]
    if not nochr:
        return
    raise ChromosomeNamingError(
        'Detected non-chr chromosome naming in %s: %s. '
        'This workflow requires chr-prefixed canonical chromosomes '
        '(chr1..chr22, chrX, chrY). '
        'Please regenerate/reheader inputs to chr naming.'
        % (label, ', '.join(nochr)))


def validate_canonical_chromosomes(regions, source_label):
    """
    Validate and de-duplicate whole-chromosome selections.
    Accepts canonical 1..22,X,Y labels, with or without chr-prefix.
    Returns regions preserving caller-provided label form.
    """
    canonical_suffixes = set(canonical_nochr_list())
    seen = set()
    validated = []

    for raw_region in regions:
        region = str(raw_region)
        if ':' in region:
            raise RegionSpecificationError(
                '%s contains coordinate region "%s". '
                'Only whole chromosomes are supported (chr1..chr22, chrX, '
                'chrY, or 1..22, X, Y).'
                % (source_label, region))

        chromosome = region
        if chromosome.startswith('chr'):
            suffix = chromosome[3:]
        else:
            suffix = chromosome
        if suffix not in canonical_suffixes:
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
        validated.append(region)

    return validated


def run_mpile2seqz_binning(args, log=None):
    if log is not None:
        log.info('Start mpile2seqz_binning')
    if args.out == '-':
        raise OutputConfigurationError(
            'mpile2seqz_binning requires --output prefix; STDOUT is not '
            'supported when emitting per-chromosome files.')

    prepare_parallel_prerequisites(args)
    regions = resolve_regions_for_parallel(args)
    args.gc_windows = build_gc_windows_for_regions(
        reference=args.reference,
        window=args.gc_window,
        regions=regions)
    cleanup_partition_outputs(args.out)
    write_binned_seqz(args, regions, log=log)


def resolve_regions_for_parallel(args):
    if args.chr:
        return validate_canonical_chromosomes(
            list(args.chr), '--chromosome')

    tabix_bin = resolved_tabix_path(args.tabix)
    normal_chroms = tabix_list_chromosomes(tabix_bin, args.normal)
    tumor_chroms = tabix_list_chromosomes(tabix_bin, args.tumor)
    enforce_chr_naming_convention(normal_chroms, args.normal)
    enforce_chr_naming_convention(tumor_chroms, args.tumor)
    normal_set = set(normal_chroms)
    tumor_set = set(tumor_chroms)
    canonical = canonical_chr_list()

    if args.chromosome_selection == 'canonical24':
        missing = []
        miss_normal = [c for c in canonical if c not in normal_set]
        miss_tumor = [c for c in canonical if c not in tumor_set]
        if miss_normal:
            missing.append('%s missing: %s' % (args.normal, ', '.join(miss_normal)))
        if miss_tumor:
            missing.append('%s missing: %s' % (args.tumor, ', '.join(miss_tumor)))
        if missing:
            raise ChromosomeSelectionError(
                'chromosome-selection=canonical24 requires all canonical '
                'chr-prefixed chromosomes in every input. %s' %
                ' | '.join(missing))
        return validate_canonical_chromosomes(
            canonical, '--chromosome-selection canonical24')

    regions = [chrom for chrom in canonical
               if chrom in normal_set and chrom in tumor_set]
    if len(regions) == 0:
        raise ChromosomeSelectionError(
            'No canonical chr-prefixed chromosome intersection found across '
            'inputs. normal=%s tumor=%s' % (args.normal, args.tumor))
    return validate_canonical_chromosomes(
        regions, '--chromosome-selection intersection')


def write_binned_seqz(args, regions, log=None):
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


def normalize_chromosome_label(region):
    region = str(region)
    chromosome = region.split(':', 1)[0]
    if chromosome.startswith('chr'):
        suffix = chromosome[3:]
    else:
        suffix = chromosome
    if suffix == '':
        raise RegionSpecificationError('Invalid chromosome label: %s' % region)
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
    for region in regions:
        chromosome_label = normalize_chromosome_label(region)
        gc_data = region_gc_data(args.gc_windows, region)
        out_path = output_part_path(args.out, chromosome_label)
        tasks.append((
            args.normal, args.tumor, args.tabix,
            args.n, args.qlimit, args.qformat, args.hom,
            args.het, args.het_f, args.window, region, out_path,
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


def iter_raw_seqz_lines(args, regions):
    yield '\t'.join(map(str, seqz_header())) + '\n'
    qlimit = parse_qlimit(args.qlimit, args.qformat)
    gc_iter = iter_gc_windows(args.gc_data, args.gc_window)
    with ExitStack() as stack:
        normal = stack.enter_context(open_pileup(args.normal, args.tabix, regions))
        tumor = stack.enter_context(open_pileup(args.tumor, args.tabix, regions))
        input_zip = build_input_zip(
            split_coordinates(normal),
            split_coordinates(tumor),
            gc_iter,
        )
        for line in seqz_lines(
                input_zip, args.n, qlimit, args.hom, args.het, args.het_f):
            yield line


def parse_qlimit(qlimit, qformat):
    if qformat == 'sanger':
        return qlimit + 33
    if qformat == 'illumina':
        return qlimit + 64
    raise QualityFormatError(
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
        raise RegionSpecificationError(
            'open_pileup requires at least one region; '
            'received an empty region list')
    return indexed_pileup(
        pileup=file_name, tabix_bin=tabix_bin, regions=regions)


def region_gc_data(gc_windows, region):
    chromosome = str(region).split(':', 1)[0]
    if chromosome not in gc_windows:
        available = sorted(gc_windows.keys())
        if len(available) > 10:
            avail_preview = ', '.join(available[:10]) + ', ...'
        else:
            avail_preview = ', '.join(available)
        raise GCWindowError(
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


def build_gc_windows_for_regions(reference, window, regions):
    window = int(window)
    needed = set(str(region).split(':', 1)[0] for region in regions)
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
