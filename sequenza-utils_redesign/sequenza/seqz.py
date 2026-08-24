from __future__ import division
from dataclasses import dataclass
from sequenza.c_seqz import binned_seqz as _binned_seqz_cpp
from sequenza.c_seqz import do_seqz as _do_seqz_cpp


def seqz_header():
    header = ['chromosome', 'position', 'base.ref', 'depth.normal',
              'depth.tumor', 'depth.ratio', 'Af', 'Bf',
              'zygosity.normal', 'GC.percent', 'good.reads',
              'AB.normal', 'AB.tumor', 'tumor.strand']
    return header


def unpack_data(data):
    '''
    Unpack normal, tumor and gc info from the fixed record structure.
    '''
    normal_record, tumor_record, gc = data
    ref, normal_depth, normal_pileup, normal_quality = normal_record
    tumor_ref, tumor_depth, tumor_pileup, tumor_quality = tumor_record
    ref = str(ref).upper()
    tumor_ref = str(tumor_ref).upper()
    if ref != tumor_ref:
        raise ValueError(
            'normal/tumor reference-base mismatch at record: '
            'normal=%s, tumor=%s' % (ref, tumor_ref)
        )
    normal_depth = int(normal_depth)
    tumor_depth = int(tumor_depth)
    return (
        ref,
        (normal_depth, normal_pileup, normal_quality),
        (tumor_depth, tumor_pileup, tumor_quality),
        gc,
    )


def acgt_genotype(acgt_dict, freq_list, strand_list,
                  hom_t, het_t, het_f, bases_list):
    '''
    Return the alleles in the genotype
    '''
    alleles = list()
    AB_max = sorted(freq_list, reverse=True)[:2]
    ref_idx = freq_list.index(AB_max[0])
    alleles.append(ref_idx)
    if AB_max[0] < hom_t and AB_max[1] >= het_t:
        alt_idx = [i for i in range(len(freq_list)) if freq_list[i]
                   == AB_max[1] and i != alleles[0]][0]
        alt = bases_list[alt_idx]
        alt_fw_freq = strand_list[alt_idx] / acgt_dict[alt]
        if het_f < alt_fw_freq < (1 - het_f):
            alleles.append(alt_idx)
    return alleles


def acgt2seqz(normal, tumor, hom_t, het_t, het_f, normal_depth,
              tumor_depth, ref, gc, bases_list):
    normal_strand = normal['Z']
    normal.pop('Z')
    sum_normal = sum(normal.values())
    if sum_normal > 0:
        tumor_strand = tumor['Z']
        tumor.pop('Z')
        sum_tumor = sum(tumor.values())
        if sum_tumor > 0:
            normal_freq = [normal[x] / sum_normal for x in bases_list]
            tumor_freq = [tumor[x] / sum_tumor for x in bases_list]
            # Genotype normal
            alleles = acgt_genotype(normal, normal_freq, normal_strand,
                                    hom_t, het_t, het_f, bases_list)
            sum_tumor = sum(tumor.values())
            tumor_freq = [tumor[x] / sum_tumor for x in bases_list]
            if len(alleles) == 1:
                return parse_homoz(tumor, tumor_freq, sum_tumor,
                                   tumor_strand, normal, normal_depth,
                                   tumor_depth, alleles, ref,
                                   gc, bases_list)
            elif len(alleles) == 2:
                # Sort the genotype in the tumor
                if tumor_freq[alleles[0]] < tumor_freq[alleles[1]]:
                    alleles = list(reversed(alleles))
                return parse_heteroz(tumor, tumor_freq, sum_tumor,
                                     tumor_strand, normal, normal_depth,
                                     tumor_depth, alleles, ref,
                                     gc, bases_list)


def do_seqz_python(data, depth_sum=20, qlimit=53,
                   hom_t=0.85, het_t=0.35, het_f=-0.1):
    from sequenza.c_pileup import acgt
    ref, normal_info, tumor_info, gc = unpack_data(data)
    normal_depth, normal_pileup, normal_quality = normal_info
    tumor_depth, tumor_pileup, tumor_quality = tumor_info
    bases_list = ['A', 'C', 'G', 'T']
    if normal_depth + tumor_depth >= depth_sum:
        normal = acgt(
            normal_pileup, normal_quality, normal_depth, ref, qlimit)
        tumor = acgt(
            tumor_pileup, tumor_quality, tumor_depth, ref, qlimit)
        return acgt2seqz(
            normal, tumor, hom_t, het_t, het_f, normal_depth,
            tumor_depth, ref, gc, bases_list)


def do_seqz(data, depth_sum=20, qlimit=53,
            hom_t=0.85, het_t=0.35, het_f=-0.1):
    return _do_seqz_cpp(
        data,
        depth_sum=depth_sum,
        qlimit=qlimit,
        hom_t=hom_t,
        het_t=het_t,
        het_f=het_f,
    )


def parse_homoz(tumor, tumor_freq, sum_tumor,
                tumor_strand, normal, normal_depth,
                tumor_depth, alleles, ref, gc, bases_list):
    i = alleles[0]
    no_zero_idx = [x for x in range(len(tumor_freq)) if tumor_freq[x] > 0
                   and normal[bases_list[x]] == 0]
    no_zero_bases = ['%s%s' % (bases_list[x], round(tumor_freq[x], 3))
                     for x in no_zero_idx if x != i]
    if len(no_zero_bases) == 0:
        no_zero_bases = '.'
        strands_bases = '0'
    else:
        no_zero_bases = ":".join(map(str, no_zero_bases))
        strands_bases = ['%s%s' % (bases_list[ll],
                                   round(tumor_strand[ll] /
                                         tumor[bases_list[ll]], 3))
                         for ll in no_zero_idx if ll != i]
        strands_bases = ":".join(map(str, strands_bases))
    homoz_tumor = tumor_freq[i]
    return [ref, normal_depth, tumor_depth,
            round(tumor_depth / normal_depth, 3),
            round(homoz_tumor, 3), 0, 'hom', gc, sum_tumor,
            bases_list[i], no_zero_bases, strands_bases]


def parse_heteroz(tumor, tumor_freq, sum_tumor,
                  tumor_strand, normal, normal_depth,
                  tumor_depth, alleles, ref, gc, bases_list):
    genotype = ''.join([bases_list[idx] for idx in alleles])
    tumor_freqs = sorted([tumor_freq[i] for i in alleles], reverse=True)
    return [ref, normal_depth, tumor_depth,
            '%.3f' % (int(tumor_depth) / int(normal_depth)),
            round(tumor_freqs[0], 3), round(tumor_freqs[1], 3),
            'het', gc, sum_tumor, genotype, '.', '0']


@dataclass
class WindowState:
    chromosome: str = None
    start: int = 0
    depth_normal_sum: int = 0
    depth_tumor_sum: int = 0
    depth_ratio_sum: float = 0.0
    gc_sum: float = 0.0
    row_count: int = 0
    def is_empty(self):
        return self.row_count == 0


def parse_seqz_row(line):
    fields = line.rstrip('\n').split('\t')
    if len(fields) != 14:
        raise ValueError(
            'seqz row must have exactly 14 tab-separated fields '
            '(got %i)' % len(fields)
        )
    return {
        'raw': line,
        'chromosome': fields[0],
        'position': int(fields[1]),
        'depth_normal': int(fields[3]),
        'depth_tumor': int(fields[4]),
        'depth_ratio': float(fields[5]),
        'genotype': fields[8],
        'gc': float(fields[9]),
        'alleles_tumor': fields[12],
    }


def row_is_variant(row):
    return row['genotype'] == 'het' or row['alleles_tumor'] != '.'


def append_row(state, row):
    if state.is_empty():
        state.chromosome = row['chromosome']
        state.start = row['position']

    state.depth_normal_sum += row['depth_normal']
    state.depth_tumor_sum += row['depth_tumor']
    state.depth_ratio_sum += row['depth_ratio']
    state.gc_sum += row['gc']
    state.row_count += 1


def average_gc(state):
    return int(round(state.gc_sum / state.row_count, 0))


def replace_gc(lines, gc):
    if not lines:
        return ''
    out = []
    for line in lines:
        fields = line.rstrip('\n').split('\t')
        fields[9] = str(gc)
        out.append('\t'.join(fields))
    return '\n'.join(out) + '\n'


def format_window(state, buffered_variant_lines):
    avg_gc = average_gc(state)
    summary = '%s\t%i\tN\t%i\t%i\t%s\t1.0\t0\thom\t%s\t%s\tN\t.\t0\n' % (
        state.chromosome,
        state.start,
        int(round(state.depth_normal_sum / state.row_count, 0)),
        int(round(state.depth_tumor_sum / state.row_count, 0)),
        round(state.depth_ratio_sum / state.row_count, 3),
        avg_gc,
        state.row_count,
    )
    return summary + replace_gc(buffered_variant_lines, avg_gc)


def should_start_new_window(state, row, window):
    if state.is_empty():
        return False
    if row['chromosome'] != state.chromosome:
        return True
    return row['position'] - state.start > window


def binned_seqz_python(seqz_file, window):
    state = WindowState()
    buffered_variant_lines = []
    for line in seqz_file:
        if line.startswith('chromosome'):
            yield line
            continue

        row = parse_seqz_row(line)
        if should_start_new_window(state, row, window):
            yield format_window(state, buffered_variant_lines)
            buffered_variant_lines = []
            state = WindowState()
        append_row(state, row)
        if row_is_variant(row):
            buffered_variant_lines.append(row['raw'])

    if not state.is_empty():
        yield format_window(state, buffered_variant_lines)


def binned_seqz(seqz_file, window):
    for line in _binned_seqz_cpp(seqz_file, window):
        yield line
