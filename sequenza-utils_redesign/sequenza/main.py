#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import sys
import logging
import argparse

from sequenza.misc import (
    ChromosomeNamingError,
    ChromosomeSelectionError,
    DependencyError,
    GCWindowError,
    OutputConfigurationError,
    QualityFormatError,
    RegionSpecificationError,
    SequenzaError,
    TabixError,
)
from sequenza import __version__
from sequenza.mpile2seqz_binning import (
    run_mpile2seqz_binning,
)


EXIT_CODES = {
    DependencyError: 10,
    OutputConfigurationError: 11,
    ChromosomeNamingError: 20,
    ChromosomeSelectionError: 21,
    RegionSpecificationError: 22,
    QualityFormatError: 23,
    GCWindowError: 24,
    TabixError: 30,
    SequenzaError: 1,
}


def exit_code_for(exc):
    for cls in type(exc).__mro__:
        if cls in EXIT_CODES:
            return EXIT_CODES[cls]
    return 70


def configure_logger(verbose):
    logger = logging.getLogger('sequenza-utils')
    logger.handlers.clear()
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter(
        '%(levelname)s : %(asctime)s : %(message)s'))
    logger.addHandler(handler)
    logger.setLevel(logging.INFO if verbose else logging.WARNING)
    logger.propagate = False
    return logger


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

    parser_subset.add_argument(
        "-C", '--chromosome', dest='chr', nargs="+", default=[],
        help=('Restrict processing to one or more whole chromosomes only. '
              'Format: chrN or N, where N is 1..22, X, or Y. '
              'Coordinate ranges are not supported.'))
    parser_subset.add_argument(
        '--parallel', dest='nproc', type=int,
        default=(os.cpu_count() or 1),
        help=('Number of chromosome workers. When >1, processing is '
              'parallelized across chromosomes. '
              'Default is all available CPU cores.'))
    parser_subset.add_argument(
        '--chromosome-selection', dest='chromosome_selection',
        choices=['intersection', 'canonical24'], default='intersection',
        help=('Chromosome selection mode when --chromosome is not set. '
              '"intersection" (default): use canonical chr-prefixed '
              'intersection across inputs; "canonical24": require '
              'chr1..chr22 in both inputs and include chrX/chrY when present '
              'in both.'))
    parser_subset.add_argument(
        '--ignore-nonchr-contigs', dest='ignore_nonchr_contigs',
        action='store_true',
        help=('When auto-selecting chromosomes, ignore and warn on contigs '
              'that do not follow the chr... naming scheme. Default off.'))
    parser_subset.add_argument(
        "-T", '--tabix', dest='tabix', type=str, default="tabix",
        help='Path of the tabix binary. Default "tabix"')
    parser_subset.add_argument(
        '--samtools', dest='samtools', type=str, default='samtools',
        help=('Deprecated compatibility option; FASTA validation now uses '
              'HTSlib directly.'))
    parser_subset.add_argument(
        '--reference-profile', dest='reference_profile', type=str,
        choices=['none', 'grch38'], default='none',
        help=('Optional canonical reference profile validation. '
              'Default "none"'))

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


def main(argv=None):
    """
    Run sequenza-utils redesign with a single default command:
    mpile2seqz_binning.
    """
    if argv is None:
        argv = sys.argv[1:]

    parser = argparse.ArgumentParser(
        prog='sequenza-utils',
        description=('Convert paired indexed pileups directly to '
                     'chromosome-binned seqz for the sequenza R package'),
        add_help=True,
        epilog='This is version %s - %s - %s' %
        (__version__.VERSION, __version__.AUTHOR, __version__.DATE))
    parser.add_argument(
        '-v', '--verbose', dest='verbose',
        help='Show all logging information',
        action='store_true')
    add_mpile2seqz_binning_args(parser)
    args = parser.parse_args(argv)

    logger = configure_logger(args.verbose)
    try:
        run_mpile2seqz_binning(args, log=logger)
        return 0
    except SequenzaError as exc:
        code = exit_code_for(exc)
        logger.error('[%s] %s', exc.__class__.__name__, str(exc))
        return code
    except KeyboardInterrupt:
        logger.error('[KeyboardInterrupt] interrupted by user')
        return 130
    except Exception:
        logger.exception('[UnexpectedError] unexpected internal error')
        return 70


if __name__ == "__main__":
    sys.exit(main())
