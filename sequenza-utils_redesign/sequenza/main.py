#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys

from sequenza.misc import DefaultHelpParser
from sequenza.misc import SeqzLogger
from sequenza import __version__
from sequenza.mpile2seqz_binning import (
    add_mpile2seqz_binning_args,
    run_mpile2seqz_binning,
)


def main(argv=None):
    """
    Run sequenza-utils redesign with a single default command:
    mpile2seqz_binning.
    """
    if argv is None:
        argv = sys.argv[1:]

    # Backward-compatible no-op subcommand token.
    if len(argv) > 0 and argv[0] == 'mpile2seqz_binning':
        argv = argv[1:]
    if len(argv) > 0 and argv[0] == 'gc_wiggle':
        raise SystemExit(
            'error: gc_wiggle subcommand was removed. '
            'Use mpile2seqz_binning with --reference/--gc-window.')

    parser = DefaultHelpParser(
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

    log_level = 1 if args.verbose else 30
    log = SeqzLogger(level=log_level)
    run_mpile2seqz_binning(args, log=log)


if __name__ == "__main__":
    main()
