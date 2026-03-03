from __future__ import division

import sys
import gzip
import argparse


def xopen(filename, mode='r'):
    '''
    Replacement for the "open" function that can also open
    files that have been compressed with gzip. If the filename ends with .gz,
    the file is opened with gzip.open(). If it doesn't, the regular open()
    is used. If the filename is '-', standard output (mode 'w') or input
    (mode 'r') is returned.
    '''
    assert isinstance(filename, str)
    if filename == '-':
        return sys.stdin if 'r' in mode else sys.stdout
    if filename.endswith('.gz'):
        return gzip.open(filename, mode)
    return open(filename, mode)


def split_coordinates(file_in):
    '''
    Generator to split a file that have chromosome and position
    as first two columns, keep the remaining part of the line
    as it is.
    The resulting object is a tuple: ((chromosome, position), (data, ))
    '''
    if file_in is not None:
        for line in file_in:
            chromosome, position, data = line.strip().split('\t', 2)
            position = int(position)
            yield ((chromosome, position, position + 1), (data, ))


def countN(x, n):
    gc = x.count(n)
    return 100 * gc / len(x)


class DefaultHelpParser(argparse.ArgumentParser):

    def error(self, message):
        import sys
        sys.stderr.write('error: %s\n' % message)
        self.print_help()
        sys.exit(2)
