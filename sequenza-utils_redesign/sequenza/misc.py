from __future__ import division

import sys
import gzip
import argparse
import os
import signal
import shutil
import subprocess


class SequenzaError(Exception):
    """Base class for sequenza-utils redesign errors."""


class DependencyError(SequenzaError):
    """Missing required runtime dependency."""


class OutputConfigurationError(SequenzaError):
    """Invalid output configuration."""


class InputDataError(SequenzaError):
    """Invalid input content or incompatible input files."""


class ChromosomeNamingError(InputDataError):
    """Input chromosome naming convention is incompatible."""


class ChromosomeSelectionError(InputDataError):
    """Chromosome selection cannot be satisfied from inputs."""


class RegionSpecificationError(InputDataError):
    """Requested region/chromosome specification is invalid."""


class QualityFormatError(InputDataError):
    """Unsupported quality-score format."""


class GCWindowError(InputDataError):
    """GC-window preparation or lookup failed."""


class ExternalToolError(SequenzaError):
    """External command invocation failed."""


class TabixError(ExternalToolError):
    """tabix invocation failed."""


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


class Fasta:
    '''
    Creates an iterable with genomic coordinates from a fasta file
    '''

    def __init__(self, file, n=60):
        self.fasta = file
        self.chromosome = None
        self.start = 1
        self.n = int(n)
        self.buffer = ''
    _sentinel = object()

    def next(self):
        if len(self.buffer) > self.n:
            fasta_line = ''
        else:
            if len(self.buffer) > 0:
                try:
                    fasta_line = next(self.fasta).strip()
                except StopIteration:
                    results = (self.chromosome, self.start,
                               self.start + len(self.buffer) - 1,
                               self.buffer)
                    self.buffer = ''
                    return results
            else:
                fasta_line = next(self.fasta).strip()
        if fasta_line.startswith('>'):
            if len(self.buffer) > 0:
                results = (self.chromosome, self.start, self.start +
                           len(self.buffer) - 1, self.buffer)
            else:
                results = None
            self.chromosome = fasta_line.lstrip('>').split()[0]
            self.buffer = ''
            self.start = 1
        else:
            seq = self.buffer + fasta_line.upper()
            if len(seq) >= self.n:
                results = (self.chromosome, self.start,
                           self.start + self.n - 1, seq[0:self.n])
                self.buffer = seq[self.n:len(seq)]
                self.start = self.start + self.n
            else:
                self.buffer = seq
                results = None
        return results

    def close(self):
        self.fasta.close()

    def __iter__(self):
        return (iter(self.next, self._sentinel))


class zip_coordinates:
    '''
    Merge two object that have coordinate chromosome/position.
    The format of the objects must be a tuple with (coordinates, data)
    where coordinate is a tuple with chromosome,position_start, position_end
    and data is a tuple with the data. The data of the two object will be
    merged for matching lines.
    For the first object only the start coordinate is taken into account.
    '''

    def __init__(self, item1, item2):
        self.c2 = item2
        try:
            coordinates, self._last_data = next(self.c2)
        except StopIteration:
            coordinates, self._last_data = ((None, 0, 0), (None, ))
        self._chromosome, self._last_window_s, self._last_window_e = \
            coordinates
        self.c1 = item1
        self._last_chromosome = None
    _sentinel = object()

    def __next__(self):
        return self.next()

    def next(self):
        self.c1_line = next(self.c1)
        while True:
            if self._chromosome == self.c1_line[0][0]:
                self._last_chromosome = self._chromosome
                if self.c1_line[0][1] >= self._last_window_s and \
                        self.c1_line[0][1] < self._last_window_e:
                    data = self.c1_line[1] + self._last_data
                    return (self.c1_line[0], data)
                elif self.c1_line[0][1] < self._last_window_s:
                    self.c1_line = next(self.c1)
                elif self.c1_line[0][1] >= self._last_window_e:
                    coordinates, self._last_data = next(self.c2)
                    self._chromosome, self._last_window_s, \
                        self._last_window_e = coordinates
            else:
                if self._last_chromosome != self._chromosome and \
                        self._last_chromosome is not None:
                    self.c1_line = next(self.c1)
                else:
                    coordinates, self._last_data = next(self.c2)
                    self._chromosome, self._last_window_s, \
                        self._last_window_e = coordinates

    def close(self):
        self.c1.close()
        self.c2.close()

    def __iter__(self):
        return (iter(self.next, self._sentinel))


class indexed_pileup:
    '''
    Use tabix via subprocess to slice the pileup data and return
    an iterable object
    '''

    def __init__(self, pileup, tabix_bin='tabix', regions=None):
        if regions is None:
            regions = []
        tabix_bin = shutil.which(tabix_bin)
        if tabix_bin is None:
            raise DependencyError((
                'Please install tabix or provide tabix path in the '
                'appropriate argument'))
        tabix = [tabix_bin, pileup] + regions
        self.proc = subprocess.Popen(tabix, stdout=subprocess.PIPE,
                                     bufsize=4096)

    def __iter__(self):
        for line in self.proc.stdout:
            yield line.decode('utf-8')

    def close(self):
        kill_subproc(self.proc)
        self.proc.stdout.close()


def kill_subproc(proc):
    try:
        proc.kill()
        proc.wait()
    except AttributeError:
        os.kill(proc.pid, signal.SIGKILL)
        os.waitpid(proc.pid, 0)


class DefaultHelpParser(argparse.ArgumentParser):

    def error(self, message):
        import sys
        sys.stderr.write('error: %s\n' % message)
        self.print_help()
        sys.exit(2)
