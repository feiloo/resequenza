from __future__ import division

import sys
import gzip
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


def countN(x, n):
    gc = x.count(n)
    return 100 * gc / len(x)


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
