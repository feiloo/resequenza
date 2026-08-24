from contextlib import contextmanager
import sys
import gzip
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


class ReferenceConsistencyError(InputDataError):
    """Normal, tumor, and FASTA reference identities are inconsistent."""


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


@contextmanager
def indexed_pileup(pileup, tabix_bin='tabix', regions=None):
    '''
    Context-managed tabix reader for indexed pileup slices.
    Yields a text stream over selected regions.
    '''
    if regions is None:
        regions = []
    tabix_bin = shutil.which(tabix_bin)
    if tabix_bin is None:
        raise DependencyError(
            'Please install tabix or provide tabix path in the '
            'appropriate argument')
    cmd = [tabix_bin, pileup] + regions
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        text=True,
        bufsize=4096,
    )
    try:
        yield proc.stdout
    finally:
        if proc.stdout is not None:
            proc.stdout.close()
        if proc.poll() is None:
            proc.terminate()
            try:
                proc.wait(timeout=2)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
        else:
            proc.wait()
