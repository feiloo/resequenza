import shlex
import subprocess
import os
import signal
import shutil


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
            raise Exception((
                'Please install tabix or provide tabix path in the '
                'appropriate argument'))
        tabix = "%s %s" % (tabix_bin, pileup)
        tabix = shlex.split(tabix) + regions
        self.proc = subprocess.Popen(tabix, stdout=subprocess.PIPE,
                                     bufsize=4096)

    def __iter__(self):
        for line in self.proc.stdout:
            yield line.decode('utf-8')

    def close(self):
        kill_subproc(self.proc)
        self.proc.stdout.close()


def tabix_seqz(file_name, tabix_bin='tabix', seq=1, begin=2, end=2, skip=1):
    '''
    Index a seqz file with tabix
    '''
    tabix_bin = shutil.which(tabix_bin)
    if tabix_bin is None:
        raise Exception((
            'Please install tabix or provide tabix path in the '
            'appropriate argument'))
    tabix = "%s -f -s %s -b %s -e %s -S %s %s" % (
        tabix_bin, seq, begin, end, skip, file_name)
    tabix = shlex.split(tabix)
    proc1 = subprocess.Popen(tabix)
    proc1.communicate()


def kill_subproc(proc):
    try:
        proc.kill()
        proc.wait()
    except AttributeError:
        os.kill(proc.pid, signal.SIGKILL)
        os.waitpid(proc.pid, 0)
