from pathlib import Path
from setuptools import setup, Extension
from sequenza import __version__
import sys
# import os
# os.environ['CC'] = 'g++-7'
# os.environ['CXX'] = 'g++-7'

install_requires = []
common_compile_args = []

if sys.platform != 'win32':
    # Keep shared-extension builds position independent even when toolchain
    # defaults differ across Linux distributions or architectures.
    common_compile_args.append('-fPIC')

if sys.version_info < (2, 7):
    raise Exception('sequenza-utils requires Python 2.7 or higher.')

try:
    import argparse
except ImportError:
    install_requires.append('argparse')


def list_lines(comment):
    for line in comment.strip().split('\n'):
        yield line.strip()


classifier_text = """
    Development Status :: 4 - Beta
    Intended Audience :: Developers
    Intended Audience :: Science/Research
    Intended Audience :: Healthcare Industry
    Operating System :: OS Independent
    License :: OSI Approved :: GNU General Public License v3 (GPLv3)
    Programming Language :: C++
    Programming Language :: Python
    Programming Language :: Python :: 2.7
    Programming Language :: Python :: 3.4
    Programming Language :: Python :: 3.5
    Programming Language :: Python :: 3.6
    Programming Language :: Python :: Implementation :: CPython
    Programming Language :: Python :: Implementation :: PyPy
    Topic :: Scientific/Engineering :: Bio-Informatics
    Topic :: Utilities
"""

setup(
    name='sequenza-utils',
    version=__version__.VERSION,
    description=('Analysis of cancer sequencing samples, '
                 'utilities for the sequenza R package'),
    long_description=(Path('README.txt').read_text()
                      if Path('README.txt').exists()
                      else Path('README.md').read_text()),
    author=__version__.AUTHOR,
    author_email=__version__.EMAIL,
    url=__version__.WEBSITE,
    license='GPLv3',
    packages=['sequenza'],
    ext_modules=[
        Extension('sequenza.c_pileup',
                  sources=['sequenza_core/src/parsers.cpp',
                           'bindings/python/c_pileup.cpp'],
                  language='c++',
                  extra_compile_args=common_compile_args,
                  include_dirs=['sequenza_core/include',
                                'sequenza_core/src',
                                'bindings/python']),
        Extension('sequenza.c_seqz',
                  sources=['sequenza_core/src/parsers.cpp',
                           'sequenza_core/src/core.cpp',
                           'bindings/python/c_seqz.cpp'],
                  language='c++',
                  extra_compile_args=common_compile_args,
                  include_dirs=['sequenza_core/include',
                                'sequenza_core/src',
                                'bindings/python'],
                  libraries=['hts', 'z']),
    ],
    test_suite='test',
    entry_points={
        'console_scripts': ['sequenza-utils = sequenza.main:main']
    },
    install_requires=install_requires,
    classifiers=list(list_lines(classifier_text)),
    keywords='bioinformatics cancer tumor NGS sequencing'
)
