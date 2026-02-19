# Repository-Specific Notes

This file records local behavior changes made in this repository versus older upstream assumptions.

## Python 3.13 Compatibility Patch

File changed:

- `sequenza-utils/sequenza/samtools.py`

Change:

- replaced `distutils.spawn.find_executable` with `shutil.which`

Reason:

- `distutils` is removed in modern Python versions (including Python 3.13).

## Argparse Duplicate Subparser Patch

Files changed:

- `sequenza-utils/sequenza/programs/bam2seqz.py`
- `sequenza-utils/sequenza/programs/gc_wiggle.py`
- `sequenza-utils/sequenza/programs/pileup2acgt.py`
- `sequenza-utils/sequenza/programs/seqz_binning.py`
- `sequenza-utils/sequenza/programs/seqz_merge.py`
- `sequenza-utils/sequenza/programs/snp2seqz.py`

Change:

- `add_parser()` now returns existing parser if already registered.

Reason:

- avoids `argparse.ArgumentError: conflicting subparser` during command dispatch in current runtime.

## How To Run from Local Source

```bash
PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands --help
```

This path is useful when the `sequenza-utils` console script is not globally installed.
