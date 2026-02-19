# Dependencies

## Python Runtime

- Python: supports 2.7+ historically; repository is currently used with Python 3.
- Package-level Python dependencies: effectively stdlib only in this codebase.
- Build-time extension: `sequenza.c_pileup` C extension compiled from `sequenza/src/*.c`.

If C extension import fails, code falls back to pure-Python pileup parser.

## External Command Dependencies

Required for core workflows:

- `samtools`: required by `bam2seqz` when input mode is BAM.
- `tabix`: required for indexing/querying compressed pileup/seqz outputs.

Commonly needed with ecosystems around this repo:

- `bgzip` (from htslib tools) for manual merge/index pipelines.
- `bwa` only needed for this repo's integration tests or FASTQ-to-BAM flows outside `sequenza-utils` core commands.

## Build/Install Toolchain

For source installation with C extension:

- C compiler toolchain (e.g., `gcc`)
- Python headers for your Python version
- `setuptools`/`pip`

## Documentation Dependencies

Sphinx docs in upstream `sequenza-utils/docs` use:

- `sphinxcontrib-programoutput`

## Environment Notes

Common execution style in this repo:

```bash
PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands <subcommand> ...
```

This avoids requiring a global `sequenza-utils` install and runs directly from local source.

## Repo-Specific Compatibility Notes

Current local patches include:

- Python 3.13 compatibility in `sequenza.samtools` (`shutil.which` replacing deprecated `distutils.spawn.find_executable`).
- Idempotent subparser registration across subcommands to avoid argparse duplicate-subparser errors.
