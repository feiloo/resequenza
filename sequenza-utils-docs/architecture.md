# Architecture

## High-Level Design

`sequenza-utils` is a streaming command-line toolkit. The architecture is built around:

- thin CLI wrappers in `sequenza/programs/*.py`
- reusable parsing/transform modules in `sequenza/*.py`
- optional C acceleration for pileup parsing (`sequenza.c_pileup`)

Primary entry point:

- module: `sequenza.commands`
- CLI: `sequenza-utils` (console script) or `python3 -m sequenza.commands`

## Module Roles

- `sequenza.commands`: builds top-level parser, discovers subcommands, dispatches execution.
- `sequenza.programs.*`: argument parsing and orchestration per command.
- `sequenza.samtools`: wrappers for `samtools` and `tabix` subprocess calls.
- `sequenza.pileup` / `sequenza.c_pileup`: mpileup base parsing and per-base counts.
- `sequenza.seqz`: seqz row generation and binning logic.
- `sequenza.vcf`: VCF FORMAT parsing and conversion inputs for seqz records.
- `sequenza.wig` and `sequenza.fasta`: wiggle and FASTA streaming iterators.
- `sequenza.izip`: coordinate-based stream joins.

## Dataflow Patterns

### BAM-to-seqz path

1. `bam2seqz` opens tumor + normal streams.
2. If BAM input is used, `samtools view | samtools mpileup` is spawned.
3. Coordinates from normal/tumor are joined with GC wiggle by genomic position.
4. `do_seqz()` computes depth ratio, allele fractions, zygosity, and metadata.
5. Output is written as seqz (optionally `.gz`) and tabix indexed.

### VCF-to-seqz path

1. `snp2seqz` parses VCF header/records and sample FORMAT tags.
2. VCF stream is joined with GC wiggle by coordinate.
3. Allele/depth values are converted into seqz fields.
4. Output is written and tabix indexed if compressed.

## Parallel Model

Only `bam2seqz` supports built-in multiprocessing (`--parallel`). It splits work by user-provided chromosome list (`-C ...`) and writes one output file per region.

## Reliability Characteristics

- Stream-based processing avoids loading whole files into memory.
- External tool failures surface quickly because subprocess pipes are direct.
- Indexed compressed outputs are produced for downstream random access.
