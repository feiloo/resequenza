# Legacy WES Parity Evidence: 2026-07-03

## Purpose

This evidence set preserves the completed GRCh38 SEQC WES comparison between
the adapted Sequenza 3.0.0 baseline and `sequenza_redesign`. It is the durable
legacy-behavior oracle to retain before removing the old implementation from
the active source tree.

The run regenerated the old and redesign analysis outputs, regenerated the
normal and tumor pileups, covered all 24 canonical chromosomes, and compared
four final result files. All four files were byte-identical.

## Scope

- sample: `tumor_vs_normal`
- tumor: `WES_EA_T_1.bwa.dedup.bam`
- normal: `WES_EA_N_1.bwa.dedup.bam`
- reference: Broad/GATK `Homo_sapiens_assembly38.fasta`
- assembly setting: `hg38`
- bin width: 50
- worker count: 8
- memory setting: 64 GB; the recorded run used the per-process `ulimit -v`
  fallback rather than a process-tree cgroup
- chromosome scope: `chr1` through `chr22`, `chrX`, and `chrY`
- baseline parser: pure Python; the broken legacy `c_pileup` extension was
  explicitly disabled

The exact top-level shell invocation was not written into the historical log.
The recorded steps correspond to this reproduction command:

```bash
bash ci.sh \
  --threads 8 \
  --memory-max 64G \
  --wipe-wes-pileups \
  --skip-wgs
```

`ci.sh` wipes WES analysis output by default. The historical log confirms that
both WES analysis caches and both pileups were removed before recomputation.

## Source Revision

The evidence log did not embed a Git commit or dirty-worktree status. The
latest commit preceding the run was
`1ea494ba6368ebc175e93cfdffea826940d775f4`, and no later commit existed until
2026-07-15. This is therefore the best reconstructable source revision, but it
is explicitly recorded as inferred rather than cryptographically proven.

The current collection head was
`72e1ae963a2dab7d14d676496344d38f0a784b76`. The July 3 result must not be used
as evidence that those later partition, cache, parser, and chromosome-selection
changes passed full WES equality. A final current-head equality run remains a
separate pre-cleanup gate.

## Tracked Metadata

- `run-metadata.tsv`: run configuration and provenance facts.
- `source-revisions.tsv`: inferred source revision and Git object IDs.
- `dependencies.tsv`: dependency fingerprint printed by the run.
- `r-library-inventory.tsv`: complete package inventory from the archived R
  libraries.
- `input-sources.tsv`: canonical download locations.
- `inputs.sha256`: independently recomputed primary-input hashes.
- `result-inventory.tsv`: result schemas, sizes, and row counts.
- `legacy-results.sha256`: baseline result hashes.
- `redesign-results.sha256`: rewrite result hashes.
- `archive-summary.tsv`: payload size, file count, and manifest identity.
- `external-archive.sha256`: manifest for the separately staged payload.
- `logs/`: the original CI input, package-check, and equality logs, plus the
  current-head audit and archive-verification receipts.

## External Payload

The associated ignored staging directory is:

```text
external_archive/legacy-wes-parity-2026-07-03/
```

It contains:

- six primary BAM, BAI, FASTA, and FAI files;
- the four baseline and four rewrite comparison outputs;
- the original verification logs;
- tar archives of the exact old and redesign installed R libraries;
- a Git bundle containing repository history through collection `HEAD`.

The staged payload contains 22 files and 25,774,206,957 logical bytes. The
large inputs and result files are hard links to existing local files; only
about 70 MB of R-library archives, Git history, and copied logs was newly
allocated while staging.

Pileups, raw seqz, binned seqz, plots, and PDFs are intentionally excluded.
They require roughly 69 GB locally and are reproducible from the archived
BAM/reference inputs and source. The four final comparison outputs are the
durable compatibility oracle.

## Verification

Verify the staged or externally copied payload with:

```bash
bash verification/legacy-wes-parity-2026-07-03/verify-external-archive.sh \
  /path/to/legacy-wes-parity-2026-07-03
```

The verifier first requires the archive's `MANIFEST.sha256` to match the
Git-tracked `external-archive.sha256`, then verifies every archived file.

## Interpretation

This evidence establishes legacy compatibility for the recorded WES fixture.
It does not establish clinical validity, independent CNV truth, or correctness
of inherited defects shared by both implementations. Intentional fixes to
those defects should diverge from this oracle only with finding-specific tests
and independently specified expected behavior.
