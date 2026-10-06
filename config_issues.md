# Preprocessing Configuration Status

Last reviewed: 2026-10-06.

## Resolved production default mismatch

The old issue was that switching from the Python CLI to an R/native call could
silently select different genotype thresholds. The current production R wrapper
and Python CLI agree:

| Parameter | Production R wrapper / effective CLI | Low-level Python `do_seqz` default |
|---|---|---|
| Minimum summed depth | 20 | 20 |
| Quality threshold (ASCII) | 53 | 53 |
| Homozygous threshold | 0.9 | 0.85 |
| Heterozygous threshold | 0.25 | 0.35 |
| Forward-strand threshold | -0.2 | -0.1 |

The CLI's Phred threshold 20 in Sanger format becomes ASCII 53.
`sequenza_redesign/R/sequenza_core_bindings.R` supplies the production values;
`run_sequenza_redesign.sh` records them in its seqz cache key.
The native `RunMpile2SeqzConfig` receives explicit values, rather than providing
the conflicting R defaults described in the older version of this document.

The lower-level Python convenience functions retain historical kernel defaults.
Direct API callers must specify thresholds explicitly when comparing against
the production workflow. Those different API defaults are not proof of a
remaining production-path mismatch.

## Other current contracts

- `--sex female|male` is mandatory and recorded; no silent sex inference.
- The supported production assembly/profile is hg38/GRCh38.
- `intersection` supports canonical subsets. `canonical24` requires chr1-22
  and includes X/Y from the input intersection; it does not require Y in females.
- Chromosome CLI arguments select whole chromosomes, not coordinate ranges.
- `--samtools` in the redesign preprocessing API/CLI is a deprecated
  compatibility option; FASTA consistency reads use HTSlib.

## Remaining tasks

Keep these defaults synchronized in help, wrappers, manifests, and tests.
If the public low-level API defaults are unified later, treat that as an
explicit compatibility change, not an incidental refactor.
The [2026-10-06 WES evidence](verification/wes-correctness-2026-10-06/README.md)
records the production thresholds above, bin width 50, female sex, and hg38.
Do not change these to restore equality with known-buggy legacy results.
