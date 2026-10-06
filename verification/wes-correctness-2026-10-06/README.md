# WES correctness validation — 2026-10-06

Result: **scoped checks passed, with recorded weighted-density warnings**.
This is a local, fresh pileup-to-results run of the corrected rewrite, not an
original/rewrite equality gate, a BAM-to-results rerun, a container test, or
an independent biological truth-set benchmark.

## Source, environment, and inputs

- Application revision: `1cb87d8a40a80fbdccd53fb654f04643bc86b90e`.
  The last application fix was `196bd9e` (thread-isolated HTSlib FASTA reads).
  No application source was changed during this validation. New audit scripts
  and documentation are separate from the application under test.
- Freshly composed package, compiled and installed in an isolated R library.
  Local workspace: Fedora 42-labelled aarch64 environment, R 4.5.3, GCC 15.2.1,
  HTSlib/tabix 1.23.1, Python 3.13.13. This environment label does not establish
  a newly provisioned Podman/Docker distro test. Exact queried package records
  and R session information are in `reports/`; missing RPM names in the query
  are retained, with header-owning package names recorded separately.
- SEQC WES EA tumor/normal BAMs, indexes, and GRCh38 FASTA/FAI matched all six
  pre-existing hashes from the July CNV-005 evidence. Both historical compressed
  pileups and their indexes matched their pre-existing manifests. Verification
  read all input bytes; no mismatches were repaired or inputs regenerated.
- Historical pileups were treated as pinned inputs, not as a claimed fresh
  cache hit for today's samtools toolchain. Approximately 65.2 GiB of existing
  compressed pileups were reused. They were not recomputed from BAMs.
- Fresh input symlinks referenced the compressed pileups; their tabix indexes
  were copied into scratch before the runner reindexed them. Original indexes,
  legacy outputs, and `primary_testdata/` were not modified.
- Parameters: female, hg38/GRCh38, `canonical24`, ignore noncanonical contigs,
  8 workers, bin width 50, depth sum 20, ASCII quality threshold 53, homozygous
  threshold 0.9, heterozygous threshold 0.25, forward threshold -0.2. Standard
  ASPCF segmentation used gamma 80 and kmin 10. All 24 canonical partitions
  were produced; the female results exclude Y.

Run directory: `ephemeral_build_testdata/wes-correctness.aPU8SC/`.
The pipeline completed successfully in approximately 7.5 minutes including
installation, preprocessing, extraction, fitting, and result writing. The
later independent checks and investigations took additional time. Fresh
scratch use was 304 MiB after validation, with about 312 GiB free.

The runner enforced a 45-minute timeout, sampled disk usage every 15 seconds,
and stopped if free space fell below 100 GiB or scratch exceeded 10 GiB.
The 64 GiB memory wrapper fell back to **per-process** `ulimit`, not an
aggregate process-tree limit. OpenMP/BLAS used one thread each.

## What passed

| Check | Result |
|---|---|
| Pinned primary and cached pileup input hashes | All matched |
| Fresh production pipeline | Exit 0; no parallel FASTA deadlock |
| Published seqz partition manifest hashes | All 25 entries matched (24 partitions plus partition metadata) |
| Full seqz structural/legacy comparison | 4,767,204 rows inspected; 2,185,210 variant rows have their own bin's GC |
| Independent pileup/FASTA reconstruction | 238 deterministic sampled bins, 635 seqz rows, 12,115 matched pileup positions passed |
| Independent raw GC/depth counts | All 92,531 histogram entries matched |
| Independent GC-normalized depth counts | All 86,619 histogram entries matched; average-depth model factor checked |
| Independent segment statistics | All 380 interval counts, weighted ratios, SDs, and BAF modes matched |
| Independent final CN enumeration | All 380 CN states, allele splits, and posterior scores matched |
| Independent fitting-grid calculation | All 5,551 grid points matched; 186 fit segments; selected cellularity 1, ploidy 3.2 |
| Output invariants | 380 segments, 4,700 mutation rows; finite scores, valid allele sums and female normal CN, no female Y results |
| Repeat extraction | Segment statistics reproduced within 1e-12; every warning captured |
| Oracle self-tests | 7/7 passed, including malformed-input and wrong-GC negative controls |

`check-preprocessing.py` imports no Sequenza code: it reads FASTA using FAI
offsets and implements a separate pileup parser and bin calculator. Sampling
uses seed 20261006, six reservoir bins per chromosome, plus up to four
GC-changing boundary bins. It is not an exhaustive pileup-level oracle for
every WES locus. All seqz rows are scanned, but only the sampled bins are
independently regenerated from pileup and FASTA.

`check-results.R` does not load Sequenza. It recomputes interval statistics,
the finite-uncertainty median/floor policy, candidate CN scores, and normalized
fitting-grid probabilities using base R. Integer counts/calls require equality;
floating statistics and scores use 1e-10 relative-scaled tolerance and the
grid uses 1e-9. BAF density uses the same base-R `density()` primitive; this
checks implementation consistency, not independent validation of that
statistical choice. Mutation checks are invariants, not an independent
mutation-likelihood calculation. Segmentation itself is not independently
reimplemented; boundary changes were tested by controlled input ablation.

## Classified legacy differences

The comparator is the existing August `out_wes_old300` result, whose five
result hashes matched its pre-existing manifest. It contains 380 segments;
do not conflate this with the 381-segment July snapshot discussed in the bug
audit. The legacy seqz had no located pre-existing pin: its current hash is
recorded as a snapshot, not proof of historical authenticity. It is a
diagnostic comparator, not the independent correctness oracle.

- PRE-001: all 40,307 changed GC fields are new-bin boundary variants that
  formerly carried the preceding bin's GC. There are also 42,819 explained
  adjacent variant/summary row swaps. Only that precise swap is permitted;
  all other fields must match (1e-12 tolerance for numeric text conversion).
- Two chr15 intervals changed; the other 378 intervals are identical. With
  current segmentation code held fixed, legacy GC assignments and histogram
  inputs reproduce the old boundaries, while corrected inputs reproduce the
  new boundaries. The complete four-way ablation is in `chr15-ablation.tsv`.
- CNV-004: ratio/BAF count increases on all shared intervals exactly equal
  the observations at their segment starts. There are 389 ratio observations
  at starts across the complete current segment table.
- Across the 378 shared intervals, 24 total-CN calls and 28 allele-specific
  calls differ. All current segment summaries and CN scores pass the
  independent corrected-model calculations above. Corrected preprocessing,
  boundary ownership, and finite-uncertainty handling are intentional changes;
  no legacy calls were adopted as expected truth. Nine legacy nonfinite scores
  become zero current nonfinite scores.

Initial audit attempts failed because the comparator assumed unchanged row
order and all segment boundaries. These failures are retained as
`preprocessing.log` and `result-checks.log`. The final checks specifically
account for the verified PRE-001 row swap and require the chr15 GC ablation;
they do not globally sort away differences or allow unexplained boundaries.
Final logs are `preprocessing-with-ablation-hist.log` and
`result-checks-normalization-verified.log`. The intermediate
`result-checks-reviewed.log` also passed, before adding the independent
GC-normalized histogram check.

## Warnings and remaining work

The production extraction logged “50 or more warnings.” A repeat extraction
captured **5,105**, all exactly:

```text
Selecting bandwidth *not* using 'weights'
```

They arise from weighted `stats::density()` calls in `b_allele_freq`: the
automatic bandwidth is selected without using those weights. The independent
segment audit also recorded 380 occurrences. No unexpected warning types were
observed, and repeat extraction reproduced the statistics. The production
code was not changed to hide the warnings. Decide explicitly whether the
existing bandwidth policy is intended or whether a weighted alternative
requires scientific evaluation. Build warnings about unused C++ helpers and
missing R documentation CSS also remain recorded.

Still needed: fresh strict package check; review before versioned fixture
promotion; durable archival of large outputs; full-pipeline repeatability;
separate upstream BAM-to-pileup validation; broader synthetic/fault-injection
coverage and independent biological truth sets. WGS and real container/distro
gates remain separate, unrun work. See [production readiness](../../production_readyness.md).

## Evidence and rechecking

`reports/` retains small logs, manifests, summaries, source identity, and the
literal executed runner. The runner's paths are tied to this run; for another
fresh run, use a new `mktemp -d` scratch directory after verifying inputs, and
keep the same disk/memory safeguards. It is not a cache-wiping helper.
Large inputs, histograms, generated seqz/results, and the installed R library
remain in scratch; they have **not** been copied to durable external storage.

Manifest bases:

- `primary-inputs.sha256`: repository root.
- `normal-pileup.sha256`, `tumor-pileup.sha256`:
  `ephemeral_build_testdata/tmp/redesign_equal/pileup/`.
- `legacy-results.sha256`: `ephemeral_build_testdata/out_wes_old300/results/`.
- `seqz.sha256`: the fresh run's `run/seqz/`.
- `results.sha256`: the fresh run's `run/results/`.
- `auxiliary.sha256`: the run directory; derived histograms, the chr15 subset,
  and fresh input indexes used by the audits.
- `evidence.sha256`: this evidence directory; excludes itself.

Verify those hashes before reuse. On mismatch, stop and report the expected
hash, actual hash, path, and a targeted manual cleanup command. Do not
automatically overwrite or regenerate a mismatching artifact.

The scripts are fixture-specific audits, not a general-purpose validation API.
To recheck existing, hash-verified outputs from the repository root:

```bash
set -euo pipefail
work="$PWD/ephemeral_build_testdata/wes-correctness.aPU8SC"
audit="$PWD/verification/wes-correctness-2026-10-06"
legacy="$PWD/ephemeral_build_testdata/out_wes_old300"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
df -h .
PYTHONDONTWRITEBYTECODE=1 python3 "$audit/test-preprocessing-audit.py"
python3 "$audit/check-preprocessing.py" \
  --seqz-prefix "$work/run/seqz/tumor_vs_normal.small.seqz" \
  --normal "$work/inputs/tumor_vs_normal.normal.pileup.gz" \
  --tumor "$work/inputs/tumor_vs_normal.tumor.pileup.gz" \
  --reference "$PWD/primary_testdata/reference/Homo_sapiens_assembly38.fasta" \
  --legacy-seqz "$legacy/seqz/tumor_vs_normal.small.seqz" \
  --report "$work/preprocessing.json"
# The recorded run created this read-only-input subset for the ablation.
# If absent, create it in scratch; do not replace any mismatching pinned file.
if [[ ! -e "$work/legacy-chr15.seqz" ]]; then
  awk -F '\t' 'NR == 1 || $1 == "chr15"' \
    "$legacy/seqz/tumor_vs_normal.small.seqz" > "$work/legacy-chr15.seqz"
fi
for check in ablation results warnings; do
  case "$check" in
    ablation) args=("$audit/check-chr15-ablation.R" "$work/r-library" "$work" "$legacy/results") ;;
    results) args=("$audit/check-results.R" "$work/run" "$work/preprocessing.raw-gc.tsv" "$legacy/results") ;;
    warnings) args=("$audit/check-extraction-warnings.R" "$work/r-library" "$work/run") ;;
  esac
  timeout --kill-after=10s 10m bash scripts/run_with_memory_limit.sh \
    --memory-max 64G --label wes-independent-check \
    -- Rscript --vanilla "${args[@]}"
done
```

The shell stops on a failing check. This validation did not change production
cache expectations or promote a new legacy baseline.
