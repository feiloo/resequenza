# Clean Fedora 42 Container Workflow

## Status note (2026-10-06)

This page documents a legacy **compatibility** workflow, not a completed
current-code correctness gate. Container/distro testing is paused. Historical
PRoot/chroot or host runs are not Podman/Docker validation, and image/tool smoke
success is not WES correctness evidence. See `production_readyness.md` and
`container_envs/README.md` for current scope and limitations.

The separate [2026-10-06 local WES validation](verification/wes-correctness-2026-10-06/README.md)
passed scoped correctness checks from verified cached pileups, with recorded
weighted-density warnings. It was not a container run or BAM-to-results rerun.
The [local follow-up](verification/release-wes-2026-10-06/README.md) completed a
full strict package check, WES repeatability/review, and bounded upstream BAM
comparisons. New failure tests exposed PRE-004 and OPS-002. None of these
results changes the paused container-validation status.
Those two defects are [now fixed](verification/pre004-ops002-2026-10-06/README.md)
and pass local regressions; the latest fix checks are not a container or full
WES rerun either.

The CNV/preprocessing fixes deliberately change some original outputs.
An equality failure must be investigated and classified; do not weaken the
checks or rebaseline automatically to hide it.

This is the current clean workflow for running the redesign equality test in a
Fedora 42 container with `podman`.

The intent is:
- use a clean in-container clone of the repo
- read input data only from host `primary_testdata`
- keep all writable outputs under the clone-local `ephemeral_build_testdata`
- never write into host `primary_testdata`

## Primary Input Data

Required files:
- `primary_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam`
- `primary_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam.bai`
- `primary_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam`
- `primary_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam.bai`
- `primary_testdata/reference/Homo_sapiens_assembly38.fasta`

Current SHA-256 hashes:
- `9303ebfaa46e006e7d7de36704c3ca01a5eb249945db71a9f92c78a77df46be6`  `primary_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam`
- `00201aeb890908339831f58022cb8aa6304a36f5c209edce9f919f87dc227ff5`  `primary_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam`
- `93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564`  `primary_testdata/reference/Homo_sapiens_assembly38.fasta`

If these hashes change, the baseline test inputs changed.

## Recommended Precondition

If you want the cleanest possible run, commit the repo changes first:

```bash
git status
git add -A
git commit -m "chore: stabilize redesign equality container workflow"
```

Reason:
- the container runner clones committed content into the container
- then overlays a small set of host working-tree harness scripts into that clean clone

## Command

Run:

```bash
bash container_envs/run_test_redesign_equal_fedora_42.sh --rebuild-image --runtime podman -- --sex female --wipe-cache
```

`podman` is the default runtime. `--rebuild-image` is recommended when the
containerfile or system dependency set changed.

## What The Runner Does

1. Builds `sequenza1:fedora-42` if needed.
2. Mounts the repository read-only at `/src`.
3. Mounts host `primary_testdata` read-only at `/primary_testdata_ro`.
4. Creates a clean git clone inside the container at `/work/repo`.
5. Overlays these host working-tree files into that clone:
   - `test_redesign_equal.sh`
   - `run_sequenza_redesign.sh`
   - `run_sequenza_cnv.sh`
   - `compose_sequenza_redesign_cran_bundle.sh`
6. Creates fresh clone-local R libraries under:
   - `/work/repo/ephemeral_build_testdata/r_libs/old_sequenza_300`
   - `/work/repo/ephemeral_build_testdata/r_libs/redesign_sequenza_300`
7. Installs the host-known working R package versions for:
   - `pbapply`
   - old-baseline `squash`
   - old-baseline `readr`
8. Runs:

```bash
bash test_redesign_equal.sh \
  --tumor-bam /primary_testdata_ro/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam \
  --normal-bam /primary_testdata_ro/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam \
  --reference /primary_testdata_ro/reference/Homo_sapiens_assembly38.fasta \
  --sex female \
  --wipe-cache
```

## Isolation Rules

- host `primary_testdata` is read-only input only
- host `ephemeral_build_testdata` is not mounted into the container
- all build products, caches, temporary files, and R libraries are created only under:
  - `/work/repo/ephemeral_build_testdata`

## Alternative Solutions SLPP Tolerance

The equality test treats small numeric drift in `SLPP` from
`*_alternative_solutions.txt` differently from structural output changes.

`SLPP` is the score copied from the cellularity/ploidy posterior grid:
- `baf.model.fit()` computes raw `LPP` values for every candidate
  `(ploidy, cellularity)` grid point.
- The grid is normalized with a log-sum-exp calculation and returned as
  `cp.table$lpp`.
- `alternative.cp.solutions()` writes the selected alternative solution score
  as `SLPP = cp.table$lpp[idx.p, idx.c]`.

This value is a floating-point posterior support score, not a primary solution
identity. Small changes can occur across CPU architectures, R builds, compiler
settings, and math libraries because the value depends on large numeric
reductions plus `exp()` / `log()` normalization.

The allowed drift is intentionally narrow and only applies to `SLPP`.
The test must still fail hard if:
- the columns differ
- the row count differs
- `cellularity` differs
- `ploidy` differs
- row ordering/ranking changes through changed solution keys
- `SLPP` differs beyond the explicit tolerance
- `segments`, `mutations`, or `confints_CP` differ

This policy tolerates architecture-level floating-point noise in a diagnostic
score while still treating changed biological calls or changed solution
structure as real regressions.

## Expected Use

Use this workflow when validating that:
- redesign and baseline still agree end-to-end
- the redesign package builds from a clean source state
- the test does not depend on host build artifacts or writable host caches

## Preserved Legacy Evidence

The completed 2026-07-03 GRCh38 WES equality run is preserved under
`verification/legacy-wes-parity-2026-07-03/`. That directory contains the
Git-committable provenance, dependency inventories, checksums, result schemas,
and logs. Its large inputs, exact installed R libraries, source bundle, and
comparison outputs are staged separately under the Git-ignored
`external_archive/legacy-wes-parity-2026-07-03/` for transfer to durable
external storage.

Verify either the local staging copy or an externally archived copy with:

```bash
bash verification/legacy-wes-parity-2026-07-03/verify-external-archive.sh \
  /path/to/legacy-wes-parity-2026-07-03
```

This is historical compatibility evidence for the inferred July 3 source
revision. The separate `verification/cnv005-fix-2026-07-15/` set records a later
CNV-005-era WES gate. Neither validates all subsequent scientific fixes or the
current source. Files named `current-head-status.md` inside historical evidence
sets describe the head at collection time, not today's head.
