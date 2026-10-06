# Sequenza and Resequenza

## Current state (2026-10-06)

The resequenza production entry point is `run_sequenza_redesign.sh`, using
matched indexed pileups, a reference FASTA/FAI, and an explicit `--sex`.
All original primary audit fixes are implemented. The local baseline and
scoped WES correctness/repeatability checks passed. Follow-up failure tests
found two open defects, PRE-004 and OPS-002; this is not a production-release claim.
See [production readiness and remaining tasks](production_readyness.md), the
[bug register](bug_audit.md), and [release/WES follow-up evidence](verification/release-wes-2026-10-06/README.md).
The original BAF bandwidth behavior is retained by explicit decision, with
its warnings and statistical concern [documented in the audit](bug_audit.md#baf-bandwidth-policy-original-behavior-retained).
The fresh full strict package check completed with 0 errors, 1 warning, and
3 notes; all 356 expectations ran without skips. Next: fix the two newly
exposed defects. WES evidence review, exact repeatability, and bounded upstream
BAM comparisons are complete; no large artifacts were archived. Container/distro
and WGS work remain deferred. All of this evidence is local, not a container test.

## Legacy Sequenza BAM-mode workflow

this project, improvements and ports are based on sequenza-utils tag 3.0.0 commit: 628964e0041567352edb42288ed8ae81f263cd42
and sequenza 3.0.0 commit: 4ba0b8fe4b5ee5e8c53b389c6c89af4659e345cc
and copynumber commit 2e31d59f558d5e3e44215da2f612707791e3f030 from the copynumber hg38 fork repo: https://github.com/ShixiangWang/copynumber

Use this command from the repository root to run the pipeline with existing BAMs:

```bash
export R_LIBS_USER=/root/sequenza1/.Rlib

./run_sequenza_cnv.sh \
  --tumor-bam WES_EA_T_1.bwa.dedup.bam \
  --normal-bam WES_EA_N_1.bwa.dedup.bam \
  --reference reference/Homo_sapiens_assembly38.fasta \
  --sex female \
  --outdir out_wes \
  --threads 20 \
  --no-systemd-limit
```

## Notes

- The script now caches preprocessing outputs in `out_wes/seqz/`. Re-running will skip completed preprocessing files.
- `--threads 20` enables parallel chromosome-level `mpile2seqz` preprocessing and then merges outputs automatically.
- If you want memory limits enabled via `systemd-run`, remove `--no-systemd-limit`.
- Required system tools for preprocessing: `samtools`, `tabix`, `bgzip` (from `htslib-tools`).
