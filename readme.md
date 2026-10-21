# Sequenza and Resequenza

## Current state (2026-10-06)

The resequenza production entry point is `run_sequenza_redesign.sh`, using
matched indexed pileups, a reference FASTA/FAI, and an explicit `--sex`.
All original primary audit fixes are implemented. The local baseline and
scoped WES correctness/repeatability checks passed. Follow-up defects PRE-004
and OPS-002 are now fixed; their expanded suite passes 21/21 in five runs.
This is not a production-release claim.
See [production readiness and remaining tasks](production_readyness.md), the
[bug register](bug_audit.md), and [latest fix evidence](verification/pre004-ops002-2026-10-06/README.md).
The original BAF bandwidth behavior is retained by explicit decision, with
its warnings and statistical concern [documented in the audit](bug_audit.md#baf-bandwidth-policy-original-behavior-retained).
The fresh full strict package check completed with 0 errors, 1 warning, and
3 notes; all 356 expectations ran without skips. Current fix checks include
177,004 pinned WES-subset parser rows, not a new full WES pipeline. Earlier WES
review/repeatability and upstream evidence remain scoped to their revisions.
Release decisions and full post-fix WES validation remain; no large archives
were created. Full resequenza container/distro and WGS work remain deferred.

## HRD scoring (optional, standalone)

The independent pure-R package **scarHRDcore** and its `hrd-score` CLI compute
HRD-LOH, TAI, LST and their sum from existing allele-specific segments:

```bash
./install_hrd.sh --prefix "$HOME/.local"
"$HOME/.local/bin/hrd-score" --input out/results/case_segments.txt --format sequenza \
  --sample-id case --assembly hg38 --output out/results/case_hrd.tsv
"$HOME/.local/bin/hrd-score" --input allele_specific.tsv --format generic \
  --assembly grch38 --output hrd.tsv
"$HOME/.local/bin/hrd-score" --input case.segments.txt --format ascat \
  --assembly hg38 --output case.hrd.tsv
./run_hrd_tests.sh
```

Only base R is needed at scoring time; no CNV refitting or Sequenza package
dependency. `./build_hrd.sh` produces a standard R source tarball plus SHA-256;
the installed package/CLI work without this checkout. For the compatibility
wrapper `./run_hrd.sh` or the production runner's optional `--hrd` stage, set
`SCARHRD_R_LIB="$HOME/.local/lib/R/library"`. Missing packages fail before
preprocessing/fitting. All 22 autosomes are required by default. The standalone component
also supports GRCh37 without changing resequenza's hg38-only policy.
ASCAT support requires `scarHRDcore` 0.2.0 or newer (reinstall/rebuild older
artifacts). It reads final `sample chr startpos endpos nMajor nMinor` columns;
the `.purityploidy.txt` is not needed and no copy-number adjustment is performed.
See the [input contract, preserved assumptions and limitations](src/hrd/README.md)
and [pinned scarHRD provenance/debloating](src/hrd/UPSTREAM.md). These are genomic
scar scores, not a validated clinical HRD-positive/negative classification.

For the small HRD-only container, installed directly from source without a tarball:

```bash
./build_hrd_container.sh
podman run --rm localhost/scarhrdcore:latest hrd-score --help
```

The image has no fixed entrypoint; supply `hrd-score` or a shell command
explicitly. The helper builds and runs a tiny real-container scoring smoke. See
[container usage](src/hrd/README.md#small-standalone-container) for mounted inputs,
Docker, and the scope of the completed Podman/arm64 check.

For a locally installable Conda package, use `./build_hrd_conda.sh --outdir NEW_DIR`
from a build environment containing `conda-build` and `conda-index`. It produces
`r-scarhrdcore`, an indexed `file:///` channel and `environment.yml` for Nextflow's
process `conda` directive. See [Conda / Nextflow usage](conda_hrd/README.md),
including why installing only into `base` is not sufficient.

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
