# Repository Guidelines

## Project Structure & Module Organization
This repository is currently minimal and does not yet define application modules. Use this layout as you add code:
- `src/`: application/source code
- `tests/`: automated tests mirroring `src/`
- `assets/`: static files (images, sample data, fixtures)
- `scripts/`: local automation helpers
- `docs/`: design notes and contributor-facing documentation

Keep modules small and focused. Group by feature first, then by technical layer where needed.

## Build, Test, and Development Commands
No project-specific build/test pipeline is configured yet. Until one is added, use:
- `ls -la`: quick workspace check
- `rg --files`: list repository files
- `git init` (if needed): initialize version control

When build/test tooling is introduced, add canonical commands to this section (for example, `make test`, `npm test`, or `pytest`).

HRD component commands (no add-on R packages; container/Conda setup may download dependencies):

- `./build_hrd.sh [--outdir DIR]`: pure-R `scarHRDcore` source tarball plus SHA-256
- `./install_hrd.sh --prefix DIR [--tarball FILE]`: install library and `DIR/bin/hrd-score`; explicit `--force` for upgrades
- `DIR/bin/hrd-score --help`: standalone generic/Sequenza/ASCAT segment scoring
- `SCARHRD_R_LIB=DIR/lib/R/library ./run_hrd.sh --help`: checkout compatibility wrapper
- `./run_hrd_tests.sh`: clean R package check, installed API/upstream/CLI tests outside the checkout, installer safety and pipeline gates; small logs retained in `/tmp/scarhrd-package.*`
- `./build_hrd_container.sh [--runtime podman|docker] [--tag IMAGE]`: direct-source HRD-only image plus tiny real-container CLI smoke; downloads the base image and R system packages, fails early if the runtime is unavailable
- `./build_hrd_conda.sh [--outdir NEW_DIR] [--conda EXE]`: direct-source Conda package, installed CLI smoke, indexed local channel and Nextflow environment YAML; requires conda-build/conda-index, no base install or upload
- `nextflow run ./conda_hrd/smoke.nf -with-conda --hrd_env /absolute/path/environment.yml -work-dir ephemeral_build_testdata/hrd-nextflow-work`: optional tiny real Nextflow/Conda integration smoke
- `./run_sequenza_redesign.sh ... --hrd`: opt-in post-CNV stage, requiring all 22 autosomes

See `src/hrd/README.md` for the schema and scientific limitations. Never infer
clinical HRD positivity from the unadjusted scar-score sum alone. The standalone
R package (including base-R tests/fixtures) lives entirely in `src/hrd/`; Python
CLI/installer/pipeline contract tests are under root `tests/`.

## Coding Style & Naming Conventions
Use clear, consistent naming:
- Directories/files: `kebab-case` for docs and assets, language-standard naming for code
- Test files: mirror source paths; use names like `test_<feature>.*` where applicable
- Keep functions/classes focused; avoid large multi-purpose modules

Follow formatter/linter defaults for the chosen language and commit formatting config with the first production code.

## Testing Guidelines
There is no test framework configured yet. Contributors should:
- Add tests with each feature or bug fix
- Prefer deterministic unit tests over manual-only validation
- Store test fixtures under `tests/fixtures/` when needed

If automated tests are not possible for a change, document manual verification steps in the PR.

## Operational Safety
Long-running bioinformatics tests and preprocessing can create very large intermediate files. Agents must monitor filesystem usage during these runs:
- Check available disk space with `df -h .` before starting large tests or pipelines.
- Periodically check growth of `ephemeral_build_testdata/`, especially pileup, seqz, BAM, reference, and container build outputs.
- Treat rapid disk growth or low free space as a stop condition. Stop the run before the filesystem fills, then report the active stage, current disk usage, and largest directories.
- Do not let cached or stale intermediates hide the real storage cost of a clean run. Verify wipe-cache paths only remove ephemeral build/test data, never `primary_testdata/`.
- Prefer smaller/canonical chromosome scopes for smoke and equality tests unless the task explicitly requires all contigs or full WGS scale.
- For cached artifacts with an expected hash, never auto-repair a hash mismatch. If the artifact is missing, the workflow may create or download it; if it exists and matches, reuse it; if it exists and does not match, fail hard and report the expected hash, actual hash, path, and a manual cleanup command. Do not overwrite or regenerate the mismatching artifact automatically.

## Commit & Pull Request Guidelines
Because this repository has no commit history yet, use Conventional Commits from the start:
- `feat: add initial parser`
- `fix: handle empty input`
- `docs: add setup notes`

PRs should include:
- A short summary of what changed and why
- Linked issue/task (if available)
- Test evidence (command output or clear manual test steps)
