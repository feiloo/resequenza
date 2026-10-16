# Container Environments

For the separate, small **HRD-only** image, use `./build_hrd_container.sh` from
the repository root; see [its build/run instructions](../src/hrd/README.md#small-standalone-container).
That direct-source image passed a real Podman/arm64 scoring smoke on 2026-10-16.
It does not use or validate the full resequenza distro environments below.

## Recorded status (2026-10-06)

Container/distro work is paused while local correctness validation proceeds.
The last actual Podman smoke run built Fedora 42 and Fedora 43 and passed their
tool/dependency smoke checks. openSUSE Leap 15.6 then failed during repository
metadata setup (repository type could not be determined; build exit 4).
Leap 16.0 and Ubuntu 24.04 were not reached in that run.

The retained log is
`ephemeral_build_testdata/container-smoke.I1OKsA/smoke.log` (scratch storage).
These are image/tool results, not completed resequenza WES correctness tests.
Earlier PRoot/chroot/host execution must not be called container-runtime
validation. No current full non-WGS distro matrix pass is claimed.

Remaining work: fix and verify the Leap repository setup, complete runtime
smokes, and then run reviewed correctness gates in each real OCI environment.
Do not resume those tasks as part of local WES validation.

This directory contains distro-specific containerfiles for building a system environment suitable for the `sequenza1` workspace.

Available targets:
- `Containerfile.fedora-42`
- `Containerfile.fedora-43`
- `Containerfile.opensuse-leap-15.6`
- `Containerfile.opensuse-leap-16.0`
- `Containerfile.ubuntu-24.04`

Installed system-level tools/deps include:
- `bwa`
- `samtools`
- HTSlib runtime and development headers
- `tabix` / `bgzip`
- `python3`
- `Rscript`
- `cmake`
- `gcc`, `g++`, `make`
- common native headers/libs needed by the repo scripts

## Build

From the repository root:

```bash
podman build -f container_envs/Containerfile.ubuntu-24.04 -t sequenza1:ubuntu-24.04 .
podman build -f container_envs/Containerfile.fedora-42 -t sequenza1:fedora-42 .
```

Or with Docker:

```bash
docker build -f container_envs/Containerfile.ubuntu-24.04 -t sequenza1:ubuntu-24.04 .
```

## Smoke Check

Use the helper script to build and verify one or all images:

```bash
bash container_envs/build_and_smoke_check.sh
bash container_envs/build_and_smoke_check.sh --target ubuntu-24.04
bash container_envs/build_and_smoke_check.sh --runtime docker --target fedora-43
```

The smoke check verifies that these commands are present inside the image:
- `bwa`
- `samtools`
- `tabix`
- `bgzip`
- `python3`
- `Rscript`
- `cmake`
- `gcc`
- `g++`

All container helpers perform a mandatory `podman info` or `docker info` preflight. A
runtime failure stops the command before any image build or test; there is no
fallback to PRoot, chroot, or host execution.

## Full Non-WGS Container CI

Run the repository's complete CI workflow except WGS in one or all distro
images with:

```bash
bash container_envs/run_non_wgs_ci.sh
bash container_envs/run_non_wgs_ci.sh --target ubuntu-24.04
bash container_envs/run_non_wgs_ci.sh --runtime docker --target fedora-43
```

The runner first builds and smoke-checks every selected image. Only after all
images pass those gates does it run `ci.sh --skip-downloads --skip-wgs` inside
each image. It mounts `primary_testdata/` read-only, copies the current source
tree into a disposable container workspace while excluding host test caches,
and never mounts host `ephemeral_build_testdata/` into the test workspace.

Useful options:

```bash
bash container_envs/run_non_wgs_ci.sh --threads 4 --min-free-gb 150
bash container_envs/run_non_wgs_ci.sh --reuse-images
bash container_envs/run_non_wgs_ci.sh --skip-package-check
```

This is a large WES workflow. The runner checks host free space before each
build and container test, while the in-container CI performs its own disk
checks during the run. Container workspaces are disposable; command output is
the retained test evidence.

## Equality Test In Fedora 42

Use the helper below to run `test_redesign_equal.sh` inside the Fedora 42 image
against a clean in-container git clone of the repository:

```bash
bash container_envs/run_test_redesign_equal_fedora_42.sh
bash container_envs/run_test_redesign_equal_fedora_42.sh -- --wipe-cache
```

Behavior:
- mounts the repository read-only at `/src`
- mounts `primary_testdata/` read-only at `/primary_testdata_ro`
- clones `/src` to `/work/repo` inside the container
- overlays the host working-tree versions of the equality harness scripts into that clone:
  - `test_redesign_equal.sh`
  - `run_sequenza_redesign.sh`
  - `run_sequenza_cnv.sh`
  - `compose_sequenza_redesign_cran_bundle.sh`
- reads the currently working host package versions for:
  - `pbapply`
  - old-baseline `squash`
  - old-baseline `readr`
- installs those package versions fresh from CRAN into the clone-local
  `ephemeral_build_testdata/r_libs/...` before running the equality harness
- passes the mounted BAM/reference paths and the fixture's explicit
  `--sex female` model to `test_redesign_equal.sh`
- does not mount host `ephemeral_build_testdata/`

## Notes

- The openSUSE Leap containerfiles enable extra repositories so R and related tooling are available.
- These images install system dependencies only. They do not build the full project automatically.
