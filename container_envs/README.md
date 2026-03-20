# Container Environments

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

## Notes

- The openSUSE Leap containerfiles enable extra repositories so R and related tooling are available.
- These images install system dependencies only. They do not build the full project automatically.
