# HRD container command dispatch — 2026-10-21

Removed the fixed `hrd-score` entrypoint. The image now defaults to
`CMD ["hrd-score", "--help"]`; callers can replace it with `hrd-score ...`,
`/bin/bash ...`, or another command without an `--entrypoint` override.

`./build_hrd_container.sh` exited 0 with actual remote Podman on Linux/arm64.
The build reused existing Debian/R/package filesystem layers; only image
command metadata changed. [Build and smoke log](build-and-smoke.log).

- Direct `hrd-score --version` and `hrd-score --help` passed.
- Running without a command still displayed help and exited 0.
- `/bin/bash -uec 'exec Rscript --vanilla -'` launched the scoring smoke without
  an entrypoint override. Generic and ASCAT inputs both scored LOH/TAI/LST
  2/2/2, sum 6, for 24 segments covering all 22 autosomes.
- Smoke containers retained the non-root user, no network, read-only root
  filesystem, dropped capabilities and small writable temporary mounts.

Image `localhost/scarhrdcore:latest`:
`8ad16503ac20c77b34412320c1f54ac53f50f5c1743e9a0ad498bfbb6232d4fc`,
248,318,219 bytes. Package remains 0.2.0; scorer MD5 remains
`e8ca2468bce1f1ea6ea83b64f1c884b3`.

`bash -n build_hrd_container.sh` and `git diff --check` passed. No scoring
source or dependencies changed, so the scientific/package suite was not rerun.
This is a command-dispatch/scoring smoke, not an end-to-end Nextflow or Docker
test. No WES/WGS run or large test artifacts were created.
