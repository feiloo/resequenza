# HRD-only container smoke — 2026-10-16

Command: `./build_hrd_container.sh`, exit 0. A fresh build and a cached repeat
both passed using real remote, rootless Podman (client 5.8.2, server 4.9.3,
Linux/arm64). No host/chroot/PRoot substitute was used. The cached repeat's full
output is [build-and-smoke.log](build-and-smoke.log).

- Image: `localhost/scarhrdcore:latest`, ID
  `3369f5de31563bf6005556a2bd82f9ba45b8ff7b0c6364d8819fed0c15cce9c2`.
- Uncompressed size: 248,312,259 bytes; Debian trixie-slim, R 4.5.0,
  `scarHRDcore` 0.1.0. The recipe pins the multi-architecture base digest, not
  Debian package versions; this is not a bit-reproducible build claim.
- Direct source install, no archive step. Runtime inspection found UID/GID
  65532 and no gcc, g++, make, Python or samtools. Only `scarHRDcore` is installed
  beyond R's bundled packages; source staging and package tests are not present
  in the final filesystem.
- `--version` and `--help` passed. The real CLI scored 24 synthetic segments
  covering all 22 autosomes: LOH 2, TAI 2, LST 2, sum 6. It read a path containing
  spaces, wrote TSV output, retained the input hash and reported package identity.
  Smoke containers used no network, a read-only root filesystem, dropped
  capabilities and small writable temporary mounts.
- A deliberately unavailable Podman socket caused exit 125 at `podman info`,
  before any build or test; the requested test image did not exist afterward.
  See [preflight-failure.log](preflight-failure.log).
- The independent R source archive still builds; its file list excludes
  `Containerfile` and `.dockerignore`. This archive was not used by the image.

The fresh build emitted ambient-capability warnings from the remote runtime;
build and scoring still exited successfully without relaxing runtime flags.
The scorer `src/hrd/R/hrd.R` is unchanged (MD5
`365f400c17490f2b365f28478e55b53b`). Existing package/upstream equivalence evidence
remains in [the package report](../hrd-package-2026-10-06/README.md); that suite
was not rerun for this container-only change. Docker, other architectures,
full CNV/WES, the distro matrix and clinical HRD validation are not covered.
