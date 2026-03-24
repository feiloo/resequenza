# Config Issues

## Preprocessing Default Mismatch: Kernel vs CLI

There are two conflicting layers of defaults in the `sequenza-utils` preprocessing path:

1. Kernel/API defaults
2. CLI defaults

These are not the same.

### Kernel/API defaults

The low-level `do_seqz(...)` / `sequenza_core` API defaults are:

- `depth_sum = 20`
- `qlimit = 53`
- `hom_t = 0.85`
- `het_t = 0.35`
- `het_f = -0.1`

Relevant locations:

- `sequenza-utils/sequenza/seqz.py:102`
- `sequenza-utils_redesign/sequenza/seqz.py:84`
- `sequenza-utils_redesign/sequenza_core/include/sequenza_core/core.hpp:76`
- `sequenza_redesign/R/sequenza_core_bindings.R:12`

### CLI defaults

The historical CLI defaults are:

- `depth_sum = 20`
- `qlimit = 20` with `qformat = "sanger"`, which becomes effective `53`
- `hom = 0.9`
- `het = 0.25`
- `het_f = -0.2`

Relevant locations:

- `sequenza-utils/sequenza/programs/bam2seqz.py:100`
- `sequenza-utils/sequenza/programs/bam2seqz.py:103`
- `sequenza-utils/sequenza/programs/bam2seqz.py:106`
- `sequenza-utils_redesign/sequenza/main.py:118`
- `sequenza-utils_redesign/sequenza/main.py:128`
- `sequenza-utils_redesign/sequenza/main.py:131`
- `sequenza-utils_redesign/sequenza/main.py:134`
- `sequenza-utils_redesign/sequenza/mpile2seqz_binning.py:379`

### Why this matters

The original `sequenza-utils` command-line workflow already had this mismatch internally, but the CLI layer hid it by explicitly passing its own values into preprocessing.

After the redesign runner switched from the Python CLI entrypoint to the direct R/C++ binding:

- `run_sequenza_redesign.sh` now calls `sequenza:::sequenza_core_run_mpile2seqz_binning(...)`
- if it does not pass `hom_t`, `het_t`, and `het_f` explicitly, the kernel/API defaults are used

This changes behavior relative to the historical CLI path even when the underlying preprocessing implementation is otherwise identical.

### Practical implication

If parity with the old CLI workflow is required, direct callers of `sequenza_core` should pass the old CLI-equivalent values explicitly:

- `depth_sum = 20`
- `qlimit = 53`
- `hom_t = 0.9`
- `het_t = 0.25`
- `het_f = -0.2`
