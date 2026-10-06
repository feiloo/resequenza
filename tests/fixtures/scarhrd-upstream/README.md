# Pinned upstream oracle, not runtime code

From `sztup/scarHRD` commit `c98f8bc42ed0810393a98677d415114360616725`.
MIT license retained in `LICENSE`. Original paths:

- `R/*.R`: selected scoring/preprocessing functions, including the buggy public
  wrapper for regression comparisons; only CRLF -> LF changed.
- `R/sysdata.rda`: original small reference object, unmodified.
- `examples/test2.txt`: original generic example, unmodified.

`SHA256SUMS` pins these retained files; `run_hrd_tests.sh` checks it before use.
Do not change these to make a new scorer pass. No test downloads, installation,
seqz fitting, or overwrite/regeneration of mismatching artifacts is permitted.

The example contains a reversed interval (data row 167) and a shared endpoint
(198/199). Tests assert strict rejection and separately create an explicitly
modified test-only derivative for valid-input parity. Production input is never
repaired this way. Details and original download hashes:
[UPSTREAM.md](../../../src/hrd/UPSTREAM.md).
