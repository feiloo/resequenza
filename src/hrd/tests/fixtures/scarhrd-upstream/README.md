# Pinned upstream oracle, not runtime code

From `sztup/scarHRD` commit `c98f8bc42ed0810393a98677d415114360616725`.
MIT license retained in `LICENSE`. Original paths:

- `R/*.R`: selected scoring/preprocessing functions, including the buggy public
  wrapper for regression comparisons; only CRLF -> LF changed.
- `R/sysdata.rda`: original small reference object, unmodified.
- `examples/test2.txt`: original generic example, unmodified.

`SHA256SUMS` pins these retained files; the repository's `run_hrd_tests.sh`
checks it before use. `MD5SUMS` also pins them for the package's base-R tests
without a system hashing-tool dependency. These fixtures ship in the source
archive, not a default runtime install. Do not change them to make a new scorer
pass. No oracle downloads, seqz fitting, or overwrite/regeneration of
mismatching artifacts is permitted.

The example contains a reversed interval (data row 167) and a shared endpoint
(198/199). Tests assert strict rejection and separately create an explicitly
modified test-only derivative for valid-input parity. Production input is never
repaired this way. Details and original download hashes:
[UPSTREAM.md](../../../inst/UPSTREAM.md) in the source package, also installed
as `UPSTREAM.md` alongside the complete upstream license.
