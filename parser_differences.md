# Parser Differences: Python vs C (`acgt`)

This note compares the two mpileup parsers used by `sequenza-utils_redesign`:

- Python parser: `sequenza-utils_redesign/sequenza/pileup.py:1`
- C parser core: `sequenza-utils_redesign/sequenza/src/parsers.c:80`
- C Python wrapper: `sequenza-utils_redesign/sequenza/src/pileup.c:9`

## Key Logic Differences

1. Quality index tracking
- Python uses a single index (`n`) and increments it in generic fallback branches (`sequenza-utils_redesign/sequenza/pileup.py:53`).
- C uses separate pileup/quality indices (`n` and `q`) and increments `q` only for specific token classes (`sequenza-utils_redesign/sequenza/src/parsers.c:123`).

2. Handling of `*`, `N`, `n`
- C explicitly recognizes these tokens (`sequenza-utils_redesign/sequenza/src/parsers.c:165`) and resets `last_base`.
- Python treats them via generic fallback (`sequenza-utils_redesign/sequenza/pileup.py:53`) and does not explicitly reset `last_base`.
- This can affect `$` rollback behavior when `noend=1`.

3. Malformed indel handling (`+/-` without digits)
- C safely skips malformed indel markers (`sequenza-utils_redesign/sequenza/src/parsers.c:191`).
- Python can raise on `int(l_del_ins)` when empty (`sequenza-utils_redesign/sequenza/pileup.py:82`).

4. Bounds safety for quality string
- C guards quality access (`q < quality_len`) before reading (`sequenza-utils_redesign/sequenza/src/parsers.c:124`).
- Python reads `quality[n]` directly in multiple places (`sequenza-utils_redesign/sequenza/pileup.py:34`).

5. Reference argument validation
- C wrapper validates reference as single-byte character (`sequenza-utils_redesign/sequenza/src/pileup.c:56`).
- Python parser assumes valid reference and does not pre-validate (`sequenza-utils_redesign/sequenza/pileup.py:1`).

6. `depth` argument
- Ignored in both implementations (`sequenza-utils_redesign/sequenza/pileup.py:1`, `sequenza-utils_redesign/sequenza/src/parsers.c:84`).

## Practical Conclusion

For well-formed mpileup, outputs are usually aligned. For malformed or edge-case input, the C parser is generally more defensive and robust. Production path should prefer C parser with Python fallback.
