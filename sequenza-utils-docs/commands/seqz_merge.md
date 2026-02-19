# `seqz_merge`

## Purpose

Merge two coordinate-sorted seqz files into one stream.

## Usage

```bash
sequenza-utils seqz_merge [-o OUTPUT] -1 S1 -2 S2 [-T TABIX]
```

Required:

- `-1/--seqz1`: first seqz input
- `-2/--seqz2`: second seqz input

Optional:

- `-o/--output`: output path (`-` for STDOUT)
- `-T/--tabix`: tabix executable path

## Behavior Details

- Inputs are merged by coordinate order.
- If both files contain the same position, data from `seqz1` is preferred.
- Works best when both files share comparable chromosome ordering.

## Output

- Writes merged seqz.
- If output ends with `.gz`, tabix index is generated.

## Example

```bash
sequenza-utils seqz_merge \
  --seqz1 sample_somatic.seqz.gz \
  --seqz2 sample_snps.seqz.gz \
  --output sample_merged.seqz.gz
```

## Notes

- For non-overlapping files (e.g., separate chromosomes), simple concatenation + header deduplication can be faster.
- For overlapping evidence sources, `seqz_merge` is safer than manual concatenation.
