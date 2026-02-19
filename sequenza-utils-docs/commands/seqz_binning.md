# `seqz_binning`

## Purpose

Reduce `seqz` size and downstream memory/compute load by aggregating loci into windows.

## Usage

```bash
sequenza-utils seqz_binning -s SEQZ [-w WINDOW] [-o OUT] [-T TABIX]
```

Required:

- `-s/--seqz`: input seqz file

Optional:

- `-w/--window`: binning window (default `50`)
- `-o`: output path (`-` for STDOUT)
- `-T/--tabix`: tabix executable path

## Behavior Details

- Keeps seqz header line.
- Aggregates nearby loci into synthetic homozygous summary rows.
- Preserves informative heterozygous/mutation-carrying rows in buffered output blocks.
- Replaces GC values in buffered retained rows with the average GC of the current bin.

## Output Semantics

- If output ends with `.gz`, command writes compressed output and calls tabix indexing.
- Result is usually named `*.small.seqz.gz` in pipelines.

## Example

```bash
sequenza-utils seqz_binning \
  --seqz out_wes/seqz/tumor_vs_normal.seqz.gz \
  -w 50 \
  -o out_wes/seqz/tumor_vs_normal.small.seqz.gz
```

## Practical Guidance

- Use bin size `50` for standard WES workflows.
- Larger windows reduce file size more aggressively but can smooth away detail.
