# Command Reference Summary

## Entry Point

```bash
sequenza-utils <subcommand> [options]
# or
python3 -m sequenza.commands <subcommand> [options]
```

Top-level subcommands:

- `gc_wiggle`
- `bam2seqz`
- `pileup2acgt`
- `seqz_binning`
- `seqz_merge`
- `snp2seqz`

## Recommended Processing Order

For BAM-based preprocessing:

1. `gc_wiggle`
2. `bam2seqz`
3. `seqz_binning`

For VCF-based preprocessing:

1. `gc_wiggle`
2. `snp2seqz`
3. optional `seqz_binning`

## Command Deep Dives

See the `commands/` folder for full behavior, argument semantics, and examples:

- `commands/gc_wiggle.md`
- `commands/bam2seqz.md`
- `commands/pileup2acgt.md`
- `commands/seqz_binning.md`
- `commands/seqz_merge.md`
- `commands/snp2seqz.md`
