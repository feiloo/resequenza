# `snp2seqz`

## Purpose

Convert VCF variant/depth information into `seqz` format by combining VCF FORMAT fields with GC wiggle annotation.

## Usage

```bash
sequenza-utils snp2seqz [-o OUTPUT] -v VCF -gc GC [--vcf-depth TAGS] \
                        [--vcf-samples {n/t,t/n}] [--vcf-alleles TAGS] \
                        [--preset {caveman,mutect,mpileup,strelka2_som}] \
                        [--hom HOM] [--het HET] [--het_f HET_F] [-N N] \
                        [-T TABIX]
```

Required:

- `-v/--vcf`: VCF input path
- `-gc`: GC wiggle file

Optional key parameters:

- `--vcf-depth`: depth tags (default `DP:DP` for normal:tumor)
- `--vcf-alleles`: allele-depth tags (default `AD:AD`)
- `--vcf-samples`: sample order in VCF columns (`n/t` default)
- `--preset`: parser preset (`caveman`, `mutect`, `mpileup`, `strelka2_som`)
- `-N`: depth sum filter threshold

## Behavior Details

1. Parse VCF header and locate FORMAT/sample columns.
2. Extract normal and tumor depth/allele fields.
3. Join VCF loci with GC wiggle by coordinate.
4. Compute seqz-compatible allele metrics.
5. Write seqz and create tabix index for `.gz` output.

## Preset Notes

- `caveman` and `strelka2_som` use custom FORMAT interpretation.
- `mutect` and `mpileup` currently route through standard tag parsing, so verify tags are compatible with your VCF.

## Example

```bash
sequenza-utils snp2seqz \
  --vcf sample_calls.vcf.gz \
  -gc ref.gc50.wig.gz \
  --preset strelka2_som \
  --output sample_from_vcf.seqz.gz
```

## Validation Tip

If output is unexpectedly empty, confirm:

- sample order (`n/t` vs `t/n`)
- tag names (`DP`, `AD`, caller-specific alternatives)
- depth threshold `-N`
