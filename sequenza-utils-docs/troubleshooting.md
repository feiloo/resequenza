# Troubleshooting

## Missing `samtools` or `tabix`

Symptoms:

- exceptions like "Please install samtools" or "Please install tabix"

Fix:

```bash
sudo dnf install -y samtools htslib-tools
# or on Debian/Ubuntu
# sudo apt-get install -y samtools tabix
```

## `bam2seqz` says FASTA is required

Cause:

- BAM mode requires `-F/--fasta`.

Fix:

- pass the exact reference FASTA used for alignment.

## Subparser conflict errors (`conflicting subparser`)

Cause:

- duplicate parser registration can happen in some environments.

Status in this repo:

- patched with idempotent `add_parser()` behavior in each `sequenza/programs/*.py` module.

## Python 3.13 `distutils` import error

Symptom:

- `ModuleNotFoundError: No module named 'distutils'`

Status in this repo:

- patched by replacing `distutils.spawn.find_executable` with `shutil.which` in `sequenza/samtools.py`.

## Empty or sparse seqz output

Potential causes:

- depth threshold `-N` too strict
- base quality threshold `-q` too strict
- sample/VCF tag mapping mismatch in `snp2seqz`

Checks:

- lower `-N` and/or `-q`
- verify `--vcf-samples`, `--vcf-depth`, and `--vcf-alleles`

## Invalid chromosome list in parallel mode

Symptoms:

- low/no output for some chromosomes

Fix:

- ensure `-C` values match BAM/reference naming (`chr1` vs `1` style).

## Output `.gz` without `.tbi`

Cause:

- indexing failed or `tabix` missing.

Fix:

```bash
tabix -f -s 1 -b 2 -e 2 -S 1 sample.seqz.gz
```
