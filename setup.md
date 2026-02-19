# Setup

## Sequenza installation (from this repo)

This repository installs `sequenza` from the local source directory at `sequenza/`, using a workspace-local R library to avoid system write-permission issues.

### 1. Ensure R is available

```bash
Rscript --version
```

### 1.1 Install required system tools

`sequenza-utils` preprocessing needs `samtools` and `htslib-tools` (`tabix`/`bgzip`).

```bash
sudo dnf install -y samtools htslib-tools
```

### 2. Use a local R library path

```bash
export R_LIBS_USER=/root/sequenza1/.Rlib
mkdir -p "$R_LIBS_USER"
```

### 3. Install sequenza from local source

```bash
R CMD INSTALL --library="$R_LIBS_USER" /root/sequenza1/sequenza
```

### 4. Verify installation

```bash
export R_LIBS_USER=/root/sequenza1/.Rlib
Rscript -e "cat('sequenza_load=', requireNamespace('sequenza', quietly=TRUE), '\n'); cat('version=', as.character(utils::packageVersion('sequenza')), '\n')"
```

Expected output includes:

- `sequenza_load= TRUE`
- `version= 4.0.0`

### Notes

- If R tries to install into `/usr/lib64/R/library` and fails, re-run with `--library="$R_LIBS_USER"` as shown above.
- For repeated use in this shell, keep `R_LIBS_USER=/root/sequenza1/.Rlib` exported before running Sequenza-related commands.

### Preprocessing timing note

Observed runtime:

```bash
time python3 -m sequenza.commands gc_wiggle \
  -w 50 \
  --fasta reference/Homo_sapiens_assembly38.fasta \
  -o out_wes/seqz/Homo_sapiens_assembly38.fasta.gc50.wig.gz
```

This command takes about **2 minutes** on the current demo setup.
