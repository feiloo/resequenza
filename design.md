# Design

## Cytobands and Reference Genome Policy

`sequenza_redesign` should package a minimal internal cytoband dataset and rely
on an external reference FASTA.

### Cytobands

The intended workflow for cytobands is:

1. Manually download the upstream cytoband source data
2. Filter and reduce it with a small script to only the information actually
   needed by `sequenza_redesign`
3. Package that reduced data efficiently inside `sequenza_redesign`

This is the right tradeoff here because:

- cytobands are small enough to ship inside the package
- the segmentation layer only needs a minimal subset of the data
- packaging them internally avoids a runtime dependency on remote resources
- it keeps installs and runs more robust and reproducible
- it minimizes package and system dependencies
- it is simple and fast enough for the actual use case

In practice, `sequenza_redesign` only needs the small amount of cytoband
information required to derive chromosome arms for segmentation.

### Reference Genome

`sequenza_redesign` should be pinned to a specific reference genome family.

Current intended pinned build:

- `GRCh38` / `hg38`

The policy should allow multiple patches within that build family, but not mix
different genome-build families implicitly.

That means:

- cytoband data packaged in `sequenza_redesign` should correspond to
  `GRCh38` / `hg38`
- the user-supplied preprocessing FASTA should also be a `GRCh38` / `hg38`
  reference

### Why The FASTA Is External

The reference genome itself is too large to package inside `sequenza_redesign`.

So the reference FASTA must:

- be downloaded externally
- be managed outside the package
- be provided explicitly through CLI arguments / workflow arguments

This keeps the package small and practical while still allowing the native
preprocessing layer to compute GC windows from the real reference sequence.

### Summary

Design choice:

- package minimal cytobands internally
- keep the full reference FASTA external

Rationale:

- robust
- low dependency surface
- simple
- efficient enough
- good packaging behavior
