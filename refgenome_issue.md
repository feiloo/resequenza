# Reference Genome Status

Last reviewed: 2026-10-06. The previously documented hg19/hg38 production-default
mismatch is resolved.

## Current supported contract

- `run_sequenza_redesign.sh` defaults to hg38, accepts `--assembly`, and rejects
  other assemblies for the validated production workflow.
- `sequenza.extract()` defaults to hg38; the runner passes assembly explicitly
  through extraction and segmentation.
- The package ships minimized hg38 cytobands in
  `R/hg38-cytobands-minimal.R`. Both package-building paths verify the pinned
  UCSC source checksum and deterministically reproduce that artifact.
- Native preprocessing uses the caller's external reference FASTA and existing
  FAI. Before partition commit, it checks matched normal/tumor reference bases
  against one another and against FASTA.
- Production runs select `reference_profile="grch38"`; selected canonical
  contig lengths must agree with the supported GRCh38 profile.
- Reference/FAI identities, assembly/profile, and pileup/index identities are
  recorded in cache/run provenance.
- FASTA reads use thread-isolated HTSlib faidx handles, not parallel
  `samtools faidx` subprocesses. Creating the initial reference index is an
  upstream prerequisite, not the replaced per-worker sequence-read operation.

## What these checks do and do not prove

Matching contig lengths and covered reference bases reject common wrong-build
and cross-input mistakes. They do not establish whole-FASTA byte identity,
validate every uncovered base, or prove that the samples are correctly paired.
Pinned input SHA-256 checks and sample provenance remain necessary.

GRCh38 patch releases sharing the canonical primary lengths can be accepted;
unsupported builds are not implicitly supported by the low-level
`reference_profile="none"` setting used in tiny synthetic tests.

## Current evidence and remaining validation

- Completed 2026-10-06: verified the pinned WES BAM/index and FASTA/FAI hashes
  plus cached pileup/index hashes, then exercised the current reference checks
  in a fresh canonical WES preprocessing run. An independent FASTA/pileup
  oracle reconstructed 238 sampled bins. See the
  [WES evidence](verification/wes-correctness-2026-10-06/README.md).
- Follow-up upstream validation passed on real WES-derived subsets: 96 selected
  windows per sample matched pileups read directly from the pinned original
  BAMs; parallel and one-pass subset pileups also matched exactly. See the
  [bounded upstream evidence](verification/release-wes-2026-10-06/README.md).
  This is not a full original-BAM pileup recomputation.
- Retain negative tests for missing contigs, incompatible GRCh38 lengths, and
  pileup/FASTA mismatches before output commit.
- Keep reference provenance inspectable in reviewed WES evidence.
- Supporting another assembly would require its own reference/cytoband policy
  and tests. The older suggestion to validate hg19 as an already-supported
  production mode is no longer applicable.

See [bug_audit.md](bug_audit.md#pre-002-cross-input-and-fasta-reference-consistency-is-not-enforced)
and [design.md](design.md) for the contract and provenance policy.
