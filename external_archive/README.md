# External Archive Staging

Everything below this directory, except this README, is ignored by Git.

`legacy-wes-parity-2026-07-03/` contains the large payload associated with the
Git-tracked metadata in
`verification/legacy-wes-parity-2026-07-03/`. The staged primary inputs are
hard links to `primary_testdata/`, so staging does not consume another 24 GB on
this filesystem. Treat both paths as immutable. Copying the staging directory
to another filesystem produces independent files.

Before and after copying the archive, verify it with:

```bash
bash verification/legacy-wes-parity-2026-07-03/verify-external-archive.sh \
  external_archive/legacy-wes-parity-2026-07-03
```

For example, copy it to mounted external storage with:

```bash
rsync -a --info=progress2 \
  external_archive/legacy-wes-parity-2026-07-03/ \
  /path/to/external-storage/legacy-wes-parity-2026-07-03/
```

Do not delete `primary_testdata/` until the external copy has passed manifest
verification.
