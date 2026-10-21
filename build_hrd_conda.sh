#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
conda_cmd="${CONDA_EXE:-conda}"
outdir=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --outdir|--conda)
      [[ $# -ge 2 && -n "$2" && "$2" != --* ]] || { echo "Error: $1 requires a value" >&2; exit 1; }
      if [[ "$1" == --outdir ]]; then outdir="$2"; else conda_cmd="$2"; fi
      shift 2 ;;
    -h|--help)
      echo "Usage: build_hrd_conda.sh [--outdir NEW_DIR] [--conda EXE]"
      echo "Build/test r-scarhrdcore, index a local channel, and write environment.yml."
      echo "Needs conda with conda-build/conda-index, Python 3, Bash and sha256sum."
      echo "Default: a fresh ephemeral_build_testdata/hrd-conda.XXXXXX directory."
      echo "No uploads or base-environment installs. Existing output directories are refused."
      exit 0 ;;
    *) echo "Error: unknown argument: $1" >&2; exit 1 ;;
  esac
done
if [[ -n "$outdir" && ( -e "$outdir" || -L "$outdir" ) ]]; then
  echo "Error: refusing existing output path: $outdir; choose a fresh --outdir" >&2
  exit 1
fi
for cmd in "$conda_cmd" python3 sha256sum; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "Error: required command not found: $cmd" >&2; exit 1; }
done
"$conda_cmd" build --help >/dev/null
"$conda_cmd" index --help >/dev/null
df -h "$script_dir"
mkdir -p "$script_dir/ephemeral_build_testdata"
if [[ -z "$outdir" ]]; then
  outdir="$(mktemp -d "$script_dir/ephemeral_build_testdata/hrd-conda.XXXXXX")"
else
  mkdir -p -- "$(dirname -- "$outdir")"
  mkdir -- "$outdir"
fi
outdir="$(cd "$outdir" && pwd -P)"
build_dir="$(mktemp -d "$script_dir/ephemeral_build_testdata/hrd-conda-build.XXXXXX")"
echo "Build scratch (retained): $build_dir"
"$conda_cmd" build "$script_dir/conda_hrd" --no-anaconda-upload \
  --override-channels -c conda-forge --package-format 2 \
  --croot "$build_dir" --output-folder "$outdir/channel"
"$conda_cmd" index "$outdir/channel"
python3 - "$outdir" <<'PY'
import json
import pathlib
import sys

out = pathlib.Path(sys.argv[1])
channel = out / "channel"
index = json.loads((channel / "noarch/repodata.json").read_text())
packages = [(name, meta) for name, meta in index["packages.conda"].items()
            if meta["name"] == "r-scarhrdcore"]
if len(packages) != 1:
    raise SystemExit("Error: expected exactly one r-scarhrdcore artifact")
name, meta = packages[0]
spec = "{name}={version}={build}".format(**meta)
with (out / "environment.yml").open("x") as handle:
    handle.write("channels:\n  - " + json.dumps(channel.as_uri()) +
                 "\n  - conda-forge\n  - nodefaults\ndependencies:\n  - " + spec + "\n")
print("Package:", channel / "noarch" / name)
print("Channel:", channel.as_uri())
print("Nextflow environment:", out / "environment.yml")
PY
(
  cd "$outdir/channel/noarch"
  sha256sum r-scarhrdcore-*.conda > SHA256SUMS
)
echo "[OK] Built and smoke-tested; install with:"
printf '  %q env create --prefix /path/to/new-hrd-env --file %q\n' "$conda_cmd" "$outdir/environment.yml"
