#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
work_dir="$(mktemp -d)"
trap 'rm -rf "$work_dir"' EXIT

fail() {
  echo "FAIL: $*" >&2
  exit 1
}

assert_file() {
  [[ -s "$1" ]] || fail "expected nonempty file: $1"
}

assert_absent() {
  [[ ! -e "$1" ]] || fail "expected path to be absent: $1"
}

assert_contains() {
  local path="$1"
  local expected="$2"
  grep -Fq -- "$expected" "$path" ||
    fail "expected '$expected' in $path"
}

tools_dir="${work_dir}/tools"
mkdir -p "$tools_dir"
fake_log="${work_dir}/calls.log"
: > "$fake_log"
export FAKE_PILEUP_LOG="$fake_log"

cat > "${tools_dir}/samtools" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
case "$1" in
  view)
    printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\n'
    ;;
  mpileup)
    chrom=""
    while [[ $# -gt 0 ]]; do
      if [[ "$1" == "-r" ]]; then
        chrom="$2"
        shift 2
      else
        shift
      fi
    done
    printf 'mpileup:%s\n' "$chrom" >> "$FAKE_PILEUP_LOG"
    printf '%s\t1\tA\t1\t.\tI\n' "$chrom"
    ;;
  *)
    echo "unexpected fake samtools command: $*" >&2
    exit 2
    ;;
esac
SH

cat > "${tools_dir}/bgzip" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
cat
SH

cat > "${tools_dir}/tabix" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
if [[ "${FAKE_TABIX_FAIL:-0}" == "1" ]]; then
  echo "injected tabix failure" >&2
  exit 9
fi
for arg in "$@"; do
  target="$arg"
done
printf 'index\n' > "${target}.tbi"
SH
chmod +x "${tools_dir}/samtools" "${tools_dir}/bgzip" "${tools_dir}/tabix"

bam="${work_dir}/sample.bam"
reference="${work_dir}/reference.fa"
output="${work_dir}/sample.pileup.gz"
printf 'bam-v1\n' > "$bam"
printf 'index-v1\n' > "${bam}.bai"
printf '>chr1\nAAAA\n' > "$reference"
printf 'chr1\t4\t6\t4\t5\n' > "${reference}.fai"

compute_args=(
  --bam "$bam"
  --reference "$reference"
  --output "$output"
  --threads 1
  --chromosome chr1
  --samtools "${tools_dir}/samtools"
  --bgzip "${tools_dir}/bgzip"
  --tabix "${tools_dir}/tabix"
  --min-free-gb 0
  --no-memory-limit
)

bash "${script_dir}/compute_pileup.sh" "${compute_args[@]}" \
  > "${work_dir}/build.log" 2>&1
assert_file "$output"
assert_file "${output}.tbi"
assert_file "${output}.cache-key"
assert_file "${output}.sha256"
[[ "$(wc -l < "$fake_log")" -eq 1 ]] || fail "expected one pileup build"

bash "${script_dir}/compute_pileup.sh" "${compute_args[@]}" \
  > "${work_dir}/reuse.log" 2>&1
assert_contains "${work_dir}/reuse.log" \
  "Reusing validated manifest-backed pileup"
[[ "$(wc -l < "$fake_log")" -eq 1 ]] || fail "cache reuse reran mpileup"

bash "${script_dir}/compute_pileup.sh" "${compute_args[@]}" --force \
  > "${work_dir}/force.log" 2>&1
[[ "$(wc -l < "$fake_log")" -eq 2 ]] || fail "--force did not rebuild valid cache"

printf 'corruption\n' >> "$output"
corrupt_hash="$(sha256sum "$output" | awk '{print $1}')"
if bash "${script_dir}/compute_pileup.sh" "${compute_args[@]}" \
    > "${work_dir}/corrupt.log" 2>&1; then
  fail "corrupted output was reused"
fi
assert_contains "${work_dir}/corrupt.log" "expected sha256:"
assert_contains "${work_dir}/corrupt.log" "actual sha256:"
assert_contains "${work_dir}/corrupt.log" "Remove it explicitly before rebuilding"
[[ "$(sha256sum "$output" | awk '{print $1}')" == "$corrupt_hash" ]] ||
  fail "corrupted cache was modified automatically"

if bash "${script_dir}/compute_pileup.sh" "${compute_args[@]}" --force \
    > "${work_dir}/corrupt-force.log" 2>&1; then
  fail "--force overwrote a corrupted cache"
fi
assert_contains "${work_dir}/corrupt-force.log" \
  "Remove it explicitly before rebuilding"
[[ "$(sha256sum "$output" | awk '{print $1}')" == "$corrupt_hash" ]] ||
  fail "--force modified a corrupted cache"

rm -f -- "$output" "${output}.tbi" "${output}.csi" \
  "${output}.cache-key" "${output}.sha256"
bash "${script_dir}/compute_pileup.sh" "${compute_args[@]}" \
  > "${work_dir}/rebuild.log" 2>&1
before_stale_hash="$(sha256sum "$output" | awk '{print $1}')"
printf 'changed\n' >> "$bam"
if bash "${script_dir}/compute_pileup.sh" "${compute_args[@]}" \
    > "${work_dir}/stale.log" 2>&1; then
  fail "stale input-bound cache was reused"
fi
assert_contains "${work_dir}/stale.log" \
  "Cached pileup key does not match current inputs"
assert_contains "${work_dir}/stale.log" "expected sha256:"
assert_contains "${work_dir}/stale.log" "actual sha256:"
[[ "$(sha256sum "$output" | awk '{print $1}')" == "$before_stale_hash" ]] ||
  fail "stale cache was overwritten automatically"

failed_output="${work_dir}/failed.pileup.gz"
failed_args=("${compute_args[@]}")
failed_args[5]="$failed_output"
if FAKE_TABIX_FAIL=1 bash "${script_dir}/compute_pileup.sh" \
    "${failed_args[@]}" > "${work_dir}/failed.log" 2>&1; then
  fail "injected tabix failure unexpectedly succeeded"
fi
assert_absent "$failed_output"
assert_absent "${failed_output}.tbi"
assert_absent "${failed_output}.cache-key"
assert_absent "${failed_output}.sha256"

echo "PASS: compute_pileup manifest-backed cache contract"
