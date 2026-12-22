#!/usr/bin/env bash
# Offline tests for oxo-flow-ampliseq (no network, no oxo-flow binary).
# Usage: bash test/offline_test.sh
set -euo pipefail
cd "$(dirname "$0")/.."

TMP=$(mktemp -d "${TMPDIR:-/tmp}/oxo-ampliseq-offline.XXXXXX")
trap 'rm -rf "$TMP"' EXIT
BIN="$TMP/bin"
mkdir -p "$BIN"

fail() { echo "FAIL: $*" >&2; exit 1; }

# ------------------------------------------------------------------
# Stub Rscript: writes the per-chunk tables expected by the helper.
# STUB_FAIL_STAGE=assign|add_species + STUB_FAIL_CHUNK=<n> injects failure.
# ------------------------------------------------------------------
cat > "$BIN/Rscript" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
[ "$#" -ge 1 ] || exit 2
script=$1; shift
if [ -n "${STUB_LOG:-}" ]; then
    printf 'Rscript %s %s\n' "$(basename "$script")" "${1:-}" >> "$STUB_LOG"
fi
case "$(basename "$script")" in
  dada2_assign_taxonomy.R)
    [ "$#" -eq 9 ] || { echo "stub assign: expected 9 args, got $#" >&2; exit 2; }
    fasta=$1; db=$2; suffix=$3; taxlevels=$4; seed=$5; threads=$6; min_boot=$7; try_rc=$8; outdir=$9
    base=$(basename "$fasta" .fasta)
    cid=${base##*_}
    if [ "${STUB_FAIL_STAGE:-}" = "assign" ] && [ "${STUB_FAIL_CHUNK:-}" = "$cid" ]; then
        printf 'ASV_ID\tDomain\n' > "$outdir/${base}${suffix}.tsv"
        exit 1
    fi
    out="$outdir/${base}${suffix}.tsv"
    printf 'ASV_ID\tDomain\tSpecies\tconfidence\tsequence\n' > "$out"
    awk '/^>/{id=substr($0,2); printf "%s\tBacteria\tSpecies %s\t99\tSEQ\n", id, id}' "$fasta" >> "$out"
    printf 'stub-rds\n' > "$outdir/${base}${suffix}.rds"
    ;;
  dada2_add_species.R)
    [ "$#" -eq 7 ] || { echo "stub add_species: expected 7 args, got $#" >&2; exit 2; }
    rds=$1; db=$2; taxlevels=$3; seed=$4; allow_multiple=$5; try_rc=$6; outdir=$7
    base=$(basename "$rds" .rds)
    cid=${base%%.*}; cid=${cid##*_}
    if [ "${STUB_FAIL_STAGE:-}" = "add_species" ] && [ "${STUB_FAIL_CHUNK:-}" = "$cid" ]; then
        exit 1
    fi
    fasta="$outdir/${base%%.*}.fasta"
    out="$outdir/${base}.species.tsv"
    printf 'ASV_ID\tDomain\tSpecies\tconfidence\n' > "$out"
    awk '/^>/{id=substr($0,2); printf "%s\tBacteria\tSpecies %s\t99\n", id, id}' "$fasta" >> "$out"
    ;;
  *)
    echo "stub Rscript: unexpected script $script" >&2
    exit 2
    ;;
esac
STUB

# ------------------------------------------------------------------
# Stub curl: behavior via STUB_CURL_MODE, payload via STUB_CURL_PAYLOAD.
# ------------------------------------------------------------------
cat > "$BIN/curl" <<'STUB'
#!/usr/bin/env bash
set -euo pipefail
if [ -n "${STUB_LOG:-}" ]; then
    printf 'curl %s\n' "$*" >> "$STUB_LOG"
fi
out=""
resume=0
args=("$@")
for ((i=0; i<${#args[@]}; i++)); do
    a=${args[$i]}
    if [ "$a" = "-o" ]; then out=${args[$((i+1))]}; fi
    if [ "$a" = "-C" ]; then resume=1; fi
done
[ -n "$out" ] || { echo "stub curl: no -o argument" >&2; exit 2; }
case "${STUB_CURL_MODE:-valid}" in
  valid)
    cp -f "$STUB_CURL_PAYLOAD" "$out"
    ;;
  416_rc0)
    # curl 8.x: rc 0 on 416, leaving the stale part untouched
    if [ "$resume" -eq 0 ]; then cp -f "$STUB_CURL_PAYLOAD" "$out"; fi
    ;;
  416_rc22)
    if [ "$resume" -eq 1 ]; then echo "stub curl: HTTP 416" >&2; exit 22; fi
    cp -f "$STUB_CURL_PAYLOAD" "$out"
    ;;
  bad)
    printf 'not-a-gzip-archive\n' > "$out"
    ;;
  *)
    echo "stub curl: unknown mode ${STUB_CURL_MODE}" >&2
    exit 2
    ;;
esac
exit 0
STUB
chmod +x "$BIN/Rscript" "$BIN/curl"
export PATH="$BIN:$PATH"

# Common fixtures.
FIX="$TMP/fixtures"
mkdir -p "$FIX"
printf '>ASV_1\nACGT\n>ASV_2\nACGT\n>ASV_3\nACGT\n>ASV_4\nACGT\n>ASV_5\nACGT\n' > "$FIX/ASV_seqs.fasta"
printf '>ASV_1\nACGT\n>ASV_2\nACGT\n>ASV_3\nACGT\n' > "$FIX/ASV_ITS_seqs.len.fasta"
printf 'DB\n' > "$FIX/assignTaxonomy.fna"
printf 'DB\n' > "$FIX/addSpecies.fna"
printf 'reference-db-payload\n' | gzip -n > "$FIX/good.fna.gz"
printf 'reference-db-payload-v2\n' | gzip -n > "$FIX/good2.fna.gz"

TAXLEVELS="Domain,Kingdom,Phylum,Class,Order,Family,Genus,Species"

run_chunked() {
    # run_chunked <input> <stem> <workdir> <suffix> <chunksize> <out_assign> <out_species>
    bash scripts/run_chunked_taxonomy.sh \
        "$1" "$2" "$3" "$4" \
        "$FIX/assignTaxonomy.fna" "$FIX/addSpecies.fna" "$TAXLEVELS" \
        100 2 50 false false "$5" "$6" "$7"
}

echo "==> chunked taxonomy success (3 chunks; stale files cleared)"
BASE="$TMP/chunk-success"
WORK="$BASE/work/dada2_taxonomy"
OUT="$BASE/results/dada2"
mkdir -p "$WORK" "$OUT"
printf 'stale\n' > "$WORK/ASV_seqs_4.ASV_tax.sbdi-gtdb_R11-RS232-1.tsv"
printf 'stale\n' > "$WORK/ASV_seqs_1.fasta"
printf 'old\n' > "$OUT/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv"
printf 'old\n' > "$OUT/ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv"
LOG="$BASE/rscript.log"
STUB_LOG="$LOG" run_chunked "$FIX/ASV_seqs.fasta" ASV_seqs "$WORK" .ASV_tax.sbdi-gtdb_R11-RS232-1 2 \
    "$OUT/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv" "$OUT/ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv"
[ -s "$OUT/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv" ] || fail "missing taxonomy table"
[ -s "$OUT/ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv" ] || fail "missing species table"
for f in "$OUT/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv" "$OUT/ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv"; do
    rows=$(( $(awk 'END{print NR+0}' "$f") - 1 ))
    [ "$rows" -eq 5 ] || fail "$(basename "$f"): expected 5 data rows, got $rows"
    if grep -q 'stale' "$f"; then fail "stale row leaked into $(basename "$f")"; fi
    head -n 1 "$f" | grep -q '^ASV_ID' || fail "$(basename "$f"): unexpected header"
done
[ -f "$WORK/ASV_seqs_3.fasta" ] || fail "expected 3 chunks for 5 sequences at chunksize 2"
[ ! -e "$WORK/ASV_seqs_4.fasta" ] || fail "stale chunk 4 survived clearing"
calls=$(wc -l < "$LOG" | tr -d ' ')
[ "$calls" -eq 6 ] || fail "expected 6 Rscript calls (3 assign + 3 species), got $calls"

echo "==> chunked taxonomy failure aborts and publishes no partial outputs"
for stage in add_species assign; do
    BASE="$TMP/chunk-fail-$stage"
    WORK="$BASE/work/dada2_taxonomy"
    OUT="$BASE/results/dada2"
    mkdir -p "$WORK" "$OUT"
    printf 'old\n' > "$OUT/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv"
    printf 'old\n' > "$OUT/ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv"
    rc=0
    STUB_FAIL_STAGE="$stage" STUB_FAIL_CHUNK=2 \
        run_chunked "$FIX/ASV_seqs.fasta" ASV_seqs "$WORK" .ASV_tax.sbdi-gtdb_R11-RS232-1 2 \
        "$OUT/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv" "$OUT/ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv" \
        > "$BASE/out.log" 2>&1 || rc=$?
    [ "$rc" -ne 0 ] || fail "chunk 2 $stage failure must exit non-zero"
    [ ! -e "$OUT/ASV_tax.sbdi-gtdb_R11-RS232-1.tsv" ] || fail "partial taxonomy table published ($stage)"
    [ ! -e "$OUT/ASV_tax_species.sbdi-gtdb_R11-RS232-1.tsv" ] || fail "partial species table published ($stage)"
    grep -q "chunk 2" "$BASE/out.log" || fail "failure message did not name chunk 2 ($stage)"
done

echo "==> chunked taxonomy ITS naming success"
BASE="$TMP/chunk-its"
WORK="$BASE/work/dada2_taxonomy_its"
mkdir -p "$WORK"
STUB_LOG="$BASE/rscript.log" run_chunked "$FIX/ASV_ITS_seqs.len.fasta" ASV_ITS_seqs "$WORK" .ASV_ITS_tax.sbdi-gtdb_R11-RS232-1 2 \
    "$WORK/ASV_ITS_tax.sbdi-gtdb_R11-RS232-1.tsv" "$WORK/ASV_ITS_tax_species.sbdi-gtdb_R11-RS232-1.tsv"
[ -s "$WORK/ASV_ITS_tax.sbdi-gtdb_R11-RS232-1.tsv" ] || fail "missing ITS aggregate taxonomy table"
[ -s "$WORK/ASV_ITS_tax_species.sbdi-gtdb_R11-RS232-1.tsv" ] || fail "missing ITS aggregate species table"
rows=$(( $(awk 'END{print NR+0}' "$WORK/ASV_ITS_tax_species.sbdi-gtdb_R11-RS232-1.tsv") - 1 ))
[ "$rows" -eq 3 ] || fail "ITS species table expected 3 rows, got $rows"
[ -f "$WORK/ASV_ITS_seqs_2.fasta" ] || fail "expected 2 ITS chunks for 3 sequences at chunksize 2"

echo "==> download: complete gzip output skips network"
BASE="$TMP/dl-skip"
DB="$BASE/db"
mkdir -p "$DB"
OUT="$DB/64711203.fna.gz"
cp "$FIX/good.fna.gz" "$OUT"
LOG="$BASE/curl.log"
STUB_LOG="$LOG" STUB_CURL_MODE=valid STUB_CURL_PAYLOAD="$FIX/good.fna.gz" \
    bash scripts/download_verified_gz.sh "https://example.invalid/files/64711203.fna.gz" "$OUT"
if [ -f "$LOG" ] && [ -s "$LOG" ]; then fail "curl must not be called for a complete output"; fi
cmp -s "$OUT" "$FIX/good.fna.gz" || fail "complete output was modified"
[ "$(cat "${OUT}.source_url")" = "https://example.invalid/files/64711203.fna.gz" ] || fail "source_url marker mismatch"
[ ! -e "${OUT}.part" ] || fail "unexpected .part left behind"

echo "==> download: corrupt existing output is replaced"
BASE="$TMP/dl-corrupt"
DB="$BASE/db"
mkdir -p "$DB"
OUT="$DB/64711203.fna.gz"
printf 'truncated\n' > "$OUT"
STUB_CURL_MODE=valid STUB_CURL_PAYLOAD="$FIX/good.fna.gz" \
    bash scripts/download_verified_gz.sh "https://example.invalid/files/64711203.fna.gz" "$OUT"
cmp -s "$OUT" "$FIX/good.fna.gz" || fail "corrupt output was not replaced"

echo "==> download: curl-8.x rc0 416 on stale part restarts from scratch"
BASE="$TMP/dl-416rc0"
DB="$BASE/db"
mkdir -p "$DB"
OUT="$DB/64711203.fna.gz"
printf 'stale-partial-bytes\n' > "${OUT}.part"
LOG="$BASE/curl.log"
STUB_LOG="$LOG" STUB_CURL_MODE=416_rc0 STUB_CURL_PAYLOAD="$FIX/good.fna.gz" \
    bash scripts/download_verified_gz.sh "https://example.invalid/files/64711203.fna.gz" "$OUT"
cmp -s "$OUT" "$FIX/good.fna.gz" || fail "416 rc0 path did not produce a valid output"
[ ! -e "${OUT}.part" ] || fail "stale .part survived 416 recovery"
[ "$(grep -c '^curl ' "$LOG")" -eq 2 ] || fail "expected exactly 2 curl attempts (resume + clean restart)"
grep -q -- ' -C ' "$LOG" || fail "expected first attempt to request resume"

echo "==> download: curl rc22 416 on stale part restarts from scratch"
BASE="$TMP/dl-416rc22"
DB="$BASE/db"
mkdir -p "$DB"
OUT="$DB/64711203.fna.gz"
printf 'stale-partial-bytes\n' > "${OUT}.part"
LOG="$BASE/curl.log"
STUB_LOG="$LOG" STUB_CURL_MODE=416_rc22 STUB_CURL_PAYLOAD="$FIX/good.fna.gz" \
    bash scripts/download_verified_gz.sh "https://example.invalid/files/64711203.fna.gz" "$OUT"
cmp -s "$OUT" "$FIX/good.fna.gz" || fail "416 rc22 path did not produce a valid output"
[ "$(grep -c '^curl ' "$LOG")" -eq 2 ] || fail "expected exactly 2 curl attempts for rc22 restart"

echo "==> download: invalid archive fails closed"
BASE="$TMP/dl-bad"
DB="$BASE/db"
mkdir -p "$DB"
OUT="$DB/64711203.fna.gz"
rc=0
STUB_CURL_MODE=bad STUB_CURL_PAYLOAD="$FIX/good.fna.gz" \
    bash scripts/download_verified_gz.sh "https://example.invalid/files/bad.fna.gz" "$OUT" \
    > "$BASE/out.log" 2>&1 || rc=$?
[ "$rc" -ne 0 ] || fail "corrupt download must exit non-zero"
[ ! -e "$OUT" ] || fail "corrupt archive was published as output"
[ ! -e "${OUT}.part" ] || fail "corrupt .part left behind"

echo "==> download: changed source URL invalidates old output"
BASE="$TMP/dl-urlchange"
DB="$BASE/db"
mkdir -p "$DB"
OUT="$DB/64711203.fna.gz"
cp "$FIX/good.fna.gz" "$OUT"
printf 'https://example.invalid/files/old.fna.gz\n' > "${OUT}.source_url"
STUB_CURL_MODE=valid STUB_CURL_PAYLOAD="$FIX/good2.fna.gz" \
    bash scripts/download_verified_gz.sh "https://example.invalid/files/new.fna.gz" "$OUT"
cmp -s "$OUT" "$FIX/good2.fna.gz" || fail "changed URL did not replace old output"
[ "$(cat "${OUT}.source_url")" = "https://example.invalid/files/new.fna.gz" ] || fail "source_url marker not updated"

echo "==> header/docs fidelity assertions"
HDR=$(sed -n '1,25p' main.oxoflow)
printf '%s\n' "$HDR" | grep -q 'Ported default-parameters main path' || fail "header missing default-path block"
printf '%s\n' "$HDR" | grep -q 'run_qiime2' || fail "header must state the QIIME2 gate"
if printf '%s\n' "$HDR" | grep -q 'QIIME2 import + taxa barplot -> MultiQC'; then
    fail "header still lists QIIME2 barplot on the default path"
fi
DESC=$(grep '^description = ' main.oxoflow)
printf '%s\n' "$DESC" | grep -q 'default path: FastQC -> cutadapt -> DADA2 denoise -> DADA2 taxonomy -> MultiQC' \
    || fail "workflow description default path mismatch"
if printf '%s\n' "$DESC" | grep -q 'DADA2 taxonomy -> QIIME2 barplot'; then
    fail "workflow description still puts QIIME2 on the default path"
fi
if grep -q 'i.e. the full default path runs' README.md; then
    fail "README still claims the full default path runs without the QIIME2 caveat"
fi
SECTION=$(awk '/^## Verification scope and offline runs/{f=1;next} /^## /{f=0} f' README.md)
[ -n "$SECTION" ] || fail "README missing Verification scope and offline runs section"
for needle in 'skip_taxonomy=true' 'skip_dada_taxonomy=true' 'download_taxonomy_db' \
              'format_taxonomy' 'dada2_taxonomy_its' 'run_qiime2' 'not'; do
    printf '%s\n' "$SECTION" | grep -qF "$needle" || fail "README verification/offline section missing '$needle'"
done
grep -qF 'Fixed reference label / output names' README.md || fail "README missing fixed reference label limitation"
CFG=$(sed -n '/# --- DADA2 taxonomy assignment ---/,/# --- run \/ metadata ---/p' main.oxoflow)
printf '%s\n' "$CFG" | grep -qF 'output names under results/dada2/' \
    || fail "config comment missing fixed output label limitation"
printf '%s\n' "$CFG" | grep -qF 'ASV_tax.sbdi-gtdb_R11-RS232-1.tsv' \
    || fail "config comment missing fixed output filename"
grep -q '"rating": "verified"' metadata.json || fail "metadata rating should be verified (not live-verified)"
if grep -q '"rating": "live-verified"' metadata.json; then
    fail "metadata still claims live-verified while the offline profile skips taxonomy"
fi

echo "==> env manifests carry key converted-rule pins"
for pin in 'python=3.8.8' 'qiime2=2021.4.0' 'q2cli=2021.4.0' 'q2-metadata=2021.4.0' \
           'r-base=4.0.3' 'xmltodict=0.13.0' 'rescript=2021.4.0' 'sepp=4.3.10' \
           'vsearch=2.7.0' 'scikit-learn=0.24.1' 'mafft=7.475' 'requests=2.25.1' \
           'openjdk=11.0.1' 'regex=2021.7.6' 'git=2.30.2' 'pip=21.0.1'; do
    grep -qF -- "  - $pin" envs/sidle.yaml || fail "sidle env missing pin $pin"
done
grep -qF 'q2-sidle.git@35589ef2df684df597369ed722dc31e84208a3b2' envs/sidle.yaml \
    || fail "sidle env missing pinned q2-sidle commit"
if grep -qF 'RESCRIPt.git@' envs/sidle.yaml; then
    fail "sidle env must use the conda rescript package, not a pip RESCRIPt commit"
fi
for pin in 'kraken2=2.1.6' 'coreutils=9.5' 'pigz=2.8'; do
    grep -qF -- "  - $pin" envs/kraken2.yaml || fail "kraken2 env missing pin $pin"
done
for pin in 'coreutils=9.5' 'grep=3.11' 'gzip=1.13' 'tar=1.35' 'unzip=6.0'; do
    grep -qF -- "  - $pin" envs/qiime2.yaml || fail "qiime2 env missing utility pin $pin"
done
grep -q '"rescript"' metadata.json || fail "metadata tools missing rescript"
if grep -qE '20GB unpacked|25GB free disk' README.md metadata.json; then
    fail "stale unverified QIIME2 disk-size claim remains"
fi

echo "PASS (offline)"
