#!/usr/bin/env bash
# Acceptance test for oxo-flow-ampliseq port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

# The suite asserts `[run` plan states, but oxo-flow's freshness gate skips a
# rule when its complete output set already exists on disk. results/ is
# gitignored, so leftovers from a previous live run silently flip those
# assertions on re-runs. Existing user outputs are backed up first and
# restored on exit (success or failure), so the suite starts clean without
# destroying real results.
source test/lib_preserve.sh
TMP=""
TMPWF=""
cleanup_on_exit() {
    local rc=$?
    local restore_rc=0
    if [ -n "$TMPWF" ] && ! rm -f -- "$TMPWF"; then
        echo "ERROR: test/run.sh cleanup could not remove temporary workflow copy: $TMPWF" >&2
        if [ "$rc" -eq 0 ]; then rc=1; fi
    fi
    if [ -n "$TMP" ]; then
        if ! rm -rf -- "$TMP"; then
            echo "ERROR: test/run.sh cleanup could not remove temporary directory: $TMP" >&2
            if [ "$rc" -eq 0 ]; then rc=1; fi
        fi
    fi
    restore_outputs || restore_rc=$?
    if [ "$restore_rc" -ne 0 ]; then
        echo "ERROR: test/run.sh cleanup could not restore all pre-existing outputs (restore rc=$restore_rc); backup retained" >&2
        if [ "$rc" -eq 0 ]; then
            rc="$restore_rc"
        fi
    fi
    exit "$rc"
}
trap cleanup_on_exit EXIT
if ! TMP=$(mktemp -d "${TMPDIR:-/tmp}/oxo-ampliseq-test.XXXXXX"); then
    echo "ERROR: test/run.sh could not create a temporary test directory" >&2
    exit 1
fi
TMPWF="$TMP/main.oxoflow"
# The engine resolves workflow-relative inputs against the workflow file's
# directory, so mirror the checkout's top-level workflow inputs as symlinks in
# the mktemp directory instead of writing a temp workflow beside the checkout
# (which could leak into the working tree on an abnormal kill).
for entry in assets envs scripts test; do
    if [ -d "$PWD/$entry" ]; then
        if ! ln -s "$PWD/$entry" "$TMP/$entry"; then
            echo "ERROR: test/run.sh could not link $entry into temporary test directory" >&2
            exit 1
        fi
    fi
done
preserve_outputs results .oxo-flow logs
echo "==> Output preservation safety checks"
bash test/preserve_outputs_test.sh
rm -rf results .oxo-flow logs

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> environment guard: no container directives in tracked *.oxoflow"
PY=${PYTHON:-python3}
"$PY" test/check_no_container_directives.py
"$PY" test/test_guard.py
"$PY" test/test_env_pins.py
"$PY" test/test_docs_consistency.py
"$PY" test/check_markdown_tables.py --self-test *.md
"$PY" test/check_documented_outputs.py --self-test README.md

echo "==> dry-run with default config"
"$OXO" dry-run main.oxoflow --samples first:1 > "$TMP/dryrun-default.txt" 2>&1
grep -qE "would (run|execute)" "$TMP/dryrun-default.txt"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow | grep -q '{sample}' && { echo "unexpanded wildcards in debug output"; exit 1; } || true

# Branch-flip acceptance: alt-classification chains must schedule exactly one
# taxonomy branch's rules when its config keys are set (dry-run is plan-time,
# so no tool execution happens; scheduling lines go to stderr, hence 2>&1).

echo "==> branch-flip: PPLACE phylogenetic placement"
sed -e 's/^run_qiime2 = false/run_qiime2 = true/' \
    -e 's/^skip_phyloseq = true/skip_phyloseq = false/' \
    -e 's/^skip_tse = true/skip_tse = false/' \
    -e 's/^skip_report = true/skip_report = false/' \
    -e 's/^pplace_tree = ""/pplace_tree = "test\/fixtures\/pplace\/ref.tree"/' \
    -e 's/^pplace_aln = ""/pplace_aln = "test\/fixtures\/pplace\/ref.aln.fa"/' \
    -e 's/^pplace_taxonomy = ""/pplace_taxonomy = "test\/fixtures\/pplace\/ref.tax.tsv"/' \
    main.oxoflow > "$TMPWF"
"$OXO" dry-run "$TMPWF" --samples first:1 > "$TMP/dryrun-pplace.txt" 2>&1
for r in pplace_clustalo_align pplace_epang_split pplace_epang_place pplace_gappa_graft \
         pplace_gappa_assign pplace_gappa_heattree pplace_format_tax pplace_reformat_tax \
         qiime2_intax_pplace qiime2_intree_pplace phyloseq_pplace tse_pplace; do
    grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP/dryrun-pplace.txt" || { echo "PPLACE branch: expected ${r} scheduled"; exit 1; }
done
# pplace-pair wins over the default DADA2 intax/diversity-tree/classify paths
for r in qiime2_intax qiime2_diversity_tree qiime2_classify; do
    if grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP/dryrun-pplace.txt"; then echo "PPLACE branch: ${r} must not run"; exit 1; fi
done
rm -f "$TMPWF"

echo "==> branch-flip: Kraken2 classification"
sed -e 's/^run_qiime2 = false/run_qiime2 = true/' \
    -e 's/^skip_dada_taxonomy = false/skip_dada_taxonomy = true/' \
    -e 's/^skip_phyloseq = true/skip_phyloseq = false/' \
    -e 's/^skip_tse = true/skip_tse = false/' \
    -e 's/^skip_report = true/skip_report = false/' \
    -e 's/^kraken2_ref_tax_custom = ""/kraken2_ref_tax_custom = "test\/fixtures\/kraken2\/db"/' \
    main.oxoflow > "$TMPWF"
"$OXO" dry-run "$TMPWF" --samples first:1 > "$TMP/dryrun-kraken2.txt" 2>&1
for r in kraken2_db_prep kraken2_classify kraken2_format_taxresults qiime2_intax_kraken2 \
         qiime2_barplot phyloseq_kraken2 tse_kraken2; do
    grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP/dryrun-kraken2.txt" || { echo "Kraken2 branch: expected ${r} scheduled"; exit 1; }
done
grep -qE "^  [0-9]+\. qiime2_intax  \[run" "$TMP/dryrun-kraken2.txt" && { echo "Kraken2 branch: qiime2_intax must not run"; exit 1; }
rm -f "$TMPWF"

echo "==> branch-flip: SINTAX classification"
sed -e 's/^run_qiime2 = false/run_qiime2 = true/' \
    -e 's/^skip_dada_taxonomy = false/skip_dada_taxonomy = true/' \
    -e 's/^skip_phyloseq = true/skip_phyloseq = false/' \
    -e 's/^skip_tse = true/skip_tse = false/' \
    -e 's/^skip_report = true/skip_report = false/' \
    -e 's/^sintax_ref_tax_custom = ""/sintax_ref_tax_custom = "test\/fixtures\/sintax\/ref.fa"/' \
    main.oxoflow > "$TMPWF"
"$OXO" dry-run "$TMPWF" --samples first:1 > "$TMP/dryrun-sintax.txt" 2>&1
for r in sintax_format_db sintax_classify sintax_format_tax qiime2_intax_sintax \
         phyloseq_sintax tse_sintax; do
    grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP/dryrun-sintax.txt" || { echo "SINTAX branch: expected ${r} scheduled"; exit 1; }
done
rm -f "$TMPWF"

echo "==> branch-flip: VSEARCH LCA classification"
sed -e 's/^run_qiime2 = false/run_qiime2 = true/' \
    -e 's/^skip_dada_taxonomy = false/skip_dada_taxonomy = true/' \
    -e 's/^skip_phyloseq = true/skip_phyloseq = false/' \
    -e 's/^skip_tse = true/skip_tse = false/' \
    -e 's/^skip_report = true/skip_report = false/' \
    -e 's/^vsearch_lca_ref_tax_custom = ""/vsearch_lca_ref_tax_custom = "test\/fixtures\/vsearch_lca\/ref.fa"/' \
    main.oxoflow > "$TMPWF"
"$OXO" dry-run "$TMPWF" --samples first:1 > "$TMP/dryrun-vsearch.txt" 2>&1
for r in vsearch_lca_format_db vsearch_lca_classify vsearch_lca_format_tax \
         qiime2_intax_vsearch_lca phyloseq_vsearch_lca tse_vsearch_lca; do
    grep -qE "^  [0-9]+\. ${r}  \[run" "$TMP/dryrun-vsearch.txt" || { echo "VSEARCH branch: expected ${r} scheduled"; exit 1; }
done
rm -f "$TMPWF"

echo "==> branch-flip: SIDLE multi-region OTU picking"
OXO="$OXO" ./test/sidle_test.sh

echo "==> engine plan matrix (readthrough/QIIME2/skip flags)"
OXO="$OXO" "$PY" test/test_engine_plan.py
OXO="$OXO" "$PY" test/test_engine_runtime.py

echo "==> engine path contracts (preflight boundary + --workdir linking)"
OXO="$OXO" "$PY" test/test_engine_paths.py

echo "==> executed behavior tests (scripts + rule shells)"
"$PY" test/test_behavior.py
"$PY" test/test_audit_fixes.py
"$PY" test/test_rule_shells.py
"$PY" test/test_qiime2_sidle_shells.py

echo "==> offline stub tests (no network, no engine)"
bash test/offline_test.sh

echo "PASS"
