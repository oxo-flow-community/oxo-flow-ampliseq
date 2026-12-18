#!/usr/bin/env python3
"""Engine plan-matrix tests for ampliseq branches and skip flags.

Each variant edits a temporary copy of main.oxoflow and runs the real
oxo-flow dry-run (and lint where noted), asserting which rule names are
scheduled/skipped.  Requires the engine binary (OXO or oxo-flow on PATH).
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
MAIN = os.path.join(REPO, "main.oxoflow")
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import rule_harness as harness  # noqa: E402

OXO = os.environ.get("OXO") or shutil.which("oxo-flow")
if not OXO:
    sys.stderr.write("OXO/oxo-flow binary not found\n")
    sys.exit(2)

ALL_RULES = harness.load_rules()
ALL_Q2 = sorted(n for n in ALL_RULES if n.startswith("qiime2_"))


def set_cfg(text, key, value):
    pattern = re.compile(r"(?m)^" + re.escape(key) + r" = .*$")
    new, n = pattern.subn(key + " = " + value, text, count=1)
    if n != 1:
        raise RuntimeError("config key not found: " + key)
    return new


def run_engine(subcmd, path):
    proc = subprocess.Popen(
        [OXO, subcmd, path],
        cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
    )
    out, err = proc.communicate(timeout=180)
    return proc.returncode, out + err


def variant(name, changes):
    with open(MAIN, "r") as fh:
        text = fh.read()
    for key, value in changes:
        text = set_cfg(text, key, value)
    fd, path = tempfile.mkstemp(prefix=".plan-" + name + "-", suffix=".oxoflow", dir=REPO)
    os.close(fd)
    with open(path, "w") as fh:
        fh.write(text)
    return path


def parse_states(output):
    scheduled = set()
    skipped = set()
    for line in output.splitlines():
        m = re.match(r"^\s*\d+\.\s+(\S+)\s+\[([^\]]+)\]", line)
        if not m:
            continue
        rule, status = m.group(1), m.group(2)
        if status.startswith("run") or status.startswith("rerun") or status.startswith("completed"):
            scheduled.add(rule)
        elif status.startswith("skip"):
            skipped.add(rule)
    return scheduled, skipped


def check(name, changes, must_run=(), must_not_run=(), check_lint_no=None):
    path = variant(name, changes)
    try:
        rc, out = run_engine("dry-run", path)
        if rc != 0:
            raise AssertionError("%s: dry-run failed rc=%d:\n%s" % (name, rc, out[-4000:]))
        scheduled, skipped = parse_states(out)
        if not scheduled:
            raise AssertionError("%s: no scheduled rules parsed:\n%s" % (name, out[-2000:]))
        for rule in must_run:
            if rule not in scheduled:
                raise AssertionError("%s: expected %s scheduled; got %s" % (
                    name, rule, sorted(scheduled)))
        for rule in must_not_run:
            if rule in scheduled:
                raise AssertionError("%s: %s must not be scheduled" % (name, rule))
        if check_lint_no:
            lrc, lout = run_engine("lint", path)
            if lrc != 0:
                raise AssertionError("%s: lint failed rc=%d:\n%s" % (name, lrc, lout[-2000:]))
            for token in check_lint_no:
                if token in lout:
                    raise AssertionError("%s: lint reported %s:\n%s" % (name, token, lout[-2000:]))
        print("PASS plan:", name)
    finally:
        os.unlink(path)


def main():
    check(
        "default",
        [],
        must_run=["rename_raw_data_files_cohort_S1", "cutadapt_cohort_S1",
                  "dada2_denoising", "merge_stats", "multiqc"],
        must_not_run=["qiime2_inasv", "qiime2_barplot", "qiime2_preptax",
                      "sidle_trim_V4"],
    )
    check(
        "readthrough",
        [
            ("illumina_pe_readthrough", "true"),
            ("primer_fwd", '"GTGCCAGCMGCCGCGGTAA"'),
            ("primer_rev", '"GGACTACNVGGGTWTCTAAT"'),
            ("skip_report", "false"),
        ],
        must_run=["trunclen_fw", "trunclen_rv", "dada2_filtntrim_cohort_S1",
                  "dada2_filtntrim_cohort_S2", "summary_report"],
        check_lint_no=["warning [W031]", "warning [W034]"],
    )
    check(
        "qiime2-default",
        [("run_qiime2", "true")],
        must_run=["qiime2_inasv", "qiime2_inseq", "qiime2_intax", "qiime2_barplot",
                  "qiime2_metadata_categories", "qiime2_diversity_tree",
                  "qiime2_diversity_core", "qiime2_alphararefaction",
                  "qiime2_export_absolute", "qiime2_export_relasv", "qiime2_export_reltax",
                  "qiime2_diversity_alpha", "qiime2_diversity_beta",
                  "qiime2_diversity_betaord"],
        must_not_run=["qiime2_preptax", "qiime2_classify", "qiime2_ancom",
                      "qiime2_ancombc", "qiime2_ancombc2"],
    )
    check(
        "qiime2-user-classifier",
        [
            ("run_qiime2", "true"),
            ("skip_dada_taxonomy", "true"),
            ("qiime_classifier", '"test/fixtures/metadata.tsv"'),
        ],
        must_run=["qiime2_preptax", "qiime2_classify", "qiime2_barplot",
                  "qiime2_export_absolute", "qiime2_export_relasv", "qiime2_export_reltax",
                  "qiime2_diversity_tree"],
        must_not_run=["qiime2_intax", "qiime2_intax_pplace", "qiime2_intax_sintax",
                      "qiime2_intax_kraken2", "qiime2_intax_vsearch_lca"],
    )
    check(
        "qiime2-classifier-with-dada-taxonomy",
        [
            ("run_qiime2", "true"),
            ("qiime_classifier", '"test/fixtures/metadata.tsv"'),
        ],
        must_run=["dada2_taxonomy", "qiime2_preptax", "qiime2_classify",
                  "qiime2_barplot", "qiime2_export_absolute"],
        must_not_run=["qiime2_intax"],
    )
    assert len(ALL_Q2) == 29, "expected 29 qiime2 rules, found %d" % len(ALL_Q2)
    for q2 in ALL_Q2:
        when = ALL_RULES[q2]["when"] or ""
        if "!config.skip_qiime &&" not in when:
            raise AssertionError("qiime2 rule missing !config.skip_qiime gate: " + q2)
    check(
        "qiime2-skip-qiime",
        [("run_qiime2", "true"), ("skip_qiime", "true")],
        must_not_run=ALL_Q2,
    )
    check(
        "qiime2-skip-downstream",
        [("run_qiime2", "true"), ("skip_qiime_downstream", "true")],
        must_run=["qiime2_inasv", "qiime2_inseq", "qiime2_intax", "qiime2_barplot"],
        must_not_run=["qiime2_metadata_categories", "qiime2_diversity_tree",
                      "qiime2_diversity_core", "qiime2_export_absolute",
                      "qiime2_alphararefaction"],
    )
    check(
        "qiime2-skip-abundance",
        [("run_qiime2", "true"), ("skip_abundance_tables", "true")],
        must_run=["qiime2_barplot", "qiime2_diversity_core"],
        must_not_run=["qiime2_export_absolute", "qiime2_export_relasv",
                      "qiime2_export_reltax"],
    )
    check(
        "offline-bench-profile",
        [("skip_taxonomy", "true"), ("skip_dada_taxonomy", "true")],
        must_run=["cutadapt_summary", "dada2_denoising", "dada2_merge", "multiqc"],
        must_not_run=["download_taxonomy_db", "format_taxonomy", "dada2_taxonomy",
                      "dada2_taxonomy_its", "qiime2_inasv", "qiime2_barplot",
                      "qiime2_intax"],
    )
    check(
        "skip-fastqc-multiqc",
        [("skip_fastqc", "true"), ("skip_multiqc", "true")],
        must_run=["cutadapt_cohort_S1", "dada2_denoising"],
        must_not_run=["fastqc_cohort_S1", "fastqc_cohort_S2", "multiqc"],
    )
    check(
        "r-objects-and-report",
        [
            ("skip_phyloseq", "false"),
            ("skip_tse", "false"),
            ("skip_report", "false"),
        ],
        must_run=["phyloseq", "treesummarizedexperiment", "summary_report"],
    )
    check(
        "consensus-strategy",
        [("mergepairs_strategy", '"consensus"')],
        must_run=["dada2_denoising"],
    )
    print("ALL PLAN CHECKS PASSED")


if __name__ == "__main__":
    main()
