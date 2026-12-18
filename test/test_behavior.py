#!/usr/bin/env python3
"""Executed behavioral tests for oxo-flow-ampliseq helper scripts.

Covers the taxonomy parser/phyloseq column schema, the consensus merge
and filtered-pair helpers (Rscript when available), seed/strategy wiring,
and dotted-sample normalization in cutadapt_summary.py.  Tests that need
Rscript are skipped (explicitly reported) when Rscript is absent.
"""
import csv
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import rule_harness as harness  # noqa: E402


def run_cmd(cmd, cwd=REPO, input_text=None):
    proc = subprocess.Popen(
        cmd, cwd=cwd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    out, err = proc.communicate(input_text.encode("utf-8") if input_text is not None else None)
    return proc.returncode, out.decode("utf-8", "replace"), err.decode("utf-8", "replace")


def real_rscript():
    return os.environ.get("RSCRIPT") or shutil.which("Rscript")


class ScriptBehaviorTests(unittest.TestCase):
    def test_cutadapt_summary_dotted_sample_names(self):
        tmp = tempfile.mkdtemp(prefix="oxo-cutadapt-summary-")
        try:
            log1 = os.path.join(tmp, "a.log")
            log2 = os.path.join(tmp, "b.log")
            log3 = os.path.join(tmp, "c.log")
            with open(log1, "w") as fh:
                fh.write("Command line parameters: --cores 1 -o work/cutadapt/sample.one.basic_1.fastq.gz -p x\n"
                         "Total read pairs processed: 2,000\n"
                         "Pairs written (passing filters): 1,800 (90.0%)\n")
            with open(log2, "w") as fh:
                fh.write("Command line parameters: --cores 1 -o data/S2.trimmed_1.fastq.gz -p x\n"
                         "Total read pairs processed: 1,000\n"
                         "Pairs written (passing filters): 1,000 (100.0%)\n")
            with open(log3, "w") as fh:
                fh.write("Command line parameters: --cores 1 -o work/S3.trimmed_1.trim.fastq.gz -p x\n"
                         "Total read pairs processed: 500\n"
                         "Pairs written (passing filters): 500 (100.0%)\n")
            rc, out, err = run_cmd([
                sys.executable, os.path.join(REPO, "scripts", "cutadapt_summary.py"),
                "paired_end", log1, log2, log3,
            ])
            self.assertEqual(rc, 0, err)
            rows = list(csv.DictReader(out.splitlines(), delimiter="\t"))
            self.assertEqual([r["sample"] for r in rows], ["sample.one", "S2", "S3"])
            self.assertEqual([r["cutadapt_total_processed"] for r in rows],
                             ["2,000", "1,000", "500"])
            self.assertEqual(rows[0]["cutadapt_passing_filters_percent"], "90.0%")
        finally:
            shutil.rmtree(tmp)

    def test_consensus_config_defaults_and_wiring(self):
        cfg = harness.parse_config()
        self.assertEqual(cfg["mergepairs_strategy"], "merge")
        self.assertEqual(cfg["mergepairs_consensus_match"], 1)
        self.assertEqual(cfg["mergepairs_consensus_mismatch"], -2)
        self.assertEqual(cfg["mergepairs_consensus_gap"], -4)
        self.assertEqual(cfg["mergepairs_consensus_minoverlap"], 12)
        self.assertEqual(cfg["mergepairs_consensus_maxmismatch"], 0)
        self.assertEqual(cfg["mergepairs_consensus_percentile_cutoff"], 0.001)
        with open(os.path.join(REPO, "scripts", "dada2_denoise.R")) as fh:
            src = fh.read()
        self.assertIn("set.seed(seed)", src)
        self.assertLess(src.index("set.seed(seed)"), src.index("dada("))
        self.assertIn("reconcile_consensus_mergers", src)
        self.assertIn("validate_mergepairs_strategy", src)
        self.assertIn("justConcatenate = TRUE", src)
        rules = harness.load_rules()
        self.assertNotIn("*_1.filt.fastq.gz", rules["dada2_denoising"]["shell"])
        with open(os.path.join(REPO, "scripts", "phyloseq.R")) as fh:
            phy = fh.read()
        with open(os.path.join(REPO, "scripts", "treesummarizedexperiment.R")) as fh:
            tse = fh.read()
        self.assertIn("drop_non_rank_columns", phy)
        self.assertIn("drop_non_rank_columns", tse)
        self.assertIn("rank_columns.R", phy)
        self.assertIn("rank_columns.R", tse)

    def test_qiime2_skip_qiime_gates(self):
        rules = harness.load_rules()
        q2 = sorted(n for n in rules if n.startswith("qiime2_"))
        self.assertEqual(len(q2), 29)
        for name in q2:
            self.assertIn("!config.skip_qiime &&", rules[name]["when"] or "", name)

    def test_r_helpers(self):
        rscript = real_rscript()
        if not rscript:
            self.skipTest("Rscript not installed; executed R helper tests skipped")
        tmp = tempfile.mkdtemp(prefix="oxo-r-helpers-")
        try:
            # taxonomy parser schema: exact/confidence/sequence excluded, empty rank preserved
            tax = os.path.join(tmp, "tax.tsv")
            with open(tax, "w") as fh:
                fh.write(
                    "ASV_ID\tDomain\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\tSpecies_exact\tconfidence\tsequence\n"
                    "A1\tBacteria\tBacilli\tFirmicutes\tBacilli\tLactobacillales\tBacillaceae\tBacillus\tBacillus subtilis\tBacillus subtilis\t99\tACGT\n"
                    "A2\tBacteria\t\tFirmicutes\tBacilli\tLactobacillales\tBacillaceae\tBacillus\t\t\t98\tACGT\n"
                )
            out = os.path.join(tmp, "tax.out.tsv")
            rc, so, se = run_cmd([rscript, os.path.join(REPO, "scripts", "parse_dada2_taxonomy.r"), tax, out])
            self.assertEqual(rc, 0, se)
            with open(out) as fh:
                lines = [l.rstrip("\n") for l in fh if l.strip()]
            self.assertEqual(len(lines), 2)
            first = lines[0].split("\t")
            self.assertEqual(first[0], "A1")
            ranks = first[1].split(";")
            self.assertEqual(ranks, ["Bacteria", "Bacilli", "Firmicutes", "Bacilli",
                                     "Lactobacillales", "Bacillaceae", "Bacillus",
                                     "Bacillus subtilis"])
            self.assertNotIn("99", first[1])
            self.assertNotIn("Species_exact", first[1])
            self.assertNotIn("confidence", first[1])
            self.assertNotIn("ACGT", first[1])
            second = lines[1].split("\t")
            self.assertEqual(second[1].split(";")[1], "")
            self.assertNotIn("NA", second[1])

            # rank column helper (phyloseq/TSE schema)
            script = os.path.join(tmp, "rank_test.R")
            with open(script, "w") as fh:
                fh.write(
                    'source("%s/scripts/rank_columns.R")\n'
                    'df <- data.frame(Domain="B", Species="S", Species_exact="Sx", '
                    'confidence=99, Genus_confidence=9, classifier="c", database="d", '
                    'sequence="ACGT", ASV_ID="A1", check.names=FALSE)\n'
                    'a <- drop_non_rank_columns(df)\n'
                    'b <- drop_non_rank_columns(df, keep_sequence=TRUE)\n'
                    'stopifnot(identical(colnames(a), c("Domain","Species")))\n'
                    'stopifnot(identical(colnames(b), c("Domain","Species","sequence")))\n'
                    'cat("RANK_OK\\n")\n' % REPO
                )
            rc, so, se = run_cmd([rscript, script])
            self.assertEqual(rc, 0, se)
            self.assertIn("RANK_OK", so)

            # consensus reconciliation: accepted rows kept, short failed pairs replaced
            script = os.path.join(tmp, "consensus_test.R")
            with open(script, "w") as fh:
                fh.write(
                    'source("%s/scripts/consensus_merge.R")\n'
                    'mk <- function(seqs, accept, nm, nmis, ab) data.frame('
                    'sequence=seqs, accept=accept, nmatch=nm, nmismatch=nmis, abundance=ab, stringsAsFactors=FALSE)\n'
                    'ma <- mk(c("okA","shortA","longA"), c(TRUE,FALSE,FALSE), c(20,10,15), c(0,5,5), c(5,2,1))\n'
                    'ca <- mk(c("cat1","cat_shortA","cat_longA"), c(TRUE,TRUE,TRUE), c(20,10,15), c(0,5,5), c(5,2,1))\n'
                    'mb <- mk(c("okB","shortB"), c(TRUE,FALSE), c(20,10), c(0,1), c(5,3))\n'
                    'cb <- mk(c("cat2","cat_shortB"), c(TRUE,TRUE), c(20,10), c(0,1), c(5,3))\n'
                    'res <- reconcile_consensus_mergers(list(S1=ma,S2=mb), list(S1=ca,S2=cb), 0.001)\n'
                    'stopifnot(identical(res$S1$sequence, c("okA","cat_shortA")))\n'
                    'stopifnot(identical(res$S2$sequence, c("okB","cat_shortB")))\n'
                    'single <- reconcile_consensus_mergers(ma, ca, 0.001)\n'
                    'stopifnot(is.data.frame(single), nrow(single) == 2)\n'
                    'stopifnot(identical(single$sequence, c("okA","cat_shortA")))\n'
                    'err <- tryCatch({validate_mergepairs_strategy("bogus"); FALSE}, error=function(e) TRUE)\n'
                    'stopifnot(err)\n'
                    'err2 <- tryCatch({reconcile_consensus_mergers(ma, ca, 1.5); FALSE}, error=function(e) TRUE)\n'
                    'stopifnot(err2)\n'
                    'cat("CONSENSUS_OK\\n")\n' % REPO
                )
            rc, so, se = run_cmd([rscript, script])
            self.assertEqual(rc, 0, se)
            self.assertIn("CONSENSUS_OK", so)

            # explicit filtered pairs: stale/unpassed files are not selected
            for name in ("S1_1.filt.fastq.gz", "S1_2.filt.fastq.gz",
                         "S2_1.filt.fastq.gz", "S2_2.filt.fastq.gz",
                         "S9_1.filt.fastq.gz"):
                with open(os.path.join(tmp, name), "w") as fh:
                    fh.write("x")
            script = os.path.join(tmp, "pairs_test.R")
            with open(script, "w") as fh:
                fh.write(
                    'source("%s/scripts/filtered_pairs.R")\n'
                    'p <- select_filtered_pairs(c("%s/S1_1.filt.fastq.gz","%s/S1_2.filt.fastq.gz","%s/S2_1.filt.fastq.gz","%s/S2_2.filt.fastq.gz"))\n'
                    'stopifnot(identical(basename(p$filtFs), c("S1_1.filt.fastq.gz","S2_1.filt.fastq.gz")))\n'
                    'stopifnot(identical(basename(p$filtRs), c("S1_2.filt.fastq.gz","S2_2.filt.fastq.gz")))\n'
                    'bad <- tryCatch({select_filtered_pairs(c("%s/S9_1.filt.fastq.gz")); FALSE}, error=function(e) TRUE)\n'
                    'stopifnot(bad)\n'
                    'dup <- tryCatch({select_filtered_pairs(c("%s/S1_1.filt.fastq.gz","%s/S1_1.filt.fastq.gz")); FALSE}, error=function(e) TRUE)\n'
                    'stopifnot(dup)\n'
                    'cat("PAIRS_OK\\n")\n' % (
                        REPO, tmp, tmp, tmp, tmp, tmp, tmp, tmp
                    )
                )
            rc, so, se = run_cmd([rscript, script])
            self.assertEqual(rc, 0, se)
            self.assertIn("PAIRS_OK", so)
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
