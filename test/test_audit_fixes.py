#!/usr/bin/env python3
"""Executed tests for the scientific-audit fixes (findings 1, 2, 5, 7).

Runs the real base-R helper scripts with Rscript when available:
- add_full_sequence_to_taxfile.R maps ITS-cut taxonomy onto full ASVs,
- dada2_track_stats.R uses the post-chimera ASVtable and normalizes dotted
  sample keys consistently (with mutation tests proving the fixture catches
  both regressions),
- usable_tree_file() rejects missing/empty tree paths.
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


def run_cmd(cmd, cwd=REPO, env=None):
    proc = subprocess.Popen(
        cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env
    )
    out, err = proc.communicate()
    return proc.returncode, out.decode("utf-8", "replace"), err.decode("utf-8", "replace")


def real_rscript():
    return os.environ.get("RSCRIPT") or shutil.which("Rscript")


def install_stub_dada2(tmp, rscript):
    pkg = os.path.join(tmp, "dada2_src", "dada2")
    lib = os.path.join(tmp, "dada2_lib")
    os.makedirs(os.path.join(pkg, "R"))
    os.makedirs(lib, exist_ok=True)
    with open(os.path.join(pkg, "DESCRIPTION"), "w") as fh:
        fh.write("Package: dada2\nVersion: 0.0.1\nTitle: Stub\nDescription: Stub\n"
                 "License: MIT\nAuthor: test\nMaintainer: test <test@example.com>\n")
    with open(os.path.join(pkg, "NAMESPACE"), "w") as fh:
        fh.write("export(getUniques)\n")
    with open(os.path.join(pkg, "R", "stub.R"), "w") as fh:
        fh.write(
            'getUniques <- function(object, collapse=TRUE, silence=FALSE) {\n'
            '  if (is.data.frame(object) && all(c("sequence", "abundance") %in% colnames(object))) {\n'
            '    u <- as.integer(object$abundance); names(u) <- object$sequence; return(u)\n'
            '  }\n'
            '  stop("stub getUniques: unrecognized object")\n'
            '}\n'
        )
    rbin = os.path.join(os.path.dirname(rscript), "R")
    if not (os.path.isfile(rbin) and os.access(rbin, os.X_OK)):
        rbin = shutil.which("R")
    if not rbin:
        raise AssertionError("R binary not found next to Rscript; cannot install stub dada2")
    rc, out, err = run_cmd([rbin, "CMD", "INSTALL", "--no-docs", "--no-byte-compile",
                            "-l", lib, pkg])
    if rc != 0:
        raise AssertionError("stub dada2 install failed:\n" + out + err)
    return lib


TRACK_FIXTURE_R = r'''
args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]
mode <- if (length(args) > 1) args[2] else "multi"
if (mode == "single") {
  ft <- data.frame(reads.in = 100, reads.out = 80,
                   ID = "sample.one.trimmed_1.trim.fastq.gz", stringsAsFactors = FALSE)
  write.table(ft, file = file.path(outdir, "sample.one.filter_stats.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  nms <- "sample.one_1.filt.fastq.gz"
  dadaFs <- data.frame(sequence = "A", abundance = 50)
  dadaRs <- data.frame(sequence = "A", abundance = 45)
  mergers <- data.frame(sequence = "A", abundance = 40, accept = TRUE)
  pre <- matrix(c(100, 0), nrow = 1, dimnames = list(nms, c("A", "C")))
  post <- matrix(c(20, 10), nrow = 1, dimnames = list(nms, c("A", "C")))
} else if (mode == "order") {
  # Natural filter-file sort order (S1, S10) differs from the ASV-table /
  # config order (S10, S1); labels must follow the reordered rows.
  ft1 <- data.frame(reads.in = 40, reads.out = 35,
                    ID = "S1.trimmed_1.trim.fastq.gz", stringsAsFactors = FALSE)
  ft10 <- data.frame(reads.in = 100, reads.out = 80,
                     ID = "S10.trimmed_1.trim.fastq.gz", stringsAsFactors = FALSE)
  write.table(ft1, file = file.path(outdir, "S1.filter_stats.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(ft10, file = file.path(outdir, "S10.filter_stats.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  nms <- c("S10_1.filt.fastq.gz", "S1_1.filt.fastq.gz")
  dadaFs <- lapply(c(75, 35), function(v) data.frame(sequence = "A", abundance = v))
  names(dadaFs) <- nms
  dadaRs <- lapply(c(72, 32), function(v) data.frame(sequence = "A", abundance = v))
  names(dadaRs) <- sub("_1\\.filt", "_2.filt", nms)
  mergers <- lapply(c(68, 28), function(v) data.frame(sequence = "A", abundance = v, accept = TRUE))
  names(mergers) <- nms
  pre <- matrix(c(90, 30, 40, 10), nrow = 2, byrow = TRUE,
                dimnames = list(nms, c("A", "C")))
  post <- matrix(c(50, 20, 20, 10), nrow = 2, byrow = TRUE,
                 dimnames = list(nms, c("A", "C")))
} else {
  ids <- c("sample.one.trimmed_1.trim.fastq.gz", "sample.two_1.fastq.gz",
           "S1.trimmed_1.trim.fastq.gz", "S10.trimmed_1.trim.fastq.gz")
  files <- c("a_sample.one.filter_stats.tsv", "b_sample.two.filter_stats.tsv",
             "c_S1.filter_stats.tsv", "d_S10.filter_stats.tsv")
  ins <- c(100, 110, 30, 40)
  outs <- c(80, 90, 25, 35)
  for (i in seq_along(ids)) {
    ft <- data.frame(reads.in = ins[i], reads.out = outs[i], ID = ids[i],
                     stringsAsFactors = FALSE)
    write.table(ft, file = file.path(outdir, files[i]), sep = "\t",
                row.names = FALSE, quote = FALSE)
  }
  nms <- c("sample.one_1.filt.fastq.gz", "sample.two_1.filt.fastq.gz",
           "S1_1.filt.fastq.gz", "S10_1.filt.fastq.gz")
  dadaFs <- lapply(c(95, 105, 28, 38), function(v) data.frame(sequence = "A", abundance = v))
  names(dadaFs) <- nms
  dadaRs <- lapply(c(92, 102, 27, 36), function(v) data.frame(sequence = "A", abundance = v))
  names(dadaRs) <- sub("_1\\.filt", "_2.filt", nms)
  mergers <- lapply(c(88, 98, 26, 34), function(v) data.frame(sequence = "A", abundance = v, accept = TRUE))
  names(mergers) <- nms
  pre <- matrix(c(60, 40, 70, 50, 20, 10, 25, 15), nrow = 4, byrow = TRUE,
                dimnames = list(nms, c("A", "C")))
  post <- matrix(c(25, 15, 35, 25, 5, 5, 10, 10), nrow = 4, byrow = TRUE,
                 dimnames = list(nms, c("A", "C")))
}
saveRDS(dadaFs, file.path(outdir, "1_1.dada.rds"))
saveRDS(dadaRs, file.path(outdir, "1_2.dada.rds"))
saveRDS(mergers, file.path(outdir, "1.mergers.rds"))
saveRDS(pre, file.path(outdir, "1.seqtab.rds"))
saveRDS(post, file.path(outdir, "1.ASVtable.rds"))
'''


class AuditFixTests(unittest.TestCase):
    def setUp(self):
        self.rscript = real_rscript()
        if not self.rscript:
            self.skipTest("Rscript not installed; executed R audit-fix tests skipped")

    def test_add_full_sequence_r_mapping(self):
        tmp = tempfile.mkdtemp(prefix="oxo-map-its-")
        try:
            tax = os.path.join(tmp, "ASV_ITS_tax.tsv")
            with open(tax, "w") as fh:
                fh.write(
                    "ASV_ID\tDomain\tKingdom\tSpecies\tSpecies_exact\tconfidence\tsequence\n"
                    "ASV_1\tBacteria\tFirmicutes\tSpecies one\t\t99\tITS1\n"
                    "ASV_2\tBacteria\t\t\t\t98\tITS2\n"
                )
            fasta = os.path.join(tmp, "ASV_seqs.fasta")
            with open(fasta, "w") as fh:
                fh.write(">ASV_2\nFULL2\n>ASV_1\nFULL1\n>ASV_3\nFULL3\n")
            out = os.path.join(tmp, "mapped.tsv")
            rc, so, se = run_cmd([
                self.rscript, os.path.join(REPO, "scripts",
                                           "add_full_sequence_to_taxfile.R"),
                tax, fasta, out,
            ])
            self.assertEqual(rc, 0, se)
            with open(out) as fh:
                rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
            self.assertEqual(rows[0], ["ASV_ID", "Domain", "Kingdom", "Species",
                                       "Species_exact", "confidence", "sequence"])
            self.assertEqual([r[0] for r in rows[1:]], ["ASV_1", "ASV_2", "ASV_3"])
            by_id = {r[0]: r for r in rows[1:]}
            self.assertEqual(by_id["ASV_1"][1], "Bacteria")
            self.assertEqual(by_id["ASV_1"][3], "Species one")
            self.assertEqual(by_id["ASV_1"][4], "")
            self.assertEqual(by_id["ASV_1"][6], "FULL1")
            self.assertEqual(by_id["ASV_2"][2], "")
            self.assertEqual(by_id["ASV_2"][6], "FULL2")
            self.assertEqual(by_id["ASV_3"][1], "")
            self.assertEqual(by_id["ASV_3"][6], "FULL3")

            bad_fasta = os.path.join(tmp, "bad.fasta")
            with open(bad_fasta, "w") as fh:
                fh.write(">ASV_1\nFULL1\n")
            rc, so, se = run_cmd([
                self.rscript, os.path.join(REPO, "scripts",
                                           "add_full_sequence_to_taxfile.R"),
                tax, bad_fasta, os.path.join(tmp, "bad.tsv"),
            ])
            self.assertNotEqual(rc, 0)
            self.assertIn("absent from the full ASV FASTA", se)
        finally:
            shutil.rmtree(tmp)

    def _run_track(self, tmp, builder_out, tag, script_dir=None, env=None):
        lib = os.path.join(tmp, "dada2_lib")
        if env is None:
            env = dict(os.environ)
            env["R_LIBS"] = lib
        stats_out = os.path.join(tmp, "stats-%s.tsv" % tag)
        filter_files = sorted(
            os.path.join(builder_out, n) for n in os.listdir(builder_out)
            if n.endswith(".filter_stats.tsv")
        )
        args = [
            "1", stats_out,
            os.path.join(builder_out, "1_1.dada.rds"),
            os.path.join(builder_out, "1_2.dada.rds"),
            os.path.join(builder_out, "1.mergers.rds"),
            os.path.join(builder_out, "1.seqtab.rds"),
            os.path.join(builder_out, "1.ASVtable.rds"),
        ] + filter_files
        script = os.path.join(script_dir or os.path.join(REPO, "scripts"),
                              "dada2_track_stats.R")
        rc, so, se = run_cmd([self.rscript, script] + args, env=env)
        return rc, so, se, stats_out

    def test_dada2_track_stats_post_chimera_and_dotted_names(self):
        tmp = tempfile.mkdtemp(prefix="oxo-track-")
        try:
            install_stub_dada2(tmp, self.rscript)
            fixture_r = os.path.join(tmp, "build_fixture.R")
            with open(fixture_r, "w") as fh:
                fh.write(TRACK_FIXTURE_R)
            base = os.path.join(tmp, "base")
            os.makedirs(base)
            rc, so, se = run_cmd([self.rscript, fixture_r, base])
            self.assertEqual(rc, 0, se)

            # rule must consume the post-chimera ASVtable, not the seqtab
            rules = harness.load_rules()
            stats_inputs = rules["dada2_stats"]["input"]
            self.assertTrue(any(i.endswith(".ASVtable.rds") for i in stats_inputs),
                            stats_inputs)
            self.assertFalse(any(i.endswith(".seqtab.rds") for i in stats_inputs),
                             stats_inputs)

            rc, so, se, stats_out = self._run_track(tmp, base, "good")
            self.assertEqual(rc, 0, se)
            with open(stats_out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual([r["sample"] for r in rows],
                             ["sample.one", "sample.two", "S1", "S10"])
            self.assertEqual([r["nonchim"] for r in rows], ["40", "60", "10", "20"])
            self.assertEqual([r["denoisedF"] for r in rows], ["95", "105", "28", "38"])
            self.assertEqual([r["denoisedR"] for r in rows], ["92", "102", "27", "36"])
            self.assertEqual([r["denoisedPairs"] for r in rows], ["88", "98", "26", "34"])
            self.assertEqual([r["merged"] for r in rows], ["88", "98", "26", "34"])
            self.assertEqual([r["DADA2_input"] for r in rows], ["100", "110", "30", "40"])
            self.assertEqual([r["filtered"] for r in rows], ["80", "90", "25", "35"])
            for r in rows:
                self.assertNotIn("", r.values())

            # mutation 1: reverting the input selection to the pre-chimera
            # seqtab must be caught by the fixture (pre/post sums differ)
            mut1 = os.path.join(tmp, "mut1")
            os.makedirs(mut1)
            shutil.copy(os.path.join(REPO, "scripts", "dada2_stats_helpers.R"), mut1)
            with open(os.path.join(REPO, "scripts", "dada2_track_stats.R")) as fh:
                src = fh.read()
            mutated = src.replace('pick_one("\\\\.ASVtable\\\\.rds$"',
                                  'pick_one("\\\\.seqtab\\\\.rds$"')
            self.assertNotEqual(mutated, src)
            with open(os.path.join(mut1, "dada2_track_stats.R"), "w") as fh:
                fh.write(mutated)
            rc, so, se, stats_out = self._run_track(tmp, base, "mut1", script_dir=mut1)
            self.assertEqual(rc, 0, se)
            with open(stats_out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual([r["nonchim"] for r in rows], ["100", "120", "30", "40"],
                             "mutation did not change nonchim to pre-chimera sums")

            # mutation 2: restoring dot-truncating key normalization must fail
            mut2 = os.path.join(tmp, "mut2")
            os.makedirs(mut2)
            with open(os.path.join(mut2, "dada2_stats_helpers.R"), "w") as fh:
                fh.write(
                    'normalize_sample_key <- function(x) {\n'
                    '  sub(pattern = "(.*?)\\\\..*$", replacement = "\\\\1",\n'
                    '      sub(pattern = "_1.fastq.gz$", replacement = "",\n'
                    '          basename(as.character(x))))\n'
                    '}\n'
                )
            with open(os.path.join(REPO, "scripts", "dada2_track_stats.R")) as fh:
                src = fh.read()
            with open(os.path.join(mut2, "dada2_track_stats.R"), "w") as fh:
                fh.write(src)
            rc, so, se, stats_out = self._run_track(tmp, base, "mut2", script_dir=mut2)
            self.assertNotEqual(rc, 0, "dot-truncating key mutation was not detected")

            # single-sample branch: dotted name preserved and post-chimera total
            single = os.path.join(tmp, "single")
            os.makedirs(single)
            rc, so, se = run_cmd([self.rscript, fixture_r, single, "single"])
            self.assertEqual(rc, 0, se)
            rc, so, se, stats_out = self._run_track(tmp, single, "single")
            self.assertEqual(rc, 0, se)
            with open(stats_out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["sample"], "sample.one")
            self.assertEqual(rows[0]["nonchim"], "30")
            self.assertEqual(rows[0]["denoisedF"], "50")
            self.assertEqual(rows[0]["merged"], "40")

            # differing sort orders: filter-stats files sort S1,S10 while
            # the ASV table/config order is S10,S1. Labels and counts must
            # stay attached to the right sample in the reordered rows.
            order_dir = os.path.join(tmp, "order")
            os.makedirs(order_dir)
            rc, so, se = run_cmd([self.rscript, fixture_r, order_dir, "order"])
            self.assertEqual(rc, 0, se)
            rc, so, se, stats_out = self._run_track(tmp, order_dir, "order")
            self.assertEqual(rc, 0, se)
            with open(stats_out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual([r["sample"] for r in rows], ["S1", "S10"])
            self.assertEqual([r["DADA2_input"] for r in rows], ["40", "100"])
            self.assertEqual([r["filtered"] for r in rows], ["35", "80"])
            self.assertEqual([r["denoisedF"] for r in rows], ["35", "75"])
            self.assertEqual([r["denoisedR"] for r in rows], ["32", "72"])
            self.assertEqual([r["denoisedPairs"] for r in rows], ["28", "68"])
            self.assertEqual([r["merged"] for r in rows], ["28", "68"])
            self.assertEqual([r["nonchim"] for r in rows], ["30", "70"])

            # mutation: labelling with sample_keys (ASVtable order) instead
            # of the reordered track rows must be caught by this fixture.
            mut3 = os.path.join(tmp, "mut3")
            os.makedirs(mut3)
            shutil.copy(os.path.join(REPO, "scripts", "dada2_stats_helpers.R"), mut3)
            with open(os.path.join(REPO, "scripts", "dada2_track_stats.R")) as fh:
                src = fh.read()
            old_line = "track <- cbind(sample = rownames(track), track)"
            new_line = "track <- cbind(sample = sample_keys, track)"
            mutated = src.replace(old_line, new_line)
            self.assertNotEqual(mutated, src)
            with open(os.path.join(mut3, "dada2_track_stats.R"), "w") as fh:
                fh.write(mutated)
            rc, so, se, stats_out = self._run_track(tmp, order_dir, "mut3", script_dir=mut3)
            self.assertEqual(rc, 0, se)
            with open(stats_out) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual([r["sample"] for r in rows], ["S10", "S1"])
            self.assertEqual(rows[0]["sample"], "S10")
            self.assertEqual(rows[0]["nonchim"], "30",
                             "mutation did not mislabel S1's counts as S10")
        finally:
            shutil.rmtree(tmp)

    def test_usable_tree_file_helper(self):
        tmp = tempfile.mkdtemp(prefix="oxo-tree-guard-")
        try:
            empty = os.path.join(tmp, "empty.tree")
            open(empty, "w").close()
            ok = os.path.join(tmp, "ok.tree")
            with open(ok, "w") as fh:
                fh.write("(A,B);\n")
            missing = os.path.join(tmp, "missing.tree")
            script = os.path.join(tmp, "tree_test.R")
            with open(script, "w") as fh:
                fh.write(
                    'source("%s/scripts/rank_columns.R")\n'
                    'stopifnot(!usable_tree_file("%s"))\n'
                    'stopifnot(!usable_tree_file("%s"))\n'
                    'stopifnot(usable_tree_file("%s"))\n'
                    'stopifnot(!usable_tree_file("%s"))\n'
                    'cat("TREE_GUARD_OK\\n")\n'
                    % (REPO, missing, empty, ok, tmp)
                )
            rc, so, se = run_cmd([self.rscript, script])
            self.assertEqual(rc, 0, se)
            self.assertIn("TREE_GUARD_OK", so)
            for script_name in ("phyloseq.R", "treesummarizedexperiment.R"):
                with open(os.path.join(REPO, "scripts", script_name)) as fh:
                    src = fh.read()
                self.assertIn("usable_tree_file(tree)", src)
                self.assertNotIn("if (file.exists(tree))", src)
            rules = harness.load_rules()
            for name in ("phyloseq_kraken2", "phyloseq_sintax",
                         "phyloseq_vsearch_lca", "tse_kraken2", "tse_sintax",
                         "tse_vsearch_lca"):
                self.assertNotIn("/dev/null tree.newick", rules[name]["shell"], name)
                self.assertIn("none.tree", rules[name]["shell"], name)
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
