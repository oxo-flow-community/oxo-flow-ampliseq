#!/usr/bin/env python3
"""Executed tests for ampliseq workflow rule shells (core branches).

Runs the real shell bodies extracted from main.oxoflow in a fresh scratch
directory with boundary stubs for cutadapt / python3 / Rscript.  Covers:
- readthrough trunclen=0 placeholders and filtntrim/cutadapt branches,
- explicit current-sample inputs for dada2_denoising (stale file excluded),
- summary_report truncation args and expand_inputs handling,
- failure/stale cleanup assertions.
"""
import copy
import gzip
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import rule_harness as harness  # noqa: E402


def revcomp(seq):
    comp = {"A": "T", "T": "A", "U": "A", "G": "C", "C": "G",
            "Y": "R", "R": "Y", "S": "S", "W": "W", "K": "M", "M": "K",
            "B": "V", "D": "H", "H": "D", "V": "B", "N": "N"}
    return "".join(comp.get(b, "X") for b in seq.upper()[::-1])


class RuleShellTests(unittest.TestCase):
    def setUp(self):
        self.cfg = harness.parse_config()
        self.rules = harness.load_rules()

    def _cfg(self, **overrides):
        cfg = copy.deepcopy(self.cfg)
        cfg.update(overrides)
        return cfg

    def run_rule(self, name, cfg=None, instance=None, contents=None, fail_cmd=None,
                 extra_env=None, workspace_files=None, workspace_symlinks=None):
        cfg = cfg or self.cfg
        rule = self.rules[name]
        sample = instance.get("sample") if instance else None
        region = instance.get("region") if instance else None
        shell, inputs, outputs = harness.render_rule(rule, cfg, sample=sample, region=region)
        root = harness.new_workspace()
        self.addCleanup(shutil.rmtree, root)
        for path, data in (workspace_files or {}).items():
            full = os.path.join(root, path)
            os.makedirs(os.path.dirname(full), exist_ok=True)
            if isinstance(data, bytes):
                with open(full, "wb") as fh:
                    fh.write(data)
            else:
                with open(full, "w") as fh:
                    fh.write(data)
        for path, target in (workspace_symlinks or {}).items():
            full = os.path.join(root, path)
            os.makedirs(os.path.dirname(full), exist_ok=True)
            os.symlink(target, full)
        harness.create_inputs(root, inputs, contents)
        log_path = os.path.join(root, "stub.log")
        open(log_path, "w").close()
        rc, out, err = harness.run_shell(
            shell, root, log_path=log_path, fail_cmd=fail_cmd, extra_env=extra_env
        )
        with open(log_path) as fh:
            log = fh.read()
        return {
            "root": root, "shell": shell, "inputs": inputs, "outputs": outputs,
            "rc": rc, "out": out, "err": err, "log": log,
        }

    def read_output(self, res, rel):
        with open(os.path.join(res["root"], rel)) as fh:
            return fh.read()

    def test_readthrough_trunclen_and_filtntrim(self):
        rt_cfg = self._cfg(
            illumina_pe_readthrough=True,
            primer_fwd="GTGCCAGCMGCCGCGGTAA",
            primer_rev="GGACTACNVGGGTWTCTAAT",
        )
        for name, input_path in (
            ("trunclen_fw", "intermediates/dada2/QC/FW_qual_stats.tsv"),
            ("trunclen_rv", "intermediates/dada2/QC/RV_qual_stats.tsv"),
        ):
            res = self.run_rule(name, cfg=rt_cfg)
            self.assertEqual(res["rc"], 0, res["err"])
            self.assertEqual(self.read_output(res, res["outputs"][0]).strip(), "0")
            self.assertEqual(res["log"].strip(), "")
            # default path still computes a value
            res2 = self.run_rule(name, cfg=self.cfg)
            self.assertEqual(res2["rc"], 0, res2["err"])
            self.assertEqual(self.read_output(res2, res2["outputs"][0]).strip(), "123")
            self.assertIn("python3 scripts/trunclen.py", res2["log"])
            # failure removes pre-existing stale output in the SAME workspace
            stale_rel = res2["outputs"][0]
            res3 = self.run_rule(name, cfg=self.cfg, fail_cmd="trunclen.py",
                                 workspace_files={stale_rel: "999\n"})
            self.assertNotEqual(res3["rc"], 0)
            self.assertFalse(os.path.exists(os.path.join(res3["root"], stale_rel)))

        # filtntrim consumes declared trunclen inputs and forces 0 on readthrough
        contents = {
            "intermediates/dada2/trunclenf.txt": "253\n",
            "intermediates/dada2/trunclenr.txt": "150\n",
        }
        res = self.run_rule("dada2_filtntrim", instance={"sample": "S1"}, contents=contents)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn(" 253 150 ", res["log"])
        # non-zero stale inputs must still be forced to 0 in readthrough mode
        res = self.run_rule("dada2_filtntrim", cfg=rt_cfg, instance={"sample": "S1"},
                            contents=contents)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn(" 0 0 ", res["log"])
        bad_contents = {
            "intermediates/dada2/trunclenf.txt": "abc\n",
            "intermediates/dada2/trunclenr.txt": "150\n",
        }
        res = self.run_rule("dada2_filtntrim", instance={"sample": "S1"}, contents=bad_contents)
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("non-numeric trunclen", res["err"])

    def test_cutadapt_readthrough_branch(self):
        rt_cfg = self._cfg(
            illumina_pe_readthrough=True,
            primer_fwd="GTGCCAGCMGCCGCGGTAA",
            primer_rev="GGACTACNVGGGTWTCTAAT",
        )
        res = self.run_rule("cutadapt", cfg=rt_cfg, instance={"sample": "S1"})
        self.assertEqual(res["rc"], 0, res["err"])
        lines = [l for l in res["log"].splitlines() if l.startswith("cutadapt ")]
        self.assertEqual(len(lines), 2, lines)
        self.assertIn("--discard-untrimmed", lines[0])
        self.assertIn("-g GTGCCAGCMGCCGCGGTAA", lines[0])
        self.assertNotIn("--discard-untrimmed", lines[1])
        self.assertIn("-a " + revcomp("GGACTACNVGGGTWTCTAAT"), lines[1])
        self.assertIn("-A " + revcomp("GTGCCAGCMGCCGCGGTAA"), lines[1])
        for rel in res["outputs"]:
            self.assertTrue(os.path.exists(os.path.join(res["root"], rel)), rel)
        self.assertIn("CUTADAPT-OUT", self.read_output(res, res["outputs"][0]))

        # default (no primers): no --discard-untrimmed, one cutadapt pass
        res = self.run_rule("cutadapt", cfg=self.cfg, instance={"sample": "S1"})
        self.assertEqual(res["rc"], 0, res["err"])
        lines = [l for l in res["log"].splitlines() if l.startswith("cutadapt ")]
        self.assertEqual(len(lines), 1)
        self.assertNotIn("--discard-untrimmed", lines[0])

        # readthrough with empty primers fails closed before running cutadapt
        res = self.run_rule("cutadapt", cfg=self._cfg(illumina_pe_readthrough=True),
                            instance={"sample": "S1"})
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("requires non-empty primer_fwd", res["err"])
        self.assertNotIn("cutadapt ", res["log"])

    def test_denoising_explicit_inputs_and_consensus_args(self):
        res = self.run_rule("dada2_denoising")
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertNotIn("*_1.filt.fastq.gz", res["shell"])
        rlines = [l for l in res["log"].splitlines() if l.startswith("Rscript ")]
        self.assertEqual(len(rlines), 1)
        rline = rlines[0]
        for cur in ("S1_1.filt.fastq.gz", "S1_2.filt.fastq.gz",
                    "S2_1.filt.fastq.gz", "S2_2.filt.fastq.gz"):
            self.assertIn(cur, rline)
        self.assertNotIn("S9_", rline)
        self.assertNotIn("fixtures", rline)
        self.assertIn(" merge pooled ", rline)

        consensus = self._cfg(mergepairs_strategy="consensus", seed=777)
        res = self.run_rule("dada2_denoising", cfg=consensus)
        self.assertEqual(res["rc"], 0, res["err"])
        rline = [l for l in res["log"].splitlines() if l.startswith("Rscript ")][0]
        self.assertIn(" 777 Auto 10 consensus pooled 1 -2 -4 12 0 0.001 ", rline)

        # stale sibling file present on disk must not be passed by the shell
        res = self.run_rule("dada2_denoising", workspace_files={
            "intermediates/dada2/S9_1.filt.fastq.gz": "stale",
            "intermediates/dada2/S9_2.filt.fastq.gz": "stale",
        })
        rline = [l for l in res["log"].splitlines() if l.startswith("Rscript ")][0]
        self.assertNotIn("S9_", rline)

    def test_summary_report_readthrough_and_args_input(self):
        contents = {
            "results/dada2/args/S1.filterAndTrim.args.txt": "ARGS_S1\n",
            "results/dada2/args/S2.filterAndTrim.args.txt": "ARGS_S2\n",
            "results/dada2/ASV_seqs.fasta": ">A1\nACGT\n",
        }
        trunclen_files = {
            "intermediates/dada2/trunclenf.txt": "253\n",
            "intermediates/dada2/trunclenr.txt": "150\n",
        }
        rstdin = os.path.join(tempfile.mkdtemp(prefix="oxo-rstdin-"), "stdin.txt")
        self.addCleanup(lambda: shutil.rmtree(os.path.dirname(rstdin), ignore_errors=True))
        res = self.run_rule("summary_report", contents=contents,
                            workspace_files=trunclen_files,
                            extra_env={"STUB_RSTDIN": rstdin})
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertTrue(os.path.exists(os.path.join(res["root"], res["outputs"][0])))
        with open(rstdin) as fh:
            body = fh.read()
        self.assertIn("trunclenf='253'", body)
        self.assertIn("trunclenr='150'", body)
        self.assertIn("trunc_qmin=25", body)
        args_copied = self.read_output(res, "work/summary_report/filterAndTrim.args.txt")
        self.assertEqual(args_copied, "ARGS_S1\n")
        self.assertNotIn("{input", res["shell"])

        # readthrough: truncation params are reported as null, not auto values
        rt_cfg = self._cfg(illumina_pe_readthrough=True)
        rt_files = {
            "intermediates/dada2/trunclenf.txt": "0\n",
            "intermediates/dada2/trunclenr.txt": "0\n",
        }
        os.remove(rstdin)
        res_rt = self.run_rule("summary_report", cfg=rt_cfg, contents=contents,
                               workspace_files=rt_files,
                               extra_env={"STUB_RSTDIN": rstdin})
        self.assertEqual(res_rt["rc"], 0, res_rt["err"])
        with open(rstdin) as fh:
            body = fh.read()
        self.assertIn("trunclenf='null'", body)
        self.assertIn("trunclenr='null'", body)
        self.assertNotIn("trunc_qmin=", body)

        # failure removes stale report output and fails closed
        res_fail = self.run_rule(
            "summary_report", contents=contents, fail_cmd="Rscript",
            workspace_files={"results/summary_report/summary_report.html": "STALE\n"},
        )
        self.assertNotEqual(res_fail["rc"], 0)
        self.assertFalse(os.path.exists(os.path.join(res_fail["root"], res_fail["outputs"][0])))

    def test_rename_raw_data_files_atomic_and_strict(self):
        raw_cfg = self._cfg(raw_dir="rawdata")
        contents = {
            "rawdata/S1_R1.fastq.gz": "R1-DATA\n",
            "rawdata/S1_R2.fastq.gz": "R2-DATA\n",
        }
        res = self.run_rule(
            "rename_raw_data_files", cfg=raw_cfg, instance={"sample": "S1"}, contents=contents,
            workspace_files={"intermediates/renamed/S1_1.fastq.gz": "STALE-REGULAR\n"},
            workspace_symlinks={"intermediates/renamed/S1_2.fastq.gz": "../nonexistent-stale-target"},
        )
        self.assertEqual(res["rc"], 0, res["err"])
        for rel, src_rel, expected in (
            ("intermediates/renamed/S1_1.fastq.gz", "rawdata/S1_R1.fastq.gz", "R1-DATA\n"),
            ("intermediates/renamed/S1_2.fastq.gz", "rawdata/S1_R2.fastq.gz", "R2-DATA\n"),
        ):
            out = os.path.join(res["root"], rel)
            src = os.path.realpath(os.path.join(res["root"], src_rel))
            self.assertTrue(os.path.islink(out), rel)
            self.assertTrue(os.path.isabs(os.readlink(out)), rel)
            self.assertEqual(os.path.realpath(out), src, rel)
            with open(out) as fh:
                self.assertEqual(fh.read(), expected)

        # missing raw input: strict failure and stale outputs removed
        cfg = self._cfg(raw_dir="rawdata")
        shell, inputs, outputs = harness.render_rule(
            self.rules["rename_raw_data_files"], cfg, sample="S1")
        root = harness.new_workspace()
        self.addCleanup(shutil.rmtree, root)
        os.makedirs(os.path.join(root, "rawdata"), exist_ok=True)
        with open(os.path.join(root, "rawdata", "S1_R1.fastq.gz"), "w") as fh:
            fh.write("R1\n")
        os.makedirs(os.path.join(root, "intermediates", "renamed"), exist_ok=True)
        stale = os.path.join(root, outputs[0])
        with open(stale, "w") as fh:
            fh.write("STALE\n")
        rc, out, err = harness.run_shell(shell, root)
        self.assertNotEqual(rc, 0)
        self.assertIn("raw input missing", err)
        self.assertFalse(os.path.exists(stale))

    def test_filter_len_itsx_strict_scratch_and_stale_cleanup(self):
        scratch = tempfile.mkdtemp(prefix="oxo-tmpdir-filter-")
        self.addCleanup(shutil.rmtree, scratch)
        res = self.run_rule(
            "filter_len_itsx", extra_env={"TMPDIR": scratch},
            workspace_files={
                "work/filter_len_itsx/ASV_seqs.len.fasta": "STALE\n",
                "intermediates/dada2/ASV_ITS_seqs.len.fasta": "STALE\n",
                "results/itsx/ASV_len_orig.tsv": "STALE\n",
            },
        )
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertEqual(os.listdir(scratch), [], "scratch dir not cleaned up")
        self.assertIn(">ASV_1", self.read_output(res, res["outputs"][0]))
        self.assertNotIn("STALE", self.read_output(res, res["outputs"][0]))
        self.assertIn("scripts/filter_len.R", res["log"])
        for rel in res["outputs"]:
            self.assertGreater(os.path.getsize(os.path.join(res["root"], rel)), 0, rel)

        res_fail = self.run_rule(
            "filter_len_itsx", extra_env={"TMPDIR": scratch}, fail_cmd="filter_len.R",
            workspace_files={res["outputs"][0]: "STALE\n", res["outputs"][1]: "STALE\n"},
        )
        self.assertNotEqual(res_fail["rc"], 0)
        for rel in res_fail["outputs"]:
            self.assertFalse(os.path.exists(os.path.join(res_fail["root"], rel)), rel)
        self.assertEqual(os.listdir(scratch), [])

    def test_format_taxonomy_strict_scratch_and_stale_cleanup(self):
        scratch = tempfile.mkdtemp(prefix="oxo-tmpdir-format-")
        self.addCleanup(shutil.rmtree, scratch)
        assign_gz = gzip.compress(
            b">ASV1;d__Bacteria;p__Firmicutes;c__Bacilli;o__Order\nACGT\n")
        species_gz = gzip.compress(b">ASV1 Bacillus subtilis\nACGT\n")
        contents = {
            "intermediates/dada2/db/64711203.fna.gz": assign_gz,
            "intermediates/dada2/db/64711218.fna.gz": species_gz,
        }
        res = self.run_rule(
            "format_taxonomy", extra_env={"TMPDIR": scratch}, contents=contents,
            workspace_files={
                "work/format_taxonomy/assignTaxonomy.fna": "STALE\n",
                "intermediates/dada2/assignTaxonomy.fna": "STALE\n",
            },
        )
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertEqual(os.listdir(scratch), [], "scratch dir not cleaned up")
        self.assertIn("d__Bacteria", self.read_output(res, res["outputs"][0]))
        self.assertIn("Bacillus subtilis", self.read_output(res, res["outputs"][1]))
        meta = self.read_output(res, res["outputs"][2])
        self.assertIn("--dada_ref_taxonomy: sbdi-gtdb=R11-RS232-1", meta)
        self.assertIn("Title: SBDI-GTDB", meta)
        self.assertIn("Citation: Lundin D", meta)
        self.assertIn("All entries: file:", meta)

        bad = self.run_rule(
            "format_taxonomy", extra_env={"TMPDIR": scratch},
            contents={
                "intermediates/dada2/db/64711203.fna.gz": "not-gzip\n",
                "intermediates/dada2/db/64711218.fna.gz": "not-gzip\n",
            },
            workspace_files={
                "results/dada2/ref_taxonomy.sbdi-gtdb_R11-RS232-1.txt": "STALE\n",
            },
        )
        self.assertNotEqual(bad["rc"], 0)
        for rel in bad["outputs"]:
            self.assertFalse(os.path.exists(os.path.join(bad["root"], rel)), rel)
        self.assertEqual(os.listdir(scratch), [])

        # truncated gzip input fails the inner integrity check and rule trap
        trunc = self.run_rule(
            "format_taxonomy", extra_env={"TMPDIR": scratch},
            contents={
                "intermediates/dada2/db/64711203.fna.gz": assign_gz[:-4],
                "intermediates/dada2/db/64711218.fna.gz": species_gz,
            },
            workspace_files={
                "intermediates/dada2/assignTaxonomy.fna": "STALE\n",
            },
        )
        self.assertNotEqual(trunc["rc"], 0)
        self.assertIn("corrupt or truncated gzip", trunc["err"])
        for rel in trunc["outputs"]:
            self.assertFalse(os.path.exists(os.path.join(trunc["root"], rel)), rel)
        self.assertEqual(os.listdir(scratch), [])

    def test_multiqc_strict_scratch_and_stale_cleanup(self):
        scratch = tempfile.mkdtemp(prefix="oxo-tmpdir-multiqc-")
        self.addCleanup(shutil.rmtree, scratch)
        res = self.run_rule(
            "multiqc", extra_env={"TMPDIR": scratch},
            workspace_files={
                "results/multiqc/multiqc_report.html": "STALE\n",
                "results/multiqc/multiqc_data/old.txt": "OLD\n",
                "results/multiqc/multiqc_data/multiqc_data/nested.txt": "OLD\n",
                "results/multiqc/multiqc_plots/old.svg": "OLD\n",
                "work/multiqc/multiqc_report.html": "STALE\n",
            },
        )
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertEqual(os.listdir(scratch), [], "scratch dir not cleaned up")
        self.assertIn("<html>STUB", self.read_output(res, res["outputs"][0]))
        self.assertTrue(os.path.isfile(os.path.join(
            res["root"], "results/multiqc/multiqc_data", "multiqc_data.json")))
        self.assertFalse(os.path.exists(os.path.join(
            res["root"], "results/multiqc/multiqc_data/old.txt")))
        self.assertFalse(os.path.exists(os.path.join(
            res["root"], "results/multiqc/multiqc_data/multiqc_data")))
        self.assertTrue(os.path.isfile(os.path.join(
            res["root"], "results/multiqc/multiqc_plots", "stub.svg")))
        self.assertFalse(os.path.exists(os.path.join(
            res["root"], "results/multiqc/multiqc_plots/old.svg")))
        self.assertIn("multiqc --force --config multiqc_config.yml .", res["log"])

        res_fail = self.run_rule(
            "multiqc", extra_env={"TMPDIR": scratch}, fail_cmd="multiqc",
            workspace_files={
                "results/multiqc/multiqc_report.html": "STALE\n",
                "results/multiqc/multiqc_data/old.txt": "OLD\n",
                "results/multiqc/multiqc_plots/old.svg": "OLD\n",
            },
        )
        self.assertNotEqual(res_fail["rc"], 0)
        for rel in ("results/multiqc/multiqc_report.html",
                    "results/multiqc/multiqc_data",
                    "results/multiqc/multiqc_plots"):
            self.assertFalse(os.path.exists(os.path.join(res_fail["root"], rel)), rel)
        self.assertEqual(os.listdir(scratch), [])

    def test_phyloseq_tse_no_tree_fallback(self):
        names = [
            "phyloseq_kraken2", "phyloseq_sintax", "phyloseq_vsearch_lca",
            "tse_kraken2", "tse_sintax", "tse_vsearch_lca",
        ]
        for name in names:
            with self.subTest(rule=name, case="no-tree"):
                res = self.run_rule(name)
                self.assertEqual(res["rc"], 0, res["err"])
                self.assertIn(" none.tree", res["log"])
                self.assertNotIn("tree.newick", res["log"])
                self.assertFalse(os.path.exists(os.path.join(
                    res["root"], "work", name, "tree.newick")))
                self.assertTrue(os.path.isfile(os.path.join(res["root"], res["outputs"][0])))
            with self.subTest(rule=name, case="tree-present"):
                res = self.run_rule(
                    name, workspace_files={"intermediates/pplace/grafted.newick": "(A,B);\n"})
                self.assertEqual(res["rc"], 0, res["err"])
                self.assertIn(" tree.newick", res["log"])
                self.assertNotIn(" none.tree", res["log"])
            with self.subTest(rule=name, case="empty-tree-file"):
                res = self.run_rule(
                    name, workspace_files={"intermediates/pplace/grafted.newick": ""})
                self.assertEqual(res["rc"], 0, res["err"])
                self.assertIn(" none.tree", res["log"])

    def test_its_taxonomy_rule_uses_r_mapping(self):
        cfg = self._cfg(cut_its="full", dada_assign_chunksize=1)
        contents = {
            "intermediates/dada2/ASV_ITS_seqs.len.fasta": ">ASV_1\nITS1\n>ASV_2\nITS2\n",
            "results/dada2/ASV_seqs.fasta": ">ASV_1\nFULL1\n>ASV_2\nFULL2\n>ASV_3\nFULL3\n",
            "intermediates/dada2/assignTaxonomy.fna": ">db\nACGT\n",
            "intermediates/dada2/addSpecies.fna": ">db\nACGT\n",
        }
        res = self.run_rule("dada2_taxonomy_its", cfg=cfg, contents=contents)
        self.assertEqual(res["rc"], 0, res["err"] + res["out"])
        self.assertIn("trap cleanup EXIT", res["shell"])
        self.assertNotIn("python3", res["log"])
        self.assertEqual(res["log"].count("add_full_sequence_to_taxfile.R"), 2)
        for rel in res["outputs"]:
            self.assertTrue(os.path.isfile(os.path.join(res["root"], rel)), rel)
            self.assertGreater(os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
        tax_path = os.path.join(res["root"], res["outputs"][0])
        with open(tax_path) as fh:
            rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
        self.assertEqual(len(rows), 4)  # header + 3 full ASVs
        self.assertEqual(sorted(r[0] for r in rows[1:]), ["ASV_1", "ASV_2", "ASV_3"])
        seq_col = rows[0].index("sequence")
        by_id = {r[0]: r[seq_col] for r in rows[1:]}
        self.assertEqual(by_id["ASV_1"], "FULL1")
        self.assertEqual(by_id["ASV_2"], "FULL2")
        self.assertEqual(by_id["ASV_3"], "FULL3")

        res_fail = self.run_rule(
            "dada2_taxonomy_its", cfg=cfg, contents=contents,
            fail_cmd="add_full_sequence_to_taxfile.R",
            workspace_files={res["outputs"][0]: "STALE\n"},
        )
        self.assertNotEqual(res_fail["rc"], 0)
        for rel in res_fail["outputs"]:
            self.assertFalse(os.path.exists(os.path.join(res_fail["root"], rel)), rel)


if __name__ == "__main__":
    unittest.main()
