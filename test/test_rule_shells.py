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
                 extra_env=None, workspace_files=None, workspace_symlinks=None,
                 rule_override=None):
        cfg = cfg or self.cfg
        rule = rule_override if rule_override is not None else self.rules[name]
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
            scratch_name = "trunclen_fw" if name == "trunclen_fw" else "trunclen_rv"
            self.assertFalse(os.path.isdir(os.path.join(
                res3["root"], "work", scratch_name)), scratch_name)
            # Mutation: dropping the EXIT trap leaves the scratch file/dir.
            mutated = copy.deepcopy(self.rules[name])
            mutated["shell"] = mutated["shell"].replace(
                "trap cleanup EXIT\n", "")
            self.assertNotIn("trap cleanup EXIT", mutated["shell"])
            res_mut = self.run_rule(
                name, cfg=self.cfg, fail_cmd="trunclen.py",
                workspace_files={stale_rel: "999\n"}, rule_override=mutated)
            self.assertNotEqual(res_mut["rc"], 0)
            self.assertTrue(os.path.isdir(os.path.join(
                res_mut["root"], "work", scratch_name)))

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

        # tool failure on rerun: stale/0-byte declared outputs are removed and
        # the per-run scratch dir is cleaned.
        outputs = self._outputs("cutadapt", sample="S1")
        res_fail = self.run_rule(
            "cutadapt", instance={"sample": "S1"}, fail_cmd="cutadapt",
            workspace_files=self._seed(outputs))
        self.assertNotEqual(res_fail["rc"], 0)
        for rel in outputs:
            self.assertFalse(
                os.path.exists(os.path.join(res_fail["root"], rel)), rel)
        self._assert_work_empty(res_fail["root"])

        # Mutation: restore the old direct `> declared_log` redirection and
        # drop the EXIT trap; a failing tool then leaves a 0-byte declared
        # output, which the assertions above catch.
        mutated = copy.deepcopy(self.rules["cutadapt"])
        mutated["shell"] = mutated["shell"].replace(
            "trap cleanup EXIT\n", "").replace(
            '> "$SCRATCH/basic.log"', '> "$ROOT/{output[2]}"', 1)
        self.assertIn('> "$ROOT/{output[2]}"', mutated["shell"])
        res_mut = self.run_rule(
            "cutadapt", instance={"sample": "S1"}, fail_cmd="cutadapt",
            rule_override=mutated, workspace_files=self._seed(outputs))
        self.assertNotEqual(res_mut["rc"], 0)
        log_out = os.path.join(res_mut["root"], outputs[2])
        self.assertTrue(os.path.exists(log_out),
                        "mutated shell should leak a 0-byte declared log")
        self.assertEqual(os.path.getsize(log_out), 0)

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
        self.assertFalse(os.path.isdir(os.path.join(
            res_fail["root"], "work", "summary_report")),
            "failed summary_report left its scratch dir behind")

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

    def test_dada2_taxonomy_scratch_cleanup_success_and_failure(self):
        cfg = self._cfg(dada_assign_chunksize=2)
        contents = {
            "results/dada2/ASV_seqs.fasta": ">ASV_1\nACGT\n>ASV_2\nACGT\n",
            "intermediates/dada2/assignTaxonomy.fna": ">db\nACGT\n",
            "intermediates/dada2/addSpecies.fna": ">db\nACGT\n",
        }
        outputs = self._outputs("dada2_taxonomy", cfg)
        res = self.run_rule("dada2_taxonomy", cfg=cfg, contents=contents)
        self.assertEqual(res["rc"], 0, res["err"])
        for rel in outputs:
            self.assertGreater(
                os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
        self.assertFalse(os.path.isdir(os.path.join(
            res["root"], "work", "dada2_taxonomy")))
        res = self.run_rule(
            "dada2_taxonomy", cfg=cfg, contents=contents,
            fail_cmd="dada2_assign_taxonomy.R",
            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self.assertFalse(os.path.isdir(os.path.join(
            res["root"], "work", "dada2_taxonomy")))

        cfg_its = self._cfg(cut_its="full", dada_assign_chunksize=2)
        its_contents = {
            "intermediates/dada2/ASV_ITS_seqs.len.fasta":
                ">ASV_1\nITS1\n>ASV_2\nITS2\n",
            "results/dada2/ASV_seqs.fasta":
                ">ASV_1\nFULL1\n>ASV_2\nFULL2\n>ASV_3\nFULL3\n",
            "intermediates/dada2/assignTaxonomy.fna": ">db\nACGT\n",
            "intermediates/dada2/addSpecies.fna": ">db\nACGT\n",
        }
        outputs = self._outputs("dada2_taxonomy_its", cfg_its)
        res = self.run_rule("dada2_taxonomy_its", cfg=cfg_its,
                            contents=its_contents)
        self.assertEqual(res["rc"], 0, res["err"])
        for rel in outputs:
            self.assertGreater(
                os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
        self.assertFalse(os.path.isdir(os.path.join(
            res["root"], "work", "dada2_taxonomy_its")))
        # failure in the post-map step still cleans scratch + declared outputs
        res = self.run_rule(
            "dada2_taxonomy_its", cfg=cfg_its, contents=its_contents,
            fail_cmd="add_full_sequence_to_taxfile.R",
            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self.assertFalse(os.path.isdir(os.path.join(
            res["root"], "work", "dada2_taxonomy_its")))

    # ---- strict-shell hardening tests ------------------------------------
    def _outputs(self, name, cfg=None, sample=None, region=None):
        _shell, _inputs, outputs = harness.render_rule(
            self.rules[name], cfg or self.cfg, sample=sample, region=region)
        return outputs

    def _seed(self, outputs):
        return {rel: "STALE\n" for rel in outputs}

    def _assert_work_empty(self, root):
        work = os.path.join(root, "work")
        if os.path.isdir(work):
            self.assertEqual(os.listdir(work), [], "scratch left in work/: %r"
                             % os.listdir(work))

    def run_with_missing_inputs(self, name, cfg=None, workspace_files=None):
        cfg = cfg or self.cfg
        rule = self.rules[name]
        shell, _inputs, outputs = harness.render_rule(rule, cfg)
        root = harness.new_workspace()
        self.addCleanup(shutil.rmtree, root)
        for rel in outputs:
            full = os.path.join(root, rel)
            parent = os.path.dirname(full)
            if parent:
                os.makedirs(parent, exist_ok=True)
            with open(full, "w") as fh:
                fh.write("STALE\n")
        for rel, data in (workspace_files or {}).items():
            full = os.path.join(root, rel)
            parent = os.path.dirname(full)
            if parent:
                os.makedirs(parent, exist_ok=True)
            with open(full, "w") as fh:
                fh.write(data)
        log_path = os.path.join(root, "stub.log")
        open(log_path, "w").close()
        rc, out, err = harness.run_shell(shell, root, log_path=log_path)
        return {"root": root, "outputs": outputs, "rc": rc, "err": err}

    def test_dada2_merge_strict_empty_glob_and_failure(self):
        cfg_run1 = self._cfg(run_id="run1")
        contents = {
            "results/dada2/run1.stats.tsv": "stats1\n",
            "intermediates/dada2/run1.ASVtable.rds": "asv1\n",
        }
        res = self.run_rule("dada2_merge", cfg=cfg_run1, contents=contents)
        self.assertEqual(res["rc"], 0, res["err"])
        for rel in res["outputs"]:
            self.assertGreater(os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
        rline = [l for l in res["log"].splitlines() if "dada2_merge.R" in l][0]
        self.assertIn("run1.stats.tsv", rline)
        self.assertIn("run1.ASVtable.rds", rline)

        # merge_runs=true with no matching stats: fail closed, never pass empty
        # arguments to Rscript, remove stale published outputs.
        cfg_merge = self._cfg(merge_runs=True)
        outputs = self._outputs("dada2_merge", cfg_merge)
        res = self.run_with_missing_inputs("dada2_merge", cfg_merge)
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("no results/dada2/*.stats.tsv", res["err"])
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)

        # stats present but no ASV tables: second glob also fails closed
        res = self.run_with_missing_inputs(
            "dada2_merge", cfg_merge,
            workspace_files={"results/dada2/run1.stats.tsv": "stats1\n"})
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("no intermediates/dada2/*.ASVtable.rds", res["err"])
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)

        # stats glob present but ASV glob empty (and vice versa) fail closed
        res = self.run_with_missing_inputs(
            "dada2_merge", cfg_merge,
            workspace_files={"intermediates/dada2/run1.ASVtable.rds": "a1\n"})
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("no results/dada2/*.stats.tsv", res["err"])
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)

        # multi-run success passes every matched file to Rscript
        cfg_merge2 = self._cfg(merge_runs=True, run_id="run1")
        res = self.run_rule(
            "dada2_merge", cfg=cfg_merge2,
            contents={
                "results/dada2/run1.stats.tsv": "s1\n",
                "intermediates/dada2/run1.ASVtable.rds": "a1\n",
            },
            workspace_files={
                "results/dada2/run2.stats.tsv": "s2\n",
                "intermediates/dada2/run2.ASVtable.rds": "a2\n",
            })
        self.assertEqual(res["rc"], 0, res["err"])
        rline = [l for l in res["log"].splitlines() if "dada2_merge.R" in l][0]
        for token in ("run1.stats.tsv", "run2.stats.tsv",
                      "run1.ASVtable.rds", "run2.ASVtable.rds"):
            self.assertIn(token, rline)
        for rel in res["outputs"]:
            self.assertGreater(os.path.getsize(os.path.join(res["root"], rel)), 0, rel)

        # failure injection on rerun removes stale outputs
        res = self.run_rule("dada2_merge", cfg=cfg_run1, contents=contents,
                            fail_cmd="dada2_merge.R",
                            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)

    def test_itsx_and_itsxrust_strict_scratch_and_failure(self):
        # ITSx cut_its x its_partial branches (full / its1 / its2, with and
        # without --partial): correct region file is selected and published.
        for cut_its, partial, region, save in [
            ("full", "0", "full", "none"),
            ("its1", "0", "ITS1", "ITS1"),
            ("its2", "0", "ITS2", "ITS2"),
            ("full", "50", "full", "none"),
            ("its1", "50", "ITS1", "ITS1"),
            ("its2", "50", "ITS2", "ITS2"),
        ]:
            with self.subTest(rule="itsx_cutasv", cut_its=cut_its,
                              its_partial=partial):
                cfg_b = self._cfg(cut_its=cut_its, its_extractor="itsx",
                                  its_partial=partial)
                outputs_b = self._outputs("itsx_cutasv", cfg_b)
                res_b = self.run_rule("itsx_cutasv", cfg=cfg_b)
                self.assertEqual(res_b["rc"], 0, res_b["err"])
                for rel in outputs_b:
                    self.assertGreater(
                        os.path.getsize(os.path.join(res_b["root"], rel)),
                        0, rel)
                self.assertIn("ITSx summary",
                              self.read_output(res_b, outputs_b[1]))
                args_out = self.read_output(res_b, outputs_b[2])
                self.assertIn("--save_regions %s" % save, args_out)
                if partial != "0":
                    self.assertIn("--partial %s" % partial, args_out)
                self.assertIn(
                    "STUB-ITSX region=%s partial=%s" % (region, partial),
                    self.read_output(res_b, outputs_b[0]))
                self.assertIn("ITSx -i", res_b["log"])
                self._assert_work_empty(res_b["root"])

        cfg_itsx = self._cfg(cut_its="full", its_extractor="itsx", its_partial="0")
        outputs = self._outputs("itsx_cutasv", cfg_itsx)

        # empty ITS extraction: nonzero, stale outputs removed, scratch cleaned
        res = self.run_rule("itsx_cutasv", cfg=cfg_itsx,
                            workspace_files=self._seed(outputs),
                            extra_env={"STUB_NO_OUTPUT": "1"})
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("No ITS regions found by ITSx", res["err"])
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self._assert_work_empty(res["root"])

        # tool failure on rerun
        res = self.run_rule("itsx_cutasv", cfg=cfg_itsx, fail_cmd="ITSx",
                            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self._assert_work_empty(res["root"])

        # ITSxRust cut_its full/its1/its2 selection (plus a partial config
        # that the shell deliberately ignores in favour of the canonical
        # region file).
        for cut_its, region, expected_seq, partial in [
            ("full", "full", "FULLSEQ", "0"),
            ("its1", "its1", "ITS1SEQ", "0"),
            ("its2", "its2", "ITS2SEQ", "0"),
            ("its1", "its1", "ITS1SEQ", "50"),
        ]:
            with self.subTest(rule="itsxrust_cutasv", cut_its=cut_its,
                              its_partial=partial):
                cfg_rb = self._cfg(cut_its=cut_its,
                                   its_extractor="itsxrust",
                                   its_partial=partial)
                outputs_rb = self._outputs("itsxrust_cutasv", cfg_rb)
                res_rb = self.run_rule("itsxrust_cutasv", cfg=cfg_rb)
                self.assertEqual(res_rb["rc"], 0, res_rb["err"])
                fasta = self.read_output(res_rb, outputs_rb[0])
                self.assertIn(">seq1\n", fasta)
                self.assertIn(expected_seq, fasta)
                self.assertNotIn("|%s:" % region, fasta,
                                 "coordinate suffix not stripped")
                summary = self.read_output(res_rb, outputs_rb[1])
                self.assertIn("Number of sequences in input file: 5", summary)
                self.assertIn("Sequences detected as ITS by ITSx: 4", summary)
                self.assertIn("Number of sequences skipped: 1", summary)
                self.assertTrue(os.path.isfile(
                    os.path.join(res_rb["root"], outputs_rb[2])))
                self._assert_work_empty(res_rb["root"])

        cfg_r = self._cfg(cut_its="full", its_extractor="itsxrust",
                          its_partial="0")
        outputs = self._outputs("itsxrust_cutasv", cfg_r)

        # QC JSON absent branch: summary records the fallback message
        res = self.run_rule("itsxrust_cutasv", cfg=cfg_r,
                            extra_env={"STUB_ITSXRUST_NO_QC": "1"})
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn("QC JSON not available",
                      self.read_output(res, outputs[1]))
        self._assert_work_empty(res["root"])

        # unsupported cut_its fails closed and removes stale outputs
        cfg_bad = self._cfg(cut_its="bogus", its_extractor="itsxrust",
                            its_partial="0")
        outputs_bad = self._outputs("itsxrust_cutasv", cfg_bad)
        res = self.run_rule("itsxrust_cutasv", cfg=cfg_bad,
                            workspace_files=self._seed(outputs_bad))
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("unsupported cut_its", res["err"])
        for rel in outputs_bad:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self._assert_work_empty(res["root"])

        res = self.run_rule("itsxrust_cutasv", cfg=cfg_r,
                            workspace_files=self._seed(outputs),
                            extra_env={"STUB_NO_OUTPUT": "1"})
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("itsxrust produced no full region fasta", res["err"])
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self._assert_work_empty(res["root"])

        res = self.run_rule("itsxrust_cutasv", cfg=cfg_r, fail_cmd="itsxrust",
                            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self._assert_work_empty(res["root"])

    def test_workdir_wrappers_strict_scratch_rerun_and_failure(self):
        cases = [
            ("phyloseq", "phyloseq.R"),
            ("phyloseq_pplace", "phyloseq.R"),
            ("treesummarizedexperiment", "treesummarizedexperiment.R"),
            ("tse_pplace", "treesummarizedexperiment.R"),
            ("sbdiexport", "sbdiexport.R"),
            ("sbdiexportreannotate", "sbdiexportreannotate.R"),
        ]
        for name, script in cases:
            with self.subTest(rule=name, case="success"):
                outputs = self._outputs(name)
                res = self.run_rule(name)
                self.assertEqual(res["rc"], 0, res["err"])
                for rel in outputs:
                    self.assertGreater(
                        os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
                self.assertIn(script, res["log"])
                self._assert_work_empty(res["root"])
            with self.subTest(rule=name, case="failure-on-rerun"):
                outputs = self._outputs(name)
                res = self.run_rule(name, fail_cmd=script,
                                    workspace_files=self._seed(outputs))
                self.assertNotEqual(res["rc"], 0)
                for rel in outputs:
                    self.assertFalse(
                        os.path.exists(os.path.join(res["root"], rel)), rel)
                self._assert_work_empty(res["root"])
            with self.subTest(rule=name, case="empty-tool-exit-zero"):
                outputs = self._outputs(name)
                res = self.run_rule(name, extra_env={"STUB_NO_OUTPUT": "1"},
                                    workspace_files=self._seed(outputs))
                self.assertNotEqual(res["rc"], 0)
                self.assertIn("missing or empty output", res["err"])
                for rel in outputs:
                    self.assertFalse(
                        os.path.exists(os.path.join(res["root"], rel)), rel)
                self._assert_work_empty(res["root"])

    def test_pplace_chain_strict_scratch_and_failure(self):
        cfg_p = self._cfg(
            pplace_tree="test/fixtures/pplace/ref.tree",
            pplace_aln="test/fixtures/pplace/ref.aln.fa",
            pplace_taxonomy="test/fixtures/pplace/ref.tax.tsv",
            pplace_name="user_tree", pplace_model="")
        pplace_contents = {
            "pplace_epang_split": {
                "intermediates/pplace/ASV.aln.fa.gz": gzip.compress(b">q\nACGT\n"),
            },
            "pplace_epang_place": {
                "intermediates/pplace/split.query.fasta.gz": gzip.compress(b">q\nACGT\n"),
                "intermediates/pplace/split.reference.fasta.gz": gzip.compress(b">r\nACGT\n"),
            },
        }
        cases = [
            ("pplace_clustalo_align", "clustalo"),
            ("pplace_epang_split", "epa-ng"),
            ("pplace_epang_place", "epa-ng"),
            ("pplace_gappa_graft", "gappa"),
            ("pplace_gappa_assign", "gappa"),
            ("pplace_gappa_heattree", "gappa"),
            ("pplace_format_tax", "format_pplacetax.R"),
            ("pplace_reformat_tax", "reformat_tax_for_phyloseq.py"),
        ]
        for name, fail_cmd in cases:
            with self.subTest(rule=name, case="success"):
                outputs = self._outputs(name, cfg_p)
                res = self.run_rule(name, cfg=cfg_p,
                                    contents=pplace_contents.get(name))
                self.assertEqual(res["rc"], 0, res["err"])
                for rel in outputs:
                    self.assertGreater(
                        os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
                self._assert_work_empty(res["root"])
            with self.subTest(rule=name, case="failure-on-rerun"):
                outputs = self._outputs(name, cfg_p)
                res = self.run_rule(name, cfg=cfg_p, fail_cmd=fail_cmd,
                                    contents=pplace_contents.get(name),
                                    workspace_files=self._seed(outputs))
                self.assertNotEqual(res["rc"], 0)
                for rel in outputs:
                    self.assertFalse(
                        os.path.exists(os.path.join(res["root"], rel)), rel)
                self._assert_work_empty(res["root"])

        # stale files in the old fixed work/<rule> scratch must never be
        # published: a failing gappa leaves the declared output absent even
        # when work/pplace_gappa_graft/grafted.newick exists.
        outputs = self._outputs("pplace_gappa_graft", cfg_p)
        stale = self._seed(outputs)
        stale["work/pplace_gappa_graft/grafted.newick"] = "STALE-NEWICK\n"
        res = self.run_rule("pplace_gappa_graft", cfg=cfg_p, fail_cmd="gappa",
                            workspace_files=stale)
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)

        # content-level assertions on the published chain outputs
        res = self.run_rule("pplace_clustalo_align", cfg=cfg_p)
        self.assertEqual(res["rc"], 0, res["err"])
        with open(os.path.join(res["root"], res["outputs"][0]), "rb") as fh:
            data = gzip.decompress(fh.read())
        self.assertIn(b">q", data)

        res = self.run_rule(
            "pplace_epang_split", cfg=cfg_p,
            contents=pplace_contents["pplace_epang_split"])
        self.assertEqual(res["rc"], 0, res["err"])
        for rel in res["outputs"]:
            with open(os.path.join(res["root"], rel), "rb") as fh:
                data = gzip.decompress(fh.read())
            self.assertTrue(data.strip(), rel)

        res = self.run_rule("pplace_gappa_graft", cfg=cfg_p)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn("(A,B);", self.read_output(res, res["outputs"][0]))

        res = self.run_rule("pplace_gappa_heattree", cfg=cfg_p)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn("At node1", self.read_output(res, res["outputs"][1]))

        res = self.run_rule("pplace_gappa_assign", cfg=cfg_p)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertEqual(len(res["outputs"]), 5)
        for rel in res["outputs"]:
            self.assertIn("GAPPA", self.read_output(res, rel))

        # pplace_model: empty config omits --model; non-empty passes it.
        res = self.run_rule(
            "pplace_epang_place", cfg=cfg_p,
            contents=pplace_contents["pplace_epang_place"])
        self.assertEqual(res["rc"], 0, res["err"])
        eline = [l for l in res["log"].splitlines()
                 if l.startswith("epa-ng ")][0]
        self.assertNotIn("--model", eline)
        cfg_model = self._cfg(
            pplace_tree="test/fixtures/pplace/ref.tree",
            pplace_aln="test/fixtures/pplace/ref.aln.fa",
            pplace_taxonomy="test/fixtures/pplace/ref.tax.tsv",
            pplace_name="user_tree", pplace_model="LG+G")
        res = self.run_rule(
            "pplace_epang_place", cfg=cfg_model,
            contents=pplace_contents["pplace_epang_place"])
        self.assertEqual(res["rc"], 0, res["err"])
        eline = [l for l in res["log"].splitlines()
                 if l.startswith("epa-ng ")][0]
        self.assertIn("--model LG+G", eline)

    def test_kraken2_db_prep_strict_branches_and_failure(self):
        import io
        import tarfile
        with tempfile.TemporaryDirectory(prefix="oxo-k2-db-") as tmp:
            src_dir = os.path.join(tmp, "db_src")
            os.makedirs(src_dir)
            with open(os.path.join(src_dir, "abc.k2d"), "w") as fh:
                fh.write("DB\n")
            cfg = self._cfg(kraken2_ref_tax_custom=src_dir)
            res = self.run_rule("kraken2_db_prep", cfg=cfg)
            self.assertEqual(res["rc"], 0, res["err"])
            db = self.read_output(res, res["outputs"][0]).strip()
            self.assertTrue(os.path.isabs(db))
            self.assertTrue(os.path.isfile(os.path.join(db, "abc.k2d")), db)
            self.assertEqual(os.path.realpath(os.path.dirname(db)),
                             os.path.realpath(os.path.join(
                                 res["root"], "work", "kraken2_db_prep")))

            # tar.gz branch extracts *.k2d into the persistent work DB dir
            tar_path = os.path.join(tmp, "db.tar.gz")
            payload = b"DB\n"
            with tarfile.open(tar_path, "w:gz") as tf:
                info = tarfile.TarInfo("ref.k2d")
                info.size = len(payload)
                tf.addfile(info, io.BytesIO(payload))
            cfg_tar = self._cfg(kraken2_ref_tax_custom=tar_path)
            res = self.run_rule("kraken2_db_prep", cfg=cfg_tar)
            self.assertEqual(res["rc"], 0, res["err"])
            db = self.read_output(res, res["outputs"][0]).strip()
            self.assertTrue(os.path.isfile(os.path.join(db, "ref.k2d")), db)

            # .tgz extension branch extracts *.k2d into work/db too
            tgz_path = os.path.join(tmp, "db.tgz")
            with tarfile.open(tgz_path, "w:gz") as tf:
                info = tarfile.TarInfo("tgz.k2d")
                info.size = len(payload)
                tf.addfile(info, io.BytesIO(payload))
            cfg_tgz = self._cfg(kraken2_ref_tax_custom=tgz_path)
            res = self.run_rule("kraken2_db_prep", cfg=cfg_tgz)
            self.assertEqual(res["rc"], 0, res["err"])
            db = self.read_output(res, res["outputs"][0]).strip()
            self.assertTrue(os.path.isfile(os.path.join(db, "tgz.k2d")), db)
            self.assertEqual(os.path.basename(db), "db")

            # tilde DB directory path resolves via $HOME
            with tempfile.TemporaryDirectory(prefix="oxo-k2-home-") as home:
                home_db = os.path.join(home, "refs", "k2db")
                os.makedirs(home_db)
                with open(os.path.join(home_db, "home.k2d"), "w") as fh:
                    fh.write("DB\n")
                cfg_home = self._cfg(kraken2_ref_tax_custom="~/refs/k2db")
                res = self.run_rule("kraken2_db_prep", cfg=cfg_home,
                                    extra_env={"HOME": home})
                self.assertEqual(res["rc"], 0, res["err"])
                db = self.read_output(res, res["outputs"][0]).strip()
                self.assertTrue(os.path.isfile(os.path.join(db, "home.k2d")), db)

            # invalid input: fails closed, removes stale db.ready and work dir
            bad = os.path.join(tmp, "db.fasta")
            with open(bad, "w") as fh:
                fh.write("not a db\n")
            outputs = self._outputs("kraken2_db_prep")
            res = self.run_rule(
                "kraken2_db_prep", cfg=self._cfg(kraken2_ref_tax_custom=bad),
                workspace_files=self._seed(outputs))
            self.assertNotEqual(res["rc"], 0)
            self.assertIn("neither a directory", res["err"])
            for rel in outputs:
                self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
            self.assertFalse(os.path.isdir(os.path.join(
                res["root"], "work", "kraken2_db_prep")))

    def test_classifier_chains_strict_scratch_and_failure(self):
        cfg_k = self._cfg(kraken2_ref_tax_custom="test/fixtures/kraken2/db")
        cfg_s = self._cfg(sintax_ref_tax_custom="test/fixtures/sintax/ref.fa")
        cfg_v = self._cfg(
            vsearch_lca_ref_tax_custom="test/fixtures/vsearch_lca/ref.fa")
        with tempfile.TemporaryDirectory(prefix="oxo-k2-run-") as tmp:
            db_dir = os.path.join(tmp, "k2db")
            os.makedirs(db_dir)
            with open(os.path.join(db_dir, "ref.k2d"), "w") as fh:
                fh.write("DB\n")
            k2_wf = {"intermediates/kraken2/db.ready": db_dir + "\n"}

            cases = [
                ("kraken2_classify", cfg_k, k2_wf, "kraken2"),
                ("kraken2_format_taxresults", cfg_k, {}, "format_taxresults_kraken2.R"),
                ("sintax_format_db", cfg_s, {}, None),
                ("sintax_classify", cfg_s, {}, "vsearch"),
                ("sintax_format_tax", cfg_s, {}, "convert_sintax_output.py"),
                ("vsearch_lca_format_db", cfg_v, {}, None),
                ("vsearch_lca_classify", cfg_v, {}, "vsearch"),
                ("vsearch_lca_format_tax", cfg_v, {}, "convert_vsearch_lca_output.py"),
            ]
            for name, cfg, wf, fail_cmd in cases:
                with self.subTest(rule=name, case="success"):
                    outputs = self._outputs(name, cfg)
                    res = self.run_rule(name, cfg=cfg, workspace_files=wf)
                    self.assertEqual(res["rc"], 0, res["err"])
                    for rel in outputs:
                        self.assertGreater(
                            os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
                    self._assert_work_empty(res["root"])
                if name == "kraken2_format_taxresults":
                    rline = [l for l in res["log"].splitlines()
                             if "format_taxresults_kraken2.R" in l][0]
                    self.assertIn("ASV_tax report.txt classifiedreads.txt", rline)
                if fail_cmd is not None:
                    with self.subTest(rule=name, case="failure-on-rerun"):
                        outputs = self._outputs(name, cfg)
                        stale = dict(wf)
                        stale.update(self._seed(outputs))
                        res = self.run_rule(name, cfg=cfg, fail_cmd=fail_cmd,
                                            workspace_files=stale)
                        self.assertNotEqual(res["rc"], 0)
                        for rel in outputs:
                            self.assertFalse(
                                os.path.exists(os.path.join(res["root"], rel)), rel)
                        self._assert_work_empty(res["root"])
                else:
                    with self.subTest(rule=name, case="missing-input-rerun"):
                        missing_key = ("sintax_ref_tax_custom"
                                       if name.startswith("sintax")
                                       else "vsearch_lca_ref_tax_custom")
                        cfg_missing = dict(cfg)
                        cfg_missing[missing_key] = "missing/ref.fa"
                        res = self.run_with_missing_inputs(name, cfg_missing)
                        self.assertNotEqual(res["rc"], 0)
                        for rel in res["outputs"]:
                            self.assertFalse(
                                os.path.exists(os.path.join(res["root"], rel)), rel)
                        self._assert_work_empty(res["root"])

            # gzip-magic passthrough branch: an already-gzipped reference is
            # copied as-is (no double compression) and metadata records it.
            gz_payload = gzip.compress(b">ASV1;tax=k:Fungi\nGZ-MARK\n")
            for rule, key in (("sintax_format_db", "sintax_ref_tax_custom"),
                              ("vsearch_lca_format_db",
                               "vsearch_lca_ref_tax_custom")):
                with self.subTest(rule=rule, case="gzip-magic-passthrough"):
                    gz_rel = "fixtures/%s_ref.fa.gz" % rule
                    cfg_gz = self._cfg(**{key: gz_rel})
                    res = self.run_rule(
                        rule, cfg=cfg_gz,
                        workspace_files={gz_rel: gz_payload})
                    self.assertEqual(res["rc"], 0, res["err"])
                    with open(os.path.join(res["root"], res["outputs"][0]),
                              "rb") as fh:
                        saved = fh.read()
                    self.assertEqual(saved, gz_payload)
                    self.assertEqual(gzip.decompress(saved),
                                     b">ASV1;tax=k:Fungi\nGZ-MARK\n")
                    self.assertIn(gz_rel,
                                  self.read_output(res, res["outputs"][1]))
                    self._assert_work_empty(res["root"])

            # kraken2_classify fails closed when the staged DB directory is gone
            outputs = self._outputs("kraken2_classify", cfg_k)
            stale = dict(k2_wf)
            stale.update(self._seed(outputs))
            res = self.run_rule(
                "kraken2_classify", cfg=cfg_k, workspace_files={
                    "intermediates/kraken2/db.ready": os.path.join(tmp, "missing-db") + "\n",
                    **self._seed(outputs)})
            self.assertNotEqual(res["rc"], 0)
            self.assertIn("kraken2 database directory missing", res["err"])
            for rel in outputs:
                self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)

    def test_picrust_and_direct_wrappers_strict_failure_cleanup(self):
        cfg_p = self._cfg(picrust=True)
        outputs = self._outputs("picrust", cfg_p)
        res = self.run_rule("picrust", cfg=cfg_p)
        self.assertEqual(res["rc"], 0, res["err"])
        for rel in outputs:
            self.assertGreater(os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
        self.assertEqual(res["log"].count("add_descriptions.py"), 3)
        self._assert_work_empty(res["root"])

        res = self.run_rule("picrust", cfg=cfg_p,
                            fail_cmd="add_descriptions.py",
                            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        self._assert_work_empty(res["root"])

        # fastqc: success + rerun failure removes stale declared outputs
        outputs = self._outputs("fastqc", sample="S1")
        res = self.run_rule("fastqc", instance={"sample": "S1"})
        self.assertEqual(res["rc"], 0, res["err"])
        for rel in outputs:
            self.assertGreater(os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
        res = self.run_rule("fastqc", instance={"sample": "S1"},
                            fail_cmd="fastqc",
                            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)

        # cutadapt_summary and merge: success + failure cleanup
        outputs = self._outputs("cutadapt_summary")
        res = self.run_rule("cutadapt_summary")
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn("sample\tpairs", self.read_output(res, outputs[0]))
        res = self.run_rule("cutadapt_summary", fail_cmd="cutadapt_summary.py",
                            workspace_files=self._seed(outputs))
        self.assertNotEqual(res["rc"], 0)
        self.assertFalse(os.path.exists(os.path.join(res["root"], outputs[0])))

        outputs = self._outputs("cutadapt_summary_merge")
        res = self.run_rule("cutadapt_summary_merge")
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertTrue(self.read_output(res, outputs[0]))
        res = self.run_with_missing_inputs("cutadapt_summary_merge")
        self.assertNotEqual(res["rc"], 0)
        self.assertFalse(os.path.exists(os.path.join(res["root"], outputs[0])))

        # single-line Rscript wrappers: success, empty-output fail-closed on
        # rerun (STUB_NO_OUTPUT=1), and tool-failure stale-output cleanup.
        r_wrappers = [
            ("dada2_quality_fw", "dada2_quality.R"),
            ("dada2_quality_rv", "dada2_quality.R"),
            ("dada2_quality_fw_preprocessed", "dada2_quality.R"),
            ("dada2_quality_rv_preprocessed", "dada2_quality.R"),
            ("dada2_err", "dada2_learn_errors.R"),
            ("dada2_rmchimera", "dada2_remove_chimera.R"),
            ("dada2_stats", "dada2_track_stats.R"),
            ("merge_stats", "merge_stats.R"),
        ]
        for name, script in r_wrappers:
            with self.subTest(rule=name, case="success"):
                outputs = self._outputs(name)
                res = self.run_rule(name)
                self.assertEqual(res["rc"], 0, res["err"])
                self.assertIn(script, res["log"])
                for rel in outputs:
                    self.assertGreater(
                        os.path.getsize(os.path.join(res["root"], rel)), 0, rel)
            with self.subTest(rule=name, case="empty-tool-exit-zero"):
                outputs = self._outputs(name)
                res = self.run_rule(name, extra_env={"STUB_NO_OUTPUT": "1"},
                                    workspace_files=self._seed(outputs))
                self.assertNotEqual(res["rc"], 0)
                self.assertIn("did not produce non-empty", res["err"])
                for rel in outputs:
                    self.assertFalse(
                        os.path.exists(os.path.join(res["root"], rel)), rel)
            with self.subTest(rule=name, case="failure-on-rerun"):
                outputs = self._outputs(name)
                res = self.run_rule(name, fail_cmd=script,
                                    workspace_files=self._seed(outputs))
                self.assertNotEqual(res["rc"], 0)
                for rel in outputs:
                    self.assertFalse(
                        os.path.exists(os.path.join(res["root"], rel)), rel)

    # ---- path-form resolution tests -------------------------------------
    def _write_fixture(self, path, data):
        parent = os.path.dirname(path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        if isinstance(data, bytes):
            with open(path, "wb") as fh:
                fh.write(data)
        else:
            with open(path, "w") as fh:
                fh.write(data)

    def _path_fixture(self, form, label, data):
        """Create a config-input fixture for relative/absolute/tilde forms.

        Returns (config_value, contents, extra_env).
        """
        if form == "relative":
            rel = "fixtures/path_forms/%s.dat" % label
            return rel, {rel: data}, {}
        tmp = tempfile.mkdtemp(prefix="oxo-path-%s-%s-" % (form, label))
        self.addCleanup(shutil.rmtree, tmp, True)
        if form == "absolute":
            path = os.path.join(tmp, "%s.dat" % label)
            self._write_fixture(path, data)
            return path, {}, {}
        if form == "tilde":
            path = os.path.join(tmp, "refs", "%s.dat" % label)
            self._write_fixture(path, data)
            return "~/refs/%s.dat" % label, {}, {"HOME": tmp}
        raise ValueError(form)

    def test_shell_input_path_resolution_relative_absolute_tilde(self):
        """Shell-level path resolver tests (relative/absolute/tilde).

        This harness renders and executes rule shells directly and bypasses
        oxo-flow's missing-input preflight, which does not expand '~' in
        declared rule inputs.  The real-engine contract is asserted in
        test/test_engine_paths.py: relative and absolute declared config
        inputs execute end-to-end; tilde is rejected by engine preflight for
        declared inputs and only works for shell-only config paths.
        """
        pplace_gz = {
            "intermediates/pplace/ASV.aln.fa.gz": gzip.compress(b">q\nACGT\n"),
            "intermediates/pplace/split.query.fasta.gz":
                gzip.compress(b">q\nACGT\n"),
            "intermediates/pplace/split.reference.fasta.gz":
                gzip.compress(b">r\nACGT\n"),
        }
        pplace_rules = [
            ("pplace_clustalo_align", "pplace_aln", {}),
            ("pplace_epang_split", "pplace_tree",
             {"intermediates/pplace/ASV.aln.fa.gz":
              pplace_gz["intermediates/pplace/ASV.aln.fa.gz"]}),
            ("pplace_epang_place", "pplace_tree", pplace_gz),
            ("pplace_gappa_assign", "pplace_taxonomy", {}),
        ]
        for form in ("relative", "absolute", "tilde"):
            for name, key, contents in pplace_rules:
                with self.subTest(rule=name, form=form):
                    val, pcontents, extra = self._path_fixture(
                        form, name, ">ref\nREF-%s-%s\n" % (name, form))
                    cfg = self._cfg(**{key: val})
                    all_contents = dict(contents)
                    all_contents.update(pcontents)
                    res = self.run_rule(name, cfg=cfg, contents=all_contents,
                                        extra_env=extra)
                    self.assertEqual(res["rc"], 0, res["err"])
                    self.assertNotIn('"$ROOT//', res["shell"])
                    self.assertNotIn('"$ROOT/~/', res["shell"])
                    self.assertIn("resolve_input_path", res["shell"])
                    for rel in res["outputs"]:
                        self.assertGreater(
                            os.path.getsize(os.path.join(res["root"], rel)),
                            0, rel)
                    self._assert_work_empty(res["root"])

        meta_rules = [
            ("sbdiexport", "sbdiexport.R"),
            ("phyloseq", "phyloseq.R"),
            ("phyloseq_pplace", "phyloseq.R"),
            ("treesummarizedexperiment", "treesummarizedexperiment.R"),
            ("tse_pplace", "treesummarizedexperiment.R"),
            ("phyloseq_kraken2", "phyloseq.R"),
            ("phyloseq_sintax", "phyloseq.R"),
            ("phyloseq_vsearch_lca", "phyloseq.R"),
            ("tse_kraken2", "treesummarizedexperiment.R"),
            ("tse_sintax", "treesummarizedexperiment.R"),
            ("tse_vsearch_lca", "treesummarizedexperiment.R"),
        ]
        for form in ("relative", "absolute", "tilde"):
            for name, script in meta_rules:
                with self.subTest(rule=name, form=form):
                    marker = "META-%s-%s" % (name, form)
                    val, pcontents, extra = self._path_fixture(
                        form, name, marker + "\n")
                    cfg = self._cfg(metadata_file=val)
                    res = self.run_rule(name, cfg=cfg, contents=pcontents,
                                        extra_env=extra)
                    self.assertEqual(res["rc"], 0, res["err"])
                    self.assertIn("metadata=" + marker, res["log"])
                    for rel in res["outputs"]:
                        self.assertGreater(
                            os.path.getsize(os.path.join(res["root"], rel)),
                            0, rel)

        for rule, key in (("sintax_format_db", "sintax_ref_tax_custom"),
                          ("vsearch_lca_format_db",
                           "vsearch_lca_ref_tax_custom")):
            for form in ("relative", "absolute", "tilde"):
                with self.subTest(rule=rule, form=form):
                    payload = (">ASV1;tax=k:Fungi\nACGT-%s-%s\n"
                               % (rule, form)).encode()
                    val, pcontents, extra = self._path_fixture(
                        form, rule, payload)
                    cfg = self._cfg(**{key: val})
                    res = self.run_rule(rule, cfg=cfg, contents=pcontents,
                                        extra_env=extra)
                    self.assertEqual(res["rc"], 0, res["err"])
                    out = os.path.join(res["root"], res["outputs"][0])
                    with open(out, "rb") as fh:
                        saved = fh.read()
                    self.assertEqual(gzip.decompress(saved), payload)
                    self.assertIn(val, self.read_output(res, res["outputs"][1]))
                    self._assert_work_empty(res["root"])

    def test_rename_raw_data_files_tilde_and_absolute_raw_dir(self):
        """Shell-level resolver check for raw_dir (harness bypasses engine
        preflight; declared raw_dir tilde is rejected by the engine, see
        test_engine_paths.py)."""
        for form in ("absolute", "tilde"):
            with self.subTest(form=form):
                tmp = tempfile.mkdtemp(prefix="oxo-raw-%s-" % form)
                self.addCleanup(shutil.rmtree, tmp, True)
                if form == "absolute":
                    raw_dir = os.path.join(tmp, "raw")
                    extra = {}
                else:
                    raw_dir = "~/reads"
                    extra = {"HOME": tmp}
                    tmp_raw = os.path.join(tmp, "reads")
                base = raw_dir if form == "absolute" else tmp_raw
                self._write_fixture(os.path.join(base, "S1_R1.fastq.gz"), "R1\n")
                self._write_fixture(os.path.join(base, "S1_R2.fastq.gz"), "R2\n")
                cfg = self._cfg(raw_dir=raw_dir)
                res = self.run_rule("rename_raw_data_files", cfg=cfg,
                                    instance={"sample": "S1"}, extra_env=extra)
                self.assertEqual(res["rc"], 0, res["err"])
                for rel in res["outputs"]:
                    self.assertTrue(os.path.islink(
                        os.path.join(res["root"], rel)), rel)
                self.assertEqual(
                    self.read_output(res, res["outputs"][0]), "R1\n")

    def test_resolve_input_path_helper_forms(self):
        helper = os.path.join(harness.REPO, "scripts", "resolve_input_path.sh")
        tmp = tempfile.mkdtemp(prefix="oxo-resolve-")
        self.addCleanup(shutil.rmtree, tmp, True)
        script = (
            'set -euo pipefail\n'
            'ROOT="/wf/root"\n'
            'HOME="%s"\n'
            '. "%s"\n'
            'resolve_input_path "rel/x"\n'
            'resolve_input_path "/abs/x"\n'
            'resolve_input_path "~/home/x"\n'
            'resolve_input_path "~"\n'
            'resolve_input_path ""\n'
        ) % (tmp, helper)
        rc, out, err = harness.run_shell(script, tmp)
        self.assertEqual(rc, 0, err)
        self.assertEqual(out.splitlines(),
                         [os.path.join("/wf/root", "rel/x"),
                          "/abs/x", os.path.join(tmp, "home/x"), tmp, ""])
        # ~user form fails closed with a clear error
        bad = (
            'set -euo pipefail\nROOT="/wf/root"\n. "%s"\n'
            'resolve_input_path "~other/x"\n'
        ) % helper
        rc, out, err = harness.run_shell(bad, tmp)
        self.assertNotEqual(rc, 0)
        self.assertIn("unsupported tilde path", err)

    def test_mutation_old_root_prefix_and_missing_resolver_fail(self):
        """Mutation checks for the shell-level resolver contract."""
        rule = self.rules["pplace_clustalo_align"]
        for form in ("absolute", "tilde"):
            with self.subTest(form=form):
                val, pcontents, extra = self._path_fixture(
                    form, "mutation", ">ref\nMUT\n")
                cfg = self._cfg(pplace_aln=val)
                res = self.run_rule("pplace_clustalo_align", cfg=cfg,
                                    contents=pcontents, extra_env=extra)
                self.assertEqual(res["rc"], 0, res["err"])

                # Mutation 1: restore the old "$ROOT/{input[i]}" prefix bug.
                mutated = copy.deepcopy(rule)
                mutated["shell"] = mutated["shell"].replace(
                    '"$(resolve_input_path "{input[1]}")"',
                    '"$ROOT/{input[1]}"')
                self.assertNotEqual(mutated["shell"], rule["shell"])
                self.assertIn('"$ROOT/{input[1]}"', mutated["shell"])
                bad = self.run_rule("pplace_clustalo_align", cfg=cfg,
                                    contents=pcontents, extra_env=extra,
                                    rule_override=mutated)
                self.assertNotEqual(bad["rc"], 0)
                self.assertFalse(os.path.exists(
                    os.path.join(bad["root"], bad["outputs"][0])))
                self.assertTrue(
                    "No such file" in bad["err"] or "cannot stat" in bad["err"]
                    or "cannot open" in bad["err"], bad["err"])

                # Mutation 2: drop the helper source line (regression of the
                # fix) -> resolution command is missing and the rule fails.
                no_source = copy.deepcopy(rule)
                no_source["shell"] = no_source["shell"].replace(
                    '. "$ROOT/scripts/resolve_input_path.sh"\n', "")
                self.assertNotEqual(no_source["shell"], rule["shell"])
                bad2 = self.run_rule("pplace_clustalo_align", cfg=cfg,
                                     contents=pcontents, extra_env=extra,
                                     rule_override=no_source)
                self.assertNotEqual(bad2["rc"], 0)
                self.assertIn("resolve_input_path", bad2["err"])

    def test_download_taxonomy_db_rejects_unsupported_reference(self):
        """Changing dada_ref_taxonomy away from SBDI-GTDB fails fast."""
        self.assertEqual(self.cfg["dada_ref_taxonomy"], "sbdi-gtdb=R11-RS232-1")
        bad = self.run_rule(
            "download_taxonomy_db",
            cfg=self._cfg(dada_ref_taxonomy="other=db-R1"),
        )
        self.assertNotEqual(bad["rc"], 0)
        self.assertIn("unsupported dada_ref_taxonomy", bad["err"])
        self.assertIn("sbdi-gtdb=R11-RS232-1", bad["err"])
        for rel in bad["outputs"]:
            self.assertFalse(os.path.exists(os.path.join(bad["root"], rel)), rel)


if __name__ == "__main__":
    unittest.main()
