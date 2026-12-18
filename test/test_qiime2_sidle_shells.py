#!/usr/bin/env python3
"""Executed tests for the QIIME2 and SIDLE rule shells.

Every qiime2_* and sidle_* shell is extracted from main.oxoflow and run
from a clean scratch tree with stub qiime/biom/Rscript/python3/curl/unzip
boundaries.  Asserts clean-tree directory creation, declared outputs,
fail-closed failure, stale-output cleanup and SIDLE scatter isolation.
"""
import copy
import os
import shutil
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import rule_harness as harness  # noqa: E402


class Qiime2SidleShellTests(unittest.TestCase):
    def setUp(self):
        self.cfg = harness.parse_config()
        self.rules = harness.load_rules()

    def _cfg(self, **overrides):
        cfg = copy.deepcopy(self.cfg)
        cfg.update(overrides)
        return cfg

    def run_rule(self, name, cfg=None, instance=None, contents=None, fail_cmd=None,
                 extra_env=None, workspace_files=None):
        cfg = cfg or self.cfg
        rule = self.rules[name]
        sample = instance.get("sample") if instance else None
        region = instance.get("region") if instance else None
        shell, inputs, outputs = harness.render_rule(rule, cfg, sample=sample, region=region)
        root = harness.new_workspace()
        self.addCleanup(shutil.rmtree, root)
        for path, data in (workspace_files or {}).items():
            full = os.path.join(root, path)
            parent = os.path.dirname(full)
            if parent:
                os.makedirs(parent, exist_ok=True)
            with open(full, "w") as fh:
                fh.write(data)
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

    def assert_outputs(self, res):
        for rel in res["outputs"]:
            path = os.path.join(res["root"], rel)
            self.assertTrue(os.path.exists(path), "missing output: " + rel)
            self.assertGreater(os.path.getsize(path), 0, "empty output: " + rel)

    def q2_config(self):
        return self._cfg(
            run_qiime2=True,
            qiime_classifier="fixtures/classifier.qza",
            qiime_adonis_formula="group",
        )

    def q2_workspace_files(self):
        return {"fixtures/classifier.qza": "STAGED-CLASSIFIER\n"}

    def test_all_qiime2_rules_from_clean_tree(self):
        cfg = self.q2_config()
        q2_names = sorted(n for n in self.rules if n.startswith("qiime2_"))
        self.assertGreaterEqual(len(q2_names), 25)
        contents = {
            "intermediates/qiime2/categories_all.txt": "group\n",
            "intermediates/qiime2/categories_pairwise.txt": "group\n",
        }
        for name in q2_names:
            with self.subTest(rule=name):
                res = self.run_rule(name, cfg=cfg, contents=contents,
                                    workspace_files=self.q2_workspace_files())
                self.assertEqual(res["rc"], 0,
                                 "%s rc=%s\nstderr:\n%s\nstdout:\n%s" % (
                                     name, res["rc"], res["err"], res["out"]))
                self.assert_outputs(res)

    def test_qiime2_failure_stale_and_rerun(self):
        cfg = self.q2_config()
        ws = self.q2_workspace_files()
        contents = {
            "intermediates/qiime2/categories_all.txt": "group\n",
            "intermediates/qiime2/categories_pairwise.txt": "group\n",
        }
        # inasv: stale output replaced on success; failure removes stale/partial output
        stale_ws = dict(ws)
        stale_ws["intermediates/qiime2/table.qza"] = "STALE\n"
        res = self.run_rule("qiime2_inasv", cfg=cfg, workspace_files=stale_ws)
        self.assertEqual(res["rc"], 0, res["err"])
        out_path = os.path.join(res["root"], res["outputs"][0])
        with open(out_path) as fh:
            self.assertEqual(fh.read(), "STUB\n")
        res = self.run_rule("qiime2_inasv", cfg=cfg, workspace_files=stale_ws,
                            fail_cmd="qiime tools import")
        self.assertNotEqual(res["rc"], 0)
        self.assertFalse(os.path.exists(os.path.join(res["root"], res["outputs"][0])))

        # barplot: stale directory contents removed and failure leaves no stale html
        stale_bar = dict(ws)
        stale_bar["results/qiime2/barplot/index.html"] = "STALE\n"
        stale_bar["results/qiime2/barplot/old-asset.js"] = "OLD\n"
        res = self.run_rule("qiime2_barplot", cfg=cfg, workspace_files=stale_bar)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertTrue(os.path.exists(os.path.join(res["root"], res["outputs"][0])))
        self.assertFalse(os.path.exists(os.path.join(res["root"], "results/qiime2/barplot/old-asset.js")))
        res = self.run_rule("qiime2_barplot", cfg=cfg, workspace_files=stale_bar,
                            fail_cmd="taxa barplot")
        self.assertNotEqual(res["rc"], 0)
        self.assertFalse(os.path.exists(os.path.join(res["root"], res["outputs"][0])))

        # diversity_core: failure after stale files exist removes declared outputs
        stale_core = dict(ws)
        stale_core["intermediates/qiime2/diversity_core/shannon_vector.qza"] = "STALE\n"
        stale_core["results/qiime2/diversity/beta_diversity/bray_curtis_distance_matrix.tsv"] = "STALE\n"
        res = self.run_rule("qiime2_diversity_core", cfg=cfg, workspace_files=stale_core,
                            fail_cmd="core-metrics-phylogenetic")
        self.assertNotEqual(res["rc"], 0)
        self.assertFalse(os.path.exists(os.path.join(
            res["root"], "intermediates/qiime2/diversity_core/shannon_vector.qza")))
        self.assertFalse(os.path.exists(os.path.join(
            res["root"], "results/qiime2/diversity/beta_diversity/bray_curtis_distance_matrix.tsv")))

        # export_absolute: mid-rule failure cleans already-written declared outputs
        stale_abs = dict(ws)
        stale_abs["results/qiime2/abundance_tables/feature-table.tsv"] = "STALE\n"
        res = self.run_rule("qiime2_export_absolute", cfg=cfg, workspace_files=stale_abs,
                            fail_cmd="tabulate-seqs")
        self.assertNotEqual(res["rc"], 0)
        for rel in res["outputs"]:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)),
                             "partial output survived failure: " + rel)

    def test_qiime2_preptax_and_classifier_branches(self):
        ws = self.q2_workspace_files()
        # stage branch (user-supplied classifier): no download/training
        cfg = self.q2_config()
        res = self.run_rule("qiime2_preptax", cfg=cfg, workspace_files=ws)
        self.assertEqual(res["rc"], 0, res["err"])
        with open(os.path.join(res["root"], res["outputs"][0])) as fh:
            self.assertEqual(fh.read(), "STAGED-CLASSIFIER\n")
        self.assertNotIn("curl ", res["log"])
        self.assertNotIn("fit-classifier", res["log"])

        # missing user classifier fails clearly
        bad = self.q2_config()
        bad["qiime_classifier"] = "fixtures/missing.qza"
        res = self.run_rule("qiime2_preptax", cfg=bad, workspace_files=ws)
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("qiime_classifier file not found", res["err"])
        self.assertFalse(os.path.exists(os.path.join(res["root"], res["outputs"][0])))

        # training branch with stubbed network/reference/unzip boundary
        train_cfg = self._cfg(
            run_qiime2=True,
            qiime_classifier="",
            qiime_ref_taxonomy="silva-138-99",
            primer_fwd="GTGCCAGCMGCCGCGGTAA",
            primer_rev="GGACTACNVGGGTWTCTAAT",
        )
        res = self.run_rule("qiime2_preptax", cfg=train_cfg)
        self.assertEqual(res["rc"], 0,
                         "training branch failed:\n%s\n%s" % (res["err"], res["out"]))
        self.assert_outputs(res)
        self.assertIn("curl ", res["log"])
        self.assertIn("fit-classifier-naive-bayes", res["log"])
        self.assertIn("extract-reads", res["log"])

        # classify uses the staged classifier input
        res = self.run_rule("qiime2_classify", cfg=cfg, workspace_files=ws,
                            contents={
                                "intermediates/qiime2/classifier.qza": "STAGED-CLASSIFIER\n",
                                "intermediates/qiime2/rep-seqs.qza": "SEQS\n",
                            })
        self.assertEqual(res["rc"], 0, res["err"])
        self.assert_outputs(res)
        self.assertIn("classify-sklearn", res["log"])
        self.assertIn("--i-classifier intermediates/qiime2/classifier.qza", res["log"])

    def sidle_config(self):
        return self._cfg(
            run_qiime2=True,
            skip_dada_taxonomy=True,
            sidle_ref_tax_custom="test/fixtures/sidle/db_taxonomy.txt",
            sidle_ref_seq_custom="test/fixtures/sidle/db_sequences.fasta",
            sidle_ref_aln_custom="test/fixtures/sidle/db_aligned.fasta",
            sidle_ref_tree_custom="fixtures/ref_tree.qza",
            sidle_regions="V4,V1V3",
            sidle_trim_lengths="253,150",
            sidle_fw_primers="GTGCCAGCMGCCGCGGTAA,GTGYCAGCMGCCGCGGTAA",
            sidle_rv_primers="ATTAGAWACCCBNGTAGTCCGGACTG,GGACTACNVGGGTWTCTAAT",
        )

    def test_all_sidle_rules_clean_tree_and_scatter(self):
        cfg = self.sidle_config()
        ws = {"fixtures/ref_tree.qza": "TREE-QZA\n"}
        sidle_names = sorted(n for n in self.rules if n.startswith("sidle_"))
        self.assertEqual(len(sidle_names), 14)
        for name in sidle_names:
            rule = self.rules[name]
            regions = [None]
            if rule["scatter"]:
                var, source = rule["scatter"]
                regions = [v.strip() for v in str(cfg[source[len("config."):]]).split(",")]
            seen_outputs = set()
            for region in regions:
                inst = {rule["scatter"][0]: region} if region else None
                with self.subTest(rule=name, region=region):
                    res = self.run_rule(name, cfg=cfg, instance=inst, workspace_files=ws)
                    self.assertEqual(res["rc"], 0,
                                     "%s (%s) failed:\n%s\n%s" % (
                                         name, region, res["err"], res["out"]))
                    self.assert_outputs(res)
                    if region:
                        self.assertTrue(os.path.isdir(
                            os.path.join(res["root"], "work", name, region)))
                        for rel in res["outputs"]:
                            self.assertIn(region, rel)
                            seen_outputs.add(rel)
            if rule["scatter"] and seen_outputs:
                self.assertEqual(len(seen_outputs), len(regions) * len(rule["output"]))

    def test_sidle_failure_stale_and_validation(self):
        cfg = self.sidle_config()
        ws = {"fixtures/ref_tree.qza": "TREE-QZA\n"}
        # scattered rule: stale outputs removed and failure leaves no partial
        stale_ws = dict(ws)
        stale_ws["intermediates/sidle/trimmed/V4_table.qza"] = "STALE\n"
        stale_ws["intermediates/sidle/trimmed/V4_rep-seqs.qza"] = "STALE\n"
        res = self.run_rule("sidle_trim", cfg=cfg, instance={"region": "V4"},
                            workspace_files=stale_ws, fail_cmd="trim-dada2-posthoc")
        self.assertNotEqual(res["rc"], 0)
        for rel in res["outputs"]:
            self.assertFalse(os.path.exists(os.path.join(res["root"], rel)), rel)
        # success rerun replaces stale outputs
        res = self.run_rule("sidle_trim", cfg=cfg, instance={"region": "V4"},
                            workspace_files=stale_ws)
        self.assertEqual(res["rc"], 0, res["err"])
        with open(os.path.join(res["root"], res["outputs"][0])) as fh:
            self.assertEqual(fh.read(), "STUB\n")

        # invalid region trim length fails closed before qiime
        bad = self.sidle_config()
        bad["sidle_trim_lengths"] = "abc,150"
        res = self.run_rule("sidle_trim", cfg=bad, instance={"region": "V4"},
                            workspace_files=ws)
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("numeric trim length", res["err"])
        self.assertNotIn("qiime ", res["log"])

        # misaligned SIDLE parameter lists fail db_prep
        bad = self.sidle_config()
        bad["sidle_trim_lengths"] = "253"
        res = self.run_rule("sidle_db_prep", cfg=bad, workspace_files=ws)
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("positionally aligned", res["err"])


if __name__ == "__main__":
    unittest.main()
