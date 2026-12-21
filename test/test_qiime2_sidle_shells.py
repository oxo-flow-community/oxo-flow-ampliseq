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
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor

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
            if rel.endswith("/"):
                self.assertTrue(os.path.isdir(path), "missing output dir: " + rel)
                self.assertTrue(os.listdir(path), "empty output dir: " + rel)
            else:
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
                self.assertTrue(os.path.isdir(
                    os.path.join(res["root"], "work", name)),
                    "work directory not created: " + name)
                # normal ANCOM/BC/BC2 level dirs must contain the exported html
                for rel in res["outputs"]:
                    if rel.endswith("/"):
                        self.assertTrue(os.path.isfile(
                            os.path.join(res["root"], rel, "index.html")),
                            "normal branch missing index.html in " + rel)

    def test_ancom_one_taxon_warning_branch(self):
        cfg = self.q2_config()
        contents = {
            "intermediates/qiime2/categories_all.txt": "group\n",
            "intermediates/qiime2/categories_pairwise.txt": "group\n",
        }
        expected_dirs = {
            "qiime2_ancom": 5,
            "qiime2_ancombc": 10,
            "qiime2_ancombc2": 5,
        }
        for name, ndirs in expected_dirs.items():
            with self.subTest(rule=name):
                res = self.run_rule(
                    name, cfg=cfg, contents=contents,
                    workspace_files=self.q2_workspace_files(),
                    extra_env={"STUB_BIOM_ROWS": "1"},
                )
                self.assertEqual(res["rc"], 0,
                                 "%s one-taxon branch failed:\n%s\n%s" % (
                                     name, res["err"], res["out"]))
                level_dirs = [o for o in res["outputs"] if o.endswith("/")]
                self.assertEqual(len(level_dirs), ndirs)
                for rel in level_dirs:
                    path = os.path.join(res["root"], rel)
                    self.assertTrue(os.path.isdir(path), rel)
                    warn = os.path.join(path, "WARNING.txt")
                    self.assertTrue(os.path.isfile(warn), "missing warning: " + rel)
                    with open(warn) as fh:
                        self.assertIn("less than two rows", fh.read())
                    self.assertFalse(os.path.exists(os.path.join(path, "index.html")),
                                     "unexpected html in warning branch: " + rel)
                for rel in res["outputs"]:
                    if not rel.endswith("/"):
                        path = os.path.join(res["root"], rel)
                        self.assertTrue(os.path.isfile(path), rel)
                        self.assertGreater(os.path.getsize(path), 0, rel)
                cmd = {
                    "qiime2_ancom": "composition ancom ",
                    "qiime2_ancombc": "composition ancombc ",
                    "qiime2_ancombc2": "composition ancombc2 ",
                }[name]
                self.assertEqual(res["log"].count(cmd), 1,
                                 "level analyses unexpectedly ran in warning branch")

    def test_qiime2_empty_category_warning_branches(self):
        cfg = self.q2_config()
        cases = [
            ("qiime2_diversity_beta", {
                "intermediates/qiime2/categories_all.txt": "",
                "intermediates/qiime2/categories_pairwise.txt": "",
            }),
            ("qiime2_ancom", {
                "intermediates/qiime2/categories_all.txt": "",
                "intermediates/qiime2/categories_pairwise.txt": "",
            }),
            ("qiime2_ancombc", {
                "intermediates/qiime2/categories_all.txt": "",
                "intermediates/qiime2/categories_pairwise.txt": "",
            }),
            ("qiime2_ancombc2", {
                "intermediates/qiime2/categories_all.txt": "",
                "intermediates/qiime2/categories_pairwise.txt": "",
            }),
        ]
        for name, contents in cases:
            with self.subTest(rule=name):
                res = self.run_rule(name, cfg=cfg, contents=contents,
                                    workspace_files=self.q2_workspace_files())
                self.assertEqual(res["rc"], 0, res["err"])
                self.assertIn("WARNING: no suitable metadata", res["err"])
                self.assertNotIn("qiime ", res["log"],
                                 "empty-category branch must not call qiime")
                # The engine validates that every declared output exists;
                # the empty-category branch emits explicit warning
                # artifacts instead of exiting 0 with no outputs.
                for rel in res["outputs"]:
                    path = os.path.join(res["root"], rel)
                    if rel.endswith("/"):
                        self.assertTrue(os.path.isdir(path), "missing dir: " + rel)
                        warn = os.path.join(path, "WARNING.txt")
                        self.assertTrue(os.path.isfile(warn), "missing warning: " + rel)
                        with open(warn) as fh:
                            self.assertIn("WARNING: no suitable metadata", fh.read())
                    else:
                        self.assertTrue(os.path.isfile(path), "missing placeholder: " + rel)
                        self.assertGreater(os.path.getsize(path), 0, "empty placeholder: " + rel)
                        with open(path) as fh:
                            body = fh.read()
                        self.assertIn("WARNING: no suitable metadata", body)
                        if rel.endswith(".html"):
                            self.assertIn("<html", body)
                        elif rel.endswith(".svg"):
                            self.assertIn("<svg", body)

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
            if not rule["scatter"]:
                with self.subTest(rule=name):
                    res = self.run_rule(name, cfg=cfg, workspace_files=ws)
                    self.assertEqual(res["rc"], 0,
                                     "%s failed:\n%s\n%s" % (name, res["err"], res["out"]))
                    self.assert_outputs(res)
                    self.assertTrue(os.path.isdir(
                        os.path.join(res["root"], "work", name)))
                continue
            var, source = rule["scatter"]
            regions = [v.strip() for v in str(cfg[source[len("config."):]]).split(",")]
            # One shared workspace for all regions: concurrent region
            # instances must coexist in work/<rule>/<region> and outputs.
            root = harness.new_workspace()
            self.addCleanup(shutil.rmtree, root)
            for path, data in ws.items():
                full = os.path.join(root, path)
                os.makedirs(os.path.dirname(full), exist_ok=True)
                with open(full, "w") as fh:
                    fh.write(data)
            jobs = []
            all_inputs = []
            for region in regions:
                shell, inputs, outputs = harness.render_rule(
                    rule, cfg, region=region)
                all_inputs.extend(inputs)
                log_path = os.path.join(root, "stub-%s.log" % region)
                open(log_path, "w").close()
                jobs.append((region, shell, outputs, log_path))
            harness.create_inputs(root, all_inputs)
            harness.install_stubs(os.path.join(root, ".stubbin"))

            def run_one(job):
                region, shell, outputs, log_path = job
                rc, out, err = harness.run_shell(shell, root, log_path=log_path)
                with open(log_path) as fh:
                    log = fh.read()
                return region, rc, out, err, log, outputs

            with ThreadPoolExecutor(max_workers=len(regions)) as pool:
                results = list(pool.map(run_one, jobs))
            for region, rc, out, err, log, outputs in results:
                with self.subTest(rule=name, region=region):
                    self.assertEqual(rc, 0,
                                     "%s (%s) failed:\n%s\n%s" % (name, region, err, out))
                    self.assert_outputs({"root": root, "outputs": outputs})
                    self.assertTrue(os.path.isdir(
                        os.path.join(root, "work", name, region)))
                    for rel in outputs:
                        self.assertIn(region, rel)
            # all regions' outputs coexist after concurrent execution
            for region, _, _, _, _, outputs in results:
                for rel in outputs:
                    self.assertTrue(os.path.exists(os.path.join(root, rel)),
                                    "missing region output: " + rel)

    def test_sidle_tablerecon_exact_filtered_path(self):
        cfg = self.sidle_config()
        res = self.run_rule("sidle_tablerecon", cfg=cfg,
                            workspace_files={"fixtures/ref_tree.qza": "TREE-QZA\n"})
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn("--i-regional-table V4_table.filtered.qza", res["log"])
        self.assertIn("--i-regional-table V1V3_table.filtered.qza", res["log"])
        self.assertNotIn(".qza.filtered.qza", res["log"])
        for region in ("V4", "V1V3"):
            self.assertTrue(os.path.isfile(os.path.join(
                res["root"], "work", "sidle_tablerecon",
                "%s_table.filtered.qza" % region)))

    def test_sidle_tablerecon_metadata_absolute_and_tilde_paths(self):
        """Shell-level metadata path resolver checks for sidle_tablerecon.

        metadata_file is consumed in-shell by sidle_tablerecon (not declared
        in its input); rules that declare metadata_file as an input are
        covered by the engine preflight contract in test_engine_paths.py.
        """
        for form in ("absolute", "tilde"):
            with self.subTest(form=form):
                tmp = tempfile.mkdtemp(prefix="oxo-sidle-meta-%s-" % form)
                self.addCleanup(shutil.rmtree, tmp, True)
                if form == "absolute":
                    meta_path = os.path.join(tmp, "metadata.tsv")
                    extra = {}
                else:
                    meta_path = os.path.join(tmp, "refs", "metadata.tsv")
                    extra = {"HOME": tmp}
                os.makedirs(os.path.dirname(meta_path), exist_ok=True)
                with open(meta_path, "w") as fh:
                    fh.write("sample\tgroup\nS1\tA\n")
                cfg = self.sidle_config()
                cfg["metadata_file"] = (
                    meta_path if form == "absolute"
                    else "~/refs/metadata.tsv")
                res = self.run_rule(
                    "sidle_tablerecon", cfg=cfg,
                    workspace_files={"fixtures/ref_tree.qza": "TREE-QZA\n"},
                    extra_env=extra)
                self.assertEqual(res["rc"], 0, res["err"])
                self.assertIn("feature-table summarize", res["log"])
                if form == "absolute":
                    self.assertIn(meta_path, res["log"])
                else:
                    self.assertIn(os.path.join(tmp, "refs", "metadata.tsv"),
                                  res["log"])

    def test_sidle_reference_paths_absolute_and_tilde(self):
        """sidle_ref_tax_custom (declared input) must be relative/absolute;
        shell-only sidle_ref_seq_custom/aln_custom also support tilde."""
        for form in ("relative", "absolute"):
            with self.subTest(form=form):
                tmp = tempfile.mkdtemp(prefix="oxo-sidle-ref-%s-" % form)
                self.addCleanup(shutil.rmtree, tmp, True)
                if form == "absolute":
                    base = os.path.join(tmp, "refs")
                    os.makedirs(base)
                    for name in ("db_taxonomy.txt", "db_sequences.fasta",
                                 "db_aligned.fasta"):
                        with open(os.path.join(base, name), "w") as fh:
                            fh.write("REF-%s\n" % name)
                    prefix = base + os.sep
                    extra = {}
                else:
                    prefix = "test/fixtures/sidle/"
                    extra = {}
                cfg = self.sidle_config()
                cfg.update(
                    sidle_ref_tax_custom=prefix + "db_taxonomy.txt",
                    sidle_ref_seq_custom=prefix + "db_sequences.fasta",
                    sidle_ref_aln_custom=prefix + "db_aligned.fasta",
                )
                ws = {"fixtures/ref_tree.qza": "TREE-QZA\n"}
                res = self.run_rule("sidle_db_prep", cfg=cfg,
                                    workspace_files=ws, extra_env=extra)
                self.assertEqual(res["rc"], 0, res["err"])
                self.assert_outputs(res)
                res = self.run_rule("sidle_indbaligned", cfg=cfg,
                                    workspace_files=ws, extra_env=extra)
                self.assertEqual(res["rc"], 0, res["err"])
                self.assert_outputs(res)

        # shell-only tilde config paths with an absolute declared tax input
        tmp = tempfile.mkdtemp(prefix="oxo-sidle-ref-tilde-")
        self.addCleanup(shutil.rmtree, tmp, True)
        base = os.path.join(tmp, "refs")
        os.makedirs(base)
        for name in ("db_taxonomy.txt", "db_sequences.fasta",
                     "db_aligned.fasta"):
            with open(os.path.join(base, name), "w") as fh:
                fh.write("REF-%s\n" % name)
        cfg = self.sidle_config()
        cfg.update(
            sidle_ref_tax_custom=os.path.join(base, "db_taxonomy.txt"),
            sidle_ref_seq_custom="~/refs/db_sequences.fasta",
            sidle_ref_aln_custom="~/refs/db_aligned.fasta",
        )
        ws = {"fixtures/ref_tree.qza": "TREE-QZA\n"}
        res = self.run_rule("sidle_db_prep", cfg=cfg, workspace_files=ws,
                            extra_env={"HOME": tmp})
        self.assertEqual(res["rc"], 0, res["err"])
        self.assert_outputs(res)
        res = self.run_rule("sidle_indbaligned", cfg=cfg,
                            workspace_files=ws, extra_env={"HOME": tmp})
        self.assertEqual(res["rc"], 0, res["err"])
        self.assert_outputs(res)

    def test_qiime2_sidle_shell_contracts(self):
        for name, rule in sorted(self.rules.items()):
            if not (name.startswith("qiime2_") or name.startswith("sidle_")):
                continue
            sh = rule["shell"]
            with self.subTest(rule=name):
                self.assertIn("set -euo pipefail", sh)
                self.assertIn("trap cleanup_outputs EXIT", sh)
                self.assertIn("mkdir -p", sh)
                if "qiime " in sh:
                    self.assertIn('export XDG_CONFIG_HOME="$ROOT/', sh)
                    self.assertIn('export MPLCONFIGDIR="$ROOT/', sh)
                    self.assertIn('export NUMBA_CACHE_DIR="$ROOT/', sh)
                self.assertNotIn("mapfile", sh)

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
