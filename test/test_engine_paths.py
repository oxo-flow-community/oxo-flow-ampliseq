#!/usr/bin/env python3
"""Real-engine path contracts for config-supplied inputs.

* Declared rule inputs (metadata_file, pplace_*, *_ref_tax_custom, raw_dir,
  sidle_ref_tax_custom/tree) are preflighted by the engine with
  workdir.join(pattern): relative paths are resolved against the workflow
  root and absolute paths pass through, but '~' is NOT expanded.  These tests
  assert that relative and absolute config inputs run end-to-end, that a
  literal '~' declared input is rejected by engine preflight with the
  documented error, and that shell-only config paths (e.g. qiime_classifier
  on input=[] rules) do support '~' through the shell resolver.
* --workdir mode: scripts invoked via dynamic "$ROOT/scripts/..." paths
  (including the resolver helper) must be declared as rule inputs so the
  engine source linker symlinks them into the workdir; plain relative
  interpreter invocations are auto-linked.  Tests build minimal workflows
  from the real rule shells and run them with an external --workdir.
"""
import copy
import gzip
import json
import os
import re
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

OXO = os.environ.get("OXO") or shutil.which("oxo-flow")
if not OXO:
    sys.stderr.write("OXO/oxo-flow binary not found\n")
    sys.exit(2)


def run_engine(args, env=None, timeout=180):
    proc = subprocess.Popen(
        [OXO] + args, cwd=REPO, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    out, err = proc.communicate(timeout=timeout)
    return proc.returncode, out + err


def write_mini_workflow(wf_name, rule_name, shell, inputs, outputs, config):
    """Write a minimal system-environment workflow in the repo root.

    Keeping the file in REPO makes REPO the workflow repo root so relative
    source inputs (scripts/, test/fixtures/) are resolvable and linkable.
    """
    cfg_lines = "\n".join(
        "%s = %s" % (k, json.dumps(v)) for k, v in sorted(config.items()))
    ins = "[" + ", ".join(json.dumps(i) for i in inputs) + "]"
    outs = "[" + ", ".join(json.dumps(o) for o in outputs) + "]"
    text = (
        '[workflow]\nname = "%s"\nversion = "0.1.0"\n'
        'description = "engine path contract test"\nauthor = "test"\n\n'
        '[config]\n%s\n\n'
        '[[rules]]\nname = "%s"\ndescription = "path contract"\n'
        'input = %s\noutput = %s\nshell = \'\'\'\n%s\n\'\'\'\n'
        'tags = ["test"]\n' % (wf_name, cfg_lines, rule_name, ins, outs, shell)
    )
    fd, path = tempfile.mkstemp(
        prefix=".engpaths-%s-" % wf_name, suffix=".oxoflow", dir=REPO)
    os.close(fd)
    with open(path, "w") as fh:
        fh.write(text)
    return path


def rendered_rule(name, cfg, sample=None):
    rules = harness.load_rules()
    shell, inputs, outputs = harness.render_rule(rules[name], cfg, sample=sample)
    return shell, inputs, outputs


def gzip_ref(path):
    with open(path, "rb") as fh:
        return gzip.decompress(fh.read())


class EnginePathContractTests(unittest.TestCase):
    def setUp(self):
        self.cfg = harness.parse_config()
        self.tmp = tempfile.mkdtemp(prefix="oxo-engpaths-")
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def _workdir(self, label="wd"):
        wd = os.path.join(self.tmp, label)
        os.makedirs(wd)
        return wd

    def _add_wf(self, path):
        self.addCleanup(lambda: os.path.exists(path) and os.unlink(path))
        return path

    def _stub_env(self):
        stubdir = os.path.join(self.tmp, "stubbin")
        if not os.path.isdir(stubdir):
            harness.install_stubs(stubdir)
        env = dict(os.environ)
        env["PATH"] = stubdir + os.pathsep + env.get("PATH", "")
        return env

    def test_declared_config_input_relative_absolute_and_tilde_preflight(self):
        rule = "sintax_format_db"
        # relative: repo fixture, engine links the declared source input
        cfg_r = copy.deepcopy(self.cfg)
        cfg_r["sintax_ref_tax_custom"] = "test/fixtures/sintax/ref.fa"
        shell, inputs, outputs = rendered_rule(rule, cfg_r)
        wf = self._add_wf(write_mini_workflow(
            "sintax-rel", "sintax_format_db", shell, inputs, outputs,
            {"sintax_ref_tax_custom": "test/fixtures/sintax/ref.fa"}))
        wd = self._workdir("wd-rel")
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd])
        self.assertEqual(rc, 0, log[-3000:])
        for rel in outputs:
            self.assertTrue(os.path.isfile(os.path.join(wd, rel)), rel)
        with open(os.path.join(REPO, "test/fixtures/sintax/ref.fa"), "rb") as fh:
            ref_bytes = fh.read()
        self.assertEqual(gzip_ref(os.path.join(wd, outputs[0])), ref_bytes)
        link = os.path.join(wd, "scripts", "resolve_input_path.sh")
        self.assertTrue(os.path.islink(link), "resolver not linked in workdir")
        self.assertTrue(os.path.realpath(link).startswith(REPO + os.sep))

        # absolute: temp fixture outside the repo passes engine preflight
        abs_ref = os.path.join(self.tmp, "abs_ref.fa")
        with open(abs_ref, "w") as fh:
            fh.write(">ASV_ABS;tax=k:Fungi\nACGTABS\n")
        cfg_a = copy.deepcopy(self.cfg)
        cfg_a["sintax_ref_tax_custom"] = abs_ref
        shell, inputs, outputs = rendered_rule(rule, cfg_a)
        wf = self._add_wf(write_mini_workflow(
            "sintax-abs", "sintax_format_db", shell, inputs, outputs,
            {"sintax_ref_tax_custom": abs_ref}))
        wd = self._workdir("wd-abs")
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd])
        self.assertEqual(rc, 0, log[-3000:])
        self.assertEqual(
            gzip_ref(os.path.join(wd, outputs[0])),
            b">ASV_ABS;tax=k:Fungi\nACGTABS\n")

        # tilde: engine preflight rejects ~ before any shell/resolver runs
        home = os.path.join(self.tmp, "home")
        os.makedirs(os.path.join(home, "refs"))
        with open(os.path.join(home, "refs", "ref.fa"), "w") as fh:
            fh.write(">ASV_TILDE;tax=k:Fungi\nACGTTILDE\n")
        cfg_t = copy.deepcopy(self.cfg)
        cfg_t["sintax_ref_tax_custom"] = "~/refs/ref.fa"
        shell, inputs, outputs = rendered_rule(rule, cfg_t)
        wf = self._add_wf(write_mini_workflow(
            "sintax-tilde", "sintax_format_db", shell, inputs, outputs,
            {"sintax_ref_tax_custom": "~/refs/ref.fa"}))
        env = dict(os.environ)
        env["HOME"] = home
        wd = self._workdir("wd-tilde")
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd], env=env)
        self.assertNotEqual(rc, 0)
        self.assertIn(
            "rule 'sintax_format_db': input '~/refs/ref.fa' does not exist "
            "and no rule produces it", log)
        for rel in outputs:
            self.assertFalse(os.path.exists(os.path.join(wd, rel)), rel)
        rc, log = run_engine(["dry-run", wf], env=env)
        self.assertIn("~/refs/ref.fa", log)

    def test_real_workflow_metadata_file_preflight_boundary(self):
        with open(os.path.join(REPO, "main.oxoflow")) as fh:
            main = fh.read()
        meta_src = os.path.join(REPO, "test/fixtures/metadata.tsv")
        home = os.path.join(self.tmp, "home")
        os.makedirs(os.path.join(home, "refs"))
        abs_meta = os.path.join(self.tmp, "metadata_abs.tsv")
        shutil.copy(meta_src, abs_meta)
        shutil.copy(meta_src, os.path.join(home, "refs", "metadata.tsv"))
        env = dict(os.environ)
        env["HOME"] = home

        def variant(label, value, enable_sbdi):
            text = re.sub(
                r"(?m)^metadata_file = .*$",
                "metadata_file = %s" % json.dumps(value), main, count=1)
            if enable_sbdi:
                text = re.sub(
                    r"(?m)^sbdiexport = .*$", "sbdiexport = true",
                    text, count=1)
            fd, path = tempfile.mkstemp(
                prefix=".engpaths-meta-%s-" % label, suffix=".oxoflow",
                dir=REPO)
            os.close(fd)
            with open(path, "w") as fh:
                fh.write(text)
            self.addCleanup(
                lambda p=path: os.path.exists(p) and os.unlink(p))
            return path

        abs_wf = variant("abs", abs_meta, False)
        rc, log = run_engine(
            ["dry-run", abs_wf, "--samples", "first:1"], env=env)
        self.assertEqual(rc, 0, log[-3000:])
        self.assertNotIn("workflow-level inputs missing", log)

        tilde_wf = variant("tilde", "~/refs/metadata.tsv", True)
        rc, log = run_engine(
            ["dry-run", tilde_wf, "--samples", "first:1"], env=env)
        # v0.36.1 reports the missing workflow-level input as a warning
        # (rc 0); v0.38.0 fails the dry-run (rc 1).  The run preflight below
        # is a hard error on both engines.
        self.assertIn(rc, (0, 1), log[-2000:])
        self.assertIn(
            "workflow-level inputs missing (block every sample): "
            "~/refs/metadata.tsv", log)
        wd = self._workdir("wd-meta")
        rc, log = run_engine(
            ["run", tilde_wf, "--target", "sbdiexport",
             "--samples", "first:1", "--skip-env-setup",
             "--no-report-snapshot", "--workdir", wd], env=env)
        self.assertNotEqual(rc, 0)
        self.assertIn(
            "rule 'sbdiexport': input '~/refs/metadata.tsv' does not exist "
            "and no rule produces it", log)

    def test_shell_only_tilde_config_path_runs_through_engine(self):
        home = os.path.join(self.tmp, "home")
        os.makedirs(os.path.join(home, "refs"))
        with open(os.path.join(home, "refs", "classifier.qza"), "w") as fh:
            fh.write("CLF-TILDE\n")
        cfg = copy.deepcopy(self.cfg)
        cfg["qiime_classifier"] = "~/refs/classifier.qza"
        shell, inputs, outputs = rendered_rule("qiime2_preptax", cfg)
        wf = self._add_wf(write_mini_workflow(
            "preptax-tilde", "qiime2_preptax", shell, inputs, outputs,
            {"qiime_classifier": "~/refs/classifier.qza"}))
        wd = self._workdir("wd-preptax")
        env = dict(os.environ)
        env["HOME"] = home
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd], env=env)
        self.assertEqual(rc, 0, log[-3000:])
        out = os.path.join(wd, outputs[0])
        self.assertTrue(os.path.isfile(out), out)
        with open(out) as fh:
            self.assertEqual(fh.read(), "CLF-TILDE\n")
        scripts = sorted(os.listdir(os.path.join(wd, "scripts")))
        self.assertIn("resolve_input_path.sh", scripts)
        self.assertIn("taxref_reformat_qiime_silva138.sh", scripts)

    def test_workdir_links_declared_scripts_and_plain_script_invocations(self):
        # phyloseq: resolver + R script + sourced rank_columns.R are declared
        # inputs and must all be symlinked into the external --workdir.
        meta = os.path.join(self.tmp, "metadata.tsv")
        with open(meta, "w") as fh:
            fh.write("sample\tgroup\nS1\tA\n")
        cfg = copy.deepcopy(self.cfg)
        cfg["metadata_file"] = meta
        shell, inputs, outputs = rendered_rule("phyloseq", cfg)
        wf = self._add_wf(write_mini_workflow(
            "phyloseq-wd", "phyloseq", shell, inputs, outputs,
            {"metadata_file": meta}))
        wd = self._workdir("wd-phyloseq")
        data_inputs = [i for i in inputs if not i.startswith("scripts/")]
        harness.create_inputs(wd, data_inputs, {})
        stubdir = os.path.join(self.tmp, "stubbin")
        harness.install_stubs(stubdir)
        env = dict(os.environ)
        env["PATH"] = stubdir + os.pathsep + env.get("PATH", "")
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd], env=env)
        self.assertEqual(rc, 0, log[-3000:])
        out = os.path.join(wd, outputs[0])
        self.assertTrue(os.path.isfile(out), out)
        self.assertGreater(os.path.getsize(out), 0)
        for script in ("resolve_input_path.sh", "phyloseq.R",
                       "rank_columns.R"):
            link = os.path.join(wd, "scripts", script)
            self.assertTrue(os.path.islink(link),
                            "missing workdir symlink: " + script)
            self.assertTrue(
                os.path.realpath(link).startswith(REPO + os.sep), link)

        # cutadapt_summary: reverted plain relative interpreter invocation is
        # auto-linked by the engine in --workdir mode without script inputs.
        shell, inputs, outputs = rendered_rule("cutadapt_summary", self.cfg)
        self.assertNotIn('"$ROOT/scripts/', shell)
        wf = self._add_wf(write_mini_workflow(
            "cutadapt-summary-wd", "cutadapt_summary", shell, inputs, outputs,
            {}))
        wd = self._workdir("wd-cadapt-summary")
        harness.create_inputs(
            wd, [i for i in inputs if not i.startswith("scripts/")], {})
        env = dict(os.environ)
        env["PATH"] = stubdir + os.pathsep + env.get("PATH", "")
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd], env=env)
        self.assertEqual(rc, 0, log[-3000:])
        self.assertTrue(os.path.isfile(os.path.join(wd, outputs[0])))
        link = os.path.join(wd, "scripts", "cutadapt_summary.py")
        self.assertTrue(os.path.islink(link), "declared script not linked")
        self.assertTrue(os.path.realpath(link).startswith(REPO + os.sep))

    def test_workdir_nested_scripts_dada2_taxonomy_and_its(self):
        env = self._stub_env()
        cases = [
            (
                "dada2_taxonomy",
                {"dada_assign_chunksize": 2},
                {
                    "results/dada2/ASV_seqs.fasta":
                        ">ASV_1\nACGT\n>ASV_2\nACGT\n",
                    "intermediates/dada2/assignTaxonomy.fna": ">db\nACGT\n",
                    "intermediates/dada2/addSpecies.fna": ">db\nACGT\n",
                },
                ["run_chunked_taxonomy.sh", "dada2_assign_taxonomy.R",
                 "dada2_add_species.R"],
            ),
            (
                "dada2_taxonomy_its",
                {"cut_its": "full", "dada_assign_chunksize": 2},
                {
                    "intermediates/dada2/ASV_ITS_seqs.len.fasta":
                        ">ASV_1\nITS1\n>ASV_2\nITS2\n",
                    "results/dada2/ASV_seqs.fasta":
                        ">ASV_1\nFULL1\n>ASV_2\nFULL2\n>ASV_3\nFULL3\n",
                    "intermediates/dada2/assignTaxonomy.fna": ">db\nACGT\n",
                    "intermediates/dada2/addSpecies.fna": ">db\nACGT\n",
                },
                ["run_chunked_taxonomy.sh", "dada2_assign_taxonomy.R",
                 "dada2_add_species.R", "add_full_sequence_to_taxfile.R"],
            ),
        ]
        for name, changes, contents, needed in cases:
            with self.subTest(rule=name):
                cfg = copy.deepcopy(self.cfg)
                cfg.update(changes)
                shell, inputs, outputs = rendered_rule(name, cfg)
                wf = self._add_wf(write_mini_workflow(
                    name + "-wd", name, shell, inputs, outputs, changes))
                wd = self._workdir("wd-" + name)
                harness.create_inputs(
                    wd, [i for i in inputs if not i.startswith("scripts/")],
                    contents)
                rc, log = run_engine(
                    ["run", wf, "--skip-env-setup", "--no-report-snapshot",
                     "--workdir", wd], env=env)
                self.assertEqual(rc, 0, log[-3000:])
                for rel in outputs:
                    path = os.path.join(wd, rel)
                    self.assertTrue(os.path.isfile(path), rel)
                    self.assertGreater(os.path.getsize(path), 0, rel)
                for script in needed:
                    link = os.path.join(wd, "scripts", script)
                    self.assertTrue(os.path.islink(link),
                                    "nested script not linked: " + script)
                    self.assertTrue(
                        os.path.realpath(link).startswith(REPO + os.sep))
                self.assertFalse(
                    os.path.isdir(os.path.join(wd, "work", name)),
                    "rule scratch dir not cleaned: " + name)

    def test_workdir_representative_rule_classes(self):
        env = self._stub_env()
        # cutadapt: mktemp scratch, atomic publish, revcomp script linked
        cfg = copy.deepcopy(self.cfg)
        shell, inputs, outputs = rendered_rule("cutadapt", cfg, sample="S1")
        wf = self._add_wf(write_mini_workflow(
            "cutadapt-wd", "cutadapt", shell, inputs, outputs, {}))
        wd = self._workdir("wd-cutadapt")
        harness.create_inputs(
            wd, [i for i in inputs if not i.startswith("scripts/")], {})
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd], env=env)
        self.assertEqual(rc, 0, log[-3000:])
        for rel in outputs:
            self.assertTrue(os.path.isfile(os.path.join(wd, rel)), rel)
        self.assertEqual(
            [d for d in os.listdir(os.path.join(wd, "work"))
             if d.startswith(".cutadapt.")], [])
        self.assertTrue(os.path.islink(
            os.path.join(wd, "scripts", "revcomp.py")))

        # pplace_clustalo_align: resolver + clustalo stub
        aln = os.path.join(self.tmp, "ref.aln.fa")
        with open(aln, "w") as fh:
            fh.write(">ref\nACGT\n")
        cfg = copy.deepcopy(self.cfg)
        cfg["pplace_aln"] = aln
        shell, inputs, outputs = rendered_rule("pplace_clustalo_align", cfg)
        wf = self._add_wf(write_mini_workflow(
            "pplace-wd", "pplace_clustalo_align", shell, inputs, outputs,
            {"pplace_aln": aln}))
        wd = self._workdir("wd-pplace")
        harness.create_inputs(
            wd, [i for i in inputs if not i.startswith("scripts/")],
            {"results/dada2/ASV_seqs.fasta": ">q\nACGT\n"})
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd], env=env)
        self.assertEqual(rc, 0, log[-3000:])
        self.assertTrue(os.path.isfile(os.path.join(wd, outputs[0])))
        self.assertTrue(os.path.islink(
            os.path.join(wd, "scripts", "resolve_input_path.sh")))

        # qiime2_metadata_categories: plain R scripts + metadata input
        meta = os.path.join(self.tmp, "meta.tsv")
        with open(meta, "w") as fh:
            fh.write("sample\tgroup\nS1\tA\n")
        cfg = copy.deepcopy(self.cfg)
        cfg["metadata_file"] = meta
        shell, inputs, outputs = rendered_rule(
            "qiime2_metadata_categories", cfg)
        wf = self._add_wf(write_mini_workflow(
            "q2meta-wd", "qiime2_metadata_categories", shell, inputs,
            outputs, {"metadata_file": meta}))
        wd = self._workdir("wd-q2meta")
        harness.create_inputs(
            wd, [i for i in inputs if not i.startswith("scripts/")], {})
        rc, log = run_engine(
            ["run", wf, "--skip-env-setup", "--no-report-snapshot",
             "--workdir", wd], env=env)
        self.assertEqual(rc, 0, log[-3000:])
        for rel in outputs:
            path = os.path.join(wd, rel)
            self.assertTrue(os.path.isfile(path), rel)
            with open(path) as fh:
                self.assertIn("group", fh.read())
        for script in ("metadata_all.r", "metadata_pairwise.r"):
            self.assertTrue(os.path.islink(
                os.path.join(wd, "scripts", script)), script)


if __name__ == "__main__":
    unittest.main()
