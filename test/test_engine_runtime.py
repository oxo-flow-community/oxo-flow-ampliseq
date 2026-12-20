#!/usr/bin/env python3
"""Engine runtime validation for QIIME2 empty-category branches (finding 4).

Each rule shell is rendered from main.oxoflow and executed through the real
oxo-flow engine in a minimal system-environment workflow. The pre-fix shells
exited 0 without declared outputs, which the engine rejects as failed; the
fixed shells emit explicit WARNING artifacts for every declared output and
the engine reports success. A mutation test restores the exit-0/no-output
behaviour and asserts the engine fails, proving the test exercises the fix.
"""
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

CASES = ["qiime2_diversity_beta", "qiime2_ancom", "qiime2_ancombc", "qiime2_ancombc2"]


def render_shell(name, cfg):
    rule = harness.load_rules()[name]
    shell, inputs, outputs = harness.render_rule(rule, cfg)
    return shell, inputs, outputs


def write_workflow(path, name, shell, outputs):
    outputs_toml = "[" + ", ".join('"%s"' % o for o in outputs) + "]"
    text = (
        '[workflow]\nname = "empty-cat-runtime"\nversion = "0.1.0"\n'
        'description = "engine runtime test"\nauthor = "test"\n\n'
        '[config]\nrun_id = "1"\n\n'
        '[[rules]]\nname = "%s"\ndescription = "empty category branch"\n'
        'input = []\noutput = %s\nshell = \'\'\'\n%s\n\'\'\'\n'
        'tags = ["test"]\n' % (name, outputs_toml, shell)
    )
    with open(path, "w") as fh:
        fh.write(text)


def make_workspace(tmp, inputs):
    wd = os.path.join(tmp, "wd")
    os.makedirs(wd)
    os.symlink(os.path.join(REPO, "scripts"), os.path.join(wd, "scripts"))
    harness.create_inputs(wd, inputs, {
        "intermediates/qiime2/categories_all.txt": "",
        "intermediates/qiime2/categories_pairwise.txt": "",
    })
    return wd


def run_engine(wf, wd):
    proc = subprocess.Popen(
        [OXO, "run", wf, "--skip-env-setup", "--no-report-snapshot", "--workdir", wd],
        cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    out, err = proc.communicate(timeout=180)
    return proc.returncode, out + err


class EngineEmptyCategoryTests(unittest.TestCase):
    def setUp(self):
        self.cfg = harness.parse_config()

    def test_empty_category_branches_pass_engine_validation(self):
        for name in CASES:
            with self.subTest(rule=name):
                shell, inputs, outputs = render_shell(name, self.cfg)
                tmp = tempfile.mkdtemp(prefix="oxo-engine-%s-" % name)
                self.addCleanup(shutil.rmtree, tmp)
                wf = os.path.join(tmp, "mini.oxoflow")
                write_workflow(wf, name, shell, outputs)
                wd = make_workspace(tmp, inputs)
                rc, log = run_engine(wf, wd)
                self.assertEqual(rc, 0, "engine failed:\n" + log[-4000:])
                self.assertIn("1 succeeded", log)
                for rel in outputs:
                    path = os.path.join(wd, rel)
                    if rel.endswith("/"):
                        self.assertTrue(os.path.isdir(path), "missing dir: " + rel)
                        warn = os.path.join(path, "WARNING.txt")
                        self.assertTrue(os.path.isfile(warn), "missing warning: " + rel)
                        with open(warn) as fh:
                            self.assertIn("WARNING: no suitable metadata", fh.read())
                    else:
                        self.assertTrue(os.path.isfile(path), "missing file: " + rel)
                        self.assertGreater(os.path.getsize(path), 0, rel)
                        with open(path) as fh:
                            self.assertIn("WARNING: no suitable metadata", fh.read())

    def test_mutation_old_exit_zero_shell_fails_engine(self):
        for name in CASES:
            with self.subTest(rule=name):
                shell, inputs, outputs = render_shell(name, self.cfg)
                mutated = re.sub(
                    r'(?m)^\s*bash "\$ROOT/scripts/emit_empty_category_outputs\.sh".*\n',
                    "", shell)
                self.assertNotEqual(mutated, shell, "helper call not found in " + name)
                tmp = tempfile.mkdtemp(prefix="oxo-engine-mut-%s-" % name)
                self.addCleanup(shutil.rmtree, tmp)
                wf = os.path.join(tmp, "mini.oxoflow")
                write_workflow(wf, name, mutated, outputs)
                wd = make_workspace(tmp, inputs)
                rc, log = run_engine(wf, wd)
                self.assertNotEqual(rc, 0,
                                    "engine unexpectedly accepted missing outputs:\n" + log[-3000:])
                for rel in outputs:
                    self.assertFalse(os.path.exists(os.path.join(wd, rel)), rel)


if __name__ == "__main__":
    unittest.main()
