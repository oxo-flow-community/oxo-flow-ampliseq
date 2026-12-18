#!/usr/bin/env python3
"""Unit and mutation tests for check_no_container_directives.py.

Runs on Python 3.6+ without third-party packages.  Every mutation is checked
against both the tomllib reader (when available) and the fallback scanner.
"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPT = os.path.join(HERE, "check_no_container_directives.py")
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import check_no_container_directives as guard  # noqa: E402

BASE = '[[rules]]\nname = "demo"\n'
ENV = '[rules.environment]\nconda = "envs/demo.yaml"\n'

CLEAN_CASES = {
    "conda env": BASE + ENV,
    "commented line directive": BASE + ENV + '# singularity = "docker://x"\n',
    "trailing comment": BASE + ENV.replace(
        'yaml"', 'yaml" # environment = { singularity = "docker://x" }'
    ),
    "literal triple-quoted shell": BASE + (
        "description = \"docker = singularity = string value\"\n"
        "shell = '''\n"
        "[rules.environment]\nsingularity = \"docker://inside-shell\"\n"
        "'''\n"
    ) + ENV,
    "basic triple-quoted shell": BASE + (
        'shell = """\n'
        'environment = { singularity = "docker://inside-shell" }\n'
        '"""\n'
    ) + ENV,
    "commented inline table": BASE + (
        '# environment = { "singularity" = "docker://commented" }\n'
    ) + ENV,
}

BAD_CASES = {
    "line-start": BASE + '[rules.environment]\nsingularity = "docker://x"\n',
    "line-start docker": BASE + '[rules.environment]\ndocker = "docker://d"\n',
    "tabs single quotes": BASE
    + "[rules.environment]\nsingularity\t=\t'docker://s'\n",
    "inline table": BASE
    + 'environment = { singularity = "docker://x" }\n',
    "inline table with conda": BASE
    + 'environment = { conda = "envs/demo.yaml", singularity = "docker://x" }\n',
    "inline quoted key": BASE
    + 'environment = { "docker" = "docker://q" }\n',
    "quoted key double": BASE
    + '[rules.environment]\n"singularity" = "docker://y"\n',
    "quoted key single": BASE
    + "[rules.environment]\n'singularity' = 'docker://y'\n",
    "dotted key": BASE + 'environment.singularity = "docker://z"\n',
    "dotted quoted key": BASE
    + 'environment."singularity" = "docker://z"\n',
    "environment subtable": BASE
    + '[rules.environment.singularity]\nvalue = "docker://t"\n',
}


class GuardTests(unittest.TestCase):
    def modes(self):
        modes = ["fallback"]
        if guard.tomllib is not None:
            modes.insert(0, "toml")
        return modes

    def test_clean_cases(self):
        for label, text in sorted(CLEAN_CASES.items()):
            for mode in self.modes():
                with self.subTest(case=label, mode=mode):
                    self.assertEqual(guard.scan_text(text, force=mode), [])

    def test_mutations_detected(self):
        for label, text in sorted(BAD_CASES.items()):
            for mode in self.modes():
                with self.subTest(case=label, mode=mode):
                    found = guard.scan_text(text, force=mode)
                    self.assertTrue(found, "not detected: %s (%s)" % (label, mode))
                    self.assertTrue(
                        any("singularity" in path or "docker" in path
                            for path, _line in found),
                        "unexpected paths: %r" % (found,),
                    )

    def test_clean_repo_file(self):
        main = os.path.join(REPO, "main.oxoflow")
        with open(main, "r") as handle:
            text = handle.read()
        for mode in self.modes():
            with self.subTest(mode=mode):
                self.assertEqual(guard.scan_text(text, force=mode), [])

    def test_cli_clean_repo(self):
        proc = subprocess.run(
            [sys.executable, SCRIPT],
            cwd=REPO,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)

    def test_cli_explicit_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            clean = os.path.join(tmp, "clean.oxoflow")
            bad = os.path.join(tmp, "bad.oxoflow")
            with open(clean, "w") as handle:
                handle.write(BASE + ENV)
            with open(bad, "w") as handle:
                handle.write(BAD_CASES["inline table"])
            ok = subprocess.run(
                [sys.executable, SCRIPT, clean],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            failed = subprocess.run(
                [sys.executable, SCRIPT, bad],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            self.assertEqual(ok.returncode, 0, ok.stderr)
            self.assertEqual(failed.returncode, 1, failed.stderr)
            self.assertIn("container directive", failed.stdout + failed.stderr)

    def test_tracked_scope_ignores_untracked(self):
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.check_call(["git", "init", "-q"], cwd=tmp)
            clean = os.path.join(tmp, "main.oxoflow")
            bad = os.path.join(tmp, "bad.oxoflow")
            with open(clean, "w") as handle:
                handle.write(BASE + ENV)
            with open(bad, "w") as handle:
                handle.write(BAD_CASES["line-start"])
            subprocess.check_call(["git", "add", "main.oxoflow"], cwd=tmp)
            ok = subprocess.run(
                [sys.executable, SCRIPT],
                cwd=tmp,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            self.assertEqual(ok.returncode, 0, ok.stderr + ok.stdout)
            subprocess.check_call(["git", "add", "bad.oxoflow"], cwd=tmp)
            failed = subprocess.run(
                [sys.executable, SCRIPT],
                cwd=tmp,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            self.assertEqual(failed.returncode, 1, failed.stderr + failed.stdout)


if __name__ == "__main__":
    unittest.main()
