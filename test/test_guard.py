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


import re

import rule_harness as harness


class StrictShellGuardTests(unittest.TestCase):
    """Static guard: every rule shell is strict and scratch-safe."""

    def offenders(self, rules):
        bad = []
        for name, rule in sorted(rules.items()):
            shell = rule["shell"]
            lines = [line.strip() for line in shell.splitlines()
                     if line.strip() and not line.strip().startswith("#")]
            if not lines or lines[0] != "set -euo pipefail":
                bad.append("strict:" + name)
            if re.search(r'\$ROOT/\{input\[', shell) or re.search(
                    r'\$ROOT/\{config\.', shell):
                bad.append("root-prefixed-input:" + name)
            if "resolve_input_path" in shell and \
                    '. "$ROOT/scripts/resolve_input_path.sh"' not in shell:
                bad.append("missing-resolver-source:" + name)
            declared_inputs = set(rule.get("input", []))
            for ref in re.findall(
                    r'\$ROOT/scripts/([A-Za-z0-9_.\-]+)', shell):
                if "scripts/" + ref not in declared_inputs:
                    bad.append("unlinked-script:%s:%s" % (name, ref))
            if "work/" in shell and "mktemp" not in shell:
                cleared = bool(re.search(
                    r"rm -rf[^\n]*(?:work/|\$WRK|\$WORK|\$ROOT/work/)", shell))
                if not cleared and "run_chunked_taxonomy.sh" in shell:
                    cleared = True
                if not cleared:
                    cleared = bool(re.search(r"rm -f[^\n]*work/", shell))
                if not cleared:
                    bad.append("scratch:" + name)
            if re.search(r"\$\(\s*ls\b[^)]*\|", shell):
                bad.append("ls-pipe:" + name)
        return bad

    def test_all_rules_strict_and_scratch_safe(self):
        rules = harness.load_rules()
        self.assertGreaterEqual(len(rules), 100)
        self.assertEqual(self.offenders(rules), [])

    def test_mutation_missing_strict_mode_is_detected(self):
        with open(os.path.join(REPO, "main.oxoflow"), "r") as handle:
            text = handle.read()
        self.assertIn("set -euo pipefail", text)
        mutated = text.replace("set -euo pipefail", "", 1)
        self.assertNotEqual(mutated, text)
        rules = harness.load_rules(mutated)
        self.assertTrue(any(item.startswith("strict:")
                            for item in self.offenders(rules)))

    def test_mutation_uncleared_work_scratch_is_detected(self):
        with open(os.path.join(REPO, "main.oxoflow"), "r") as handle:
            text = handle.read()
        needle = 'SCRATCH=$(mktemp -d "$ROOT/work/.pplace_clustalo_align.XXXXXX")'
        self.assertIn(needle, text)
        mutated = text.replace(
            needle, 'SCRATCH="$ROOT/work/pplace_clustalo_align"', 1)
        self.assertNotEqual(mutated, text)
        rules = harness.load_rules(mutated)
        self.assertIn("scratch:pplace_clustalo_align", self.offenders(rules))

    def test_mutation_command_substitution_pipeline_is_detected(self):
        # Restore the baseline A1 `ls | tr` glob construction in the real
        # dada2_merge shell and confirm the guard flags that rule.
        with open(os.path.join(REPO, "main.oxoflow"), "r") as handle:
            text = handle.read()
        needle = 'if [ "{config.merge_runs}" = "true" ]; then'
        self.assertIn(needle, text)
        mutated = text.replace(
            needle,
            'x="$(ls results/dada2/*.stats.tsv | tr \'\\n\' \' \')"\n' + needle,
            1)
        self.assertNotEqual(mutated, text)
        rules = harness.load_rules(mutated)
        self.assertIn("ls-pipe:dada2_merge", self.offenders(rules))

    def test_mutation_root_prefixed_input_is_detected(self):
        # Restore the review D1 old `"$ROOT/{input[N]}"` copy in a real
        # hardened rule; the guard must flag that rule.
        with open(os.path.join(REPO, "main.oxoflow"), "r") as handle:
            text = handle.read()
        needle = '"$(resolve_input_path "{input[1]}")" "$SCRATCH/refseq.fasta"'
        self.assertIn(needle, text)
        mutated = text.replace(
            needle, '"$ROOT/{input[1]}" "$SCRATCH/refseq.fasta"', 1)
        self.assertNotEqual(mutated, text)
        rules = harness.load_rules(mutated)
        self.assertIn("root-prefixed-input:pplace_clustalo_align",
                      self.offenders(rules))

    def test_mutation_missing_resolver_source_is_detected(self):
        with open(os.path.join(REPO, "main.oxoflow"), "r") as handle:
            text = handle.read()
        needle = '. "$ROOT/scripts/resolve_input_path.sh"\n'
        self.assertIn(needle, text)
        mutated = text.replace(needle, "", 1)
        self.assertNotEqual(mutated, text)
        rules = harness.load_rules(mutated)
        self.assertTrue(any(
            item.startswith("missing-resolver-source:")
            for item in self.offenders(rules)))

    def test_mutation_missing_script_input_is_detected(self):
        # Removing a resolver script from a rule's declared inputs breaks the
        # engine's --workdir source linking; the guard must flag it.
        with open(os.path.join(REPO, "main.oxoflow"), "r") as handle:
            text = handle.read()
        needle = ('input = ["results/dada2/ASV_seqs.fasta", '
                  '"{config.pplace_aln}", "scripts/resolve_input_path.sh"]')
        self.assertIn(needle, text)
        mutated = text.replace(
            needle,
            'input = ["results/dada2/ASV_seqs.fasta", "{config.pplace_aln}"]',
            1)
        self.assertNotEqual(mutated, text)
        rules = harness.load_rules(mutated)
        self.assertIn(
            "unlinked-script:pplace_clustalo_align:resolve_input_path.sh",
            self.offenders(rules))


if __name__ == "__main__":
    unittest.main()
