#!/usr/bin/env python3
"""Static pin audit for every conda environment spec in envs/.

Every direct conda dependency must carry a version constraint (channel
prefixes are allowed); every pip dependency must be an exact == pin or an
immutable VCS URL pinned to a full commit hash.  Mutation tests verify that
unpinned conda and pip entries are rejected.
"""
import glob
import os
import re
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

EXPECTED_PINS = {
    "envs/dada2.yaml": {"r-digest": "0.6.36"},
    "envs/sbdiexport.yaml": {"r-lubridate": "1.7.8"},
    "envs/tse.yaml": {
        "bioconductor-biostrings": "2.70.1",
        "r-ape": "5.7_1",
    },
}


def parse_spec(text):
    """Return (conda_deps, pip_deps) as lists of stripped dependency strings."""
    conda = []
    pip = []
    in_deps = False
    in_pip = False
    dep_indent = None
    pip_indent = None
    for raw in text.splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        indent = len(raw) - len(raw.lstrip())
        if indent == 0:
            in_deps = raw.split("#", 1)[0].strip() == "dependencies:"
            in_pip = False
            dep_indent = None
            pip_indent = None
            continue
        if not in_deps:
            continue
        stripped = raw.strip()
        if stripped in ("pip:", "- pip:"):
            in_pip = True
            pip_indent = indent
            continue
        if in_pip:
            if indent > pip_indent and stripped.startswith("- "):
                pip.append(stripped[2:].strip())
                continue
            if indent <= pip_indent:
                in_pip = False
        if not stripped.startswith("- "):
            continue
        if dep_indent is None:
            dep_indent = indent
        if indent != dep_indent:
            continue
        conda.append(stripped[2:].strip())
    return conda, pip


def conda_pin(dep):
    """Return (name, version_spec) or None when the dependency is unpinned."""
    m = re.match(r"^(?:[A-Za-z0-9_.-]+::)?([A-Za-z0-9_.-]+)(.*)$", dep)
    if not m:
        return None
    name, rest = m.group(1), m.group(2).strip()
    m2 = re.match(r"^(==|=|>=|<=|!=|~=|>|<)\s*(\S+)$", rest)
    if not m2:
        return None
    spec = m2.group(2)
    if not spec or spec in ("*", ".*") or spec.endswith(".*"):
        return None
    return name.lower(), spec


def pip_ok(dep):
    if re.match(r"^[A-Za-z0-9_.-]+==[^\s]+$", dep):
        return True
    # VCS URL pinned to an immutable full commit hash (40 or 64 hex chars).
    if re.match(r"^(?:git\+)?https?://\S+@[0-9a-f]{40}(?:[0-9a-f]{24})?$", dep):
        return True
    return False


def audit_spec(text):
    violations = []
    conda, pip = parse_spec(text)
    for dep in conda:
        if conda_pin(dep) is None:
            violations.append("unpinned conda dependency: " + dep)
    for dep in pip:
        if not pip_ok(dep):
            violations.append("unpinned/mutable pip dependency: " + dep)
    return violations, conda, pip


class EnvPinAuditTests(unittest.TestCase):
    def test_all_env_specs_pinned(self):
        specs = sorted(glob.glob(os.path.join(REPO, "envs", "*.yaml")))
        self.assertGreaterEqual(len(specs), 20)
        for path in specs:
            with open(path) as fh:
                text = fh.read()
            violations, conda, pip = audit_spec(text)
            with self.subTest(spec=os.path.relpath(path, REPO)):
                self.assertEqual(violations, [])
                self.assertTrue(conda, "no conda dependencies parsed: " + path)
                # pip entries are only allowed when pinned/immutable
                for dep in pip:
                    self.assertTrue(pip_ok(dep), dep)

    def test_expected_pinned_dependencies(self):
        for rel, expected in EXPECTED_PINS.items():
            with open(os.path.join(REPO, rel)) as fh:
                violations, conda, _pip = audit_spec(fh.read())
            self.assertEqual(violations, [], rel)
            by_name = {}
            for dep in conda:
                parsed = conda_pin(dep)
                self.assertIsNotNone(parsed, dep)
                if parsed:
                    by_name[parsed[0]] = parsed[1]
            for name, version in expected.items():
                self.assertIn(name, by_name, "%s missing %s" % (rel, name))
                self.assertEqual(by_name[name], version, "%s %s" % (rel, name))

    def test_mutation_unpinned_conda_detected(self):
        good = "channels:\n  - conda-forge\ndependencies:\n  - r-digest=0.6.39\n"
        bad = "channels:\n  - conda-forge\ndependencies:\n  - r-digest\n"
        self.assertEqual(audit_spec(good)[0], [])
        self.assertTrue(any("r-digest" in v for v in audit_spec(bad)[0]))
        wildcard = "dependencies:\n  - r-ape=5.7.*\n"
        self.assertTrue(audit_spec(wildcard)[0])

    def test_mutation_unpinned_pip_detected(self):
        good = (
            "dependencies:\n"
            "  - pip:\n"
            "      - git+https://github.com/jwdebelius/q2-sidle.git@"
            "35589ef2df684df597369ed722dc31e84208a3b2\n"
            "  - dask=2022.2.1\n"
        )
        bad_git = (
            "dependencies:\n"
            "  - pip:\n"
            "      - git+https://github.com/jwdebelius/q2-sidle.git\n"
        )
        bad_name = "dependencies:\n  - pip:\n      - pandas\n"
        self.assertEqual(audit_spec(good)[0], [])
        self.assertTrue(audit_spec(bad_git)[0])
        self.assertTrue(audit_spec(bad_name)[0])

    def test_nested_pip_not_treated_as_conda(self):
        spec = (
            "dependencies:\n"
            "  - dask=2022.2.1\n"
            "  - pip:\n"
            "      - git+https://github.com/jwdebelius/q2-sidle.git@"
            "35589ef2df684df597369ed722dc31e84208a3b2\n"
        )
        conda, pip = parse_spec(spec)
        self.assertEqual(conda, ["dask=2022.2.1"])
        self.assertEqual(len(pip), 1)


if __name__ == "__main__":
    unittest.main()
