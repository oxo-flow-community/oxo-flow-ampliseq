#!/usr/bin/env python3
"""Static consistency checks for user-facing docs and CI pinning.

Covers the documentation claims that are easy to drift:
- README, metadata.json and .github/workflows/ci.yml pin the same verified
  oxo-flow v0.36.1 release artifact (tag commit 31233c53, x86_64 Linux
  tarball SHA-256 bd5bd067...), and the stale later-main build hash
  b6702d36 is not presented as that artifact.
- The README QIIME2 environment section names every conda environment used
  by a qiime2_* rule (including the dada2/sidle exceptions).
- test/run.sh and test/sidle_test.sh keep temporary workflow copies inside
  their mktemp directories, not in the checkout root.
"""
import os
import re
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

EXPECTED_VERSION = "v0.36.1"
EXPECTED_TAG_COMMIT = "31233c53"
EXPECTED_SHA = "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f"
RELEASE_URL_RE = re.compile(
    r"https://github\.com/Traitome/oxo-flow/releases/download/"
    r"v[0-9][^/\s]*/oxo-flow-v[0-9][^/\s]*-x86_64-unknown-linux-gnu\.tar\.gz"
)
SHA_LINE_RE = re.compile(
    r'echo "([0-9a-f]{64})  oxo-flow\.tar\.gz" \| sha256sum -c -'
)


def read(name):
    with open(os.path.join(REPO, name), "r", encoding="utf-8") as handle:
        return handle.read()


def qiime2_rule_envs(text):
    envs = {}
    blocks = re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]
    for block in blocks:
        name = re.search(r'(?m)^name = "([^"]+)"', block)
        if not name or not name.group(1).startswith("qiime2"):
            continue
        conda = re.search(r'(?m)^conda = "([^"]+)"', block)
        envs.setdefault(conda.group(1) if conda else None, []).append(name.group(1))
    return envs


class DocsConsistencyTests(unittest.TestCase):
    def test_release_pin_matches_across_readme_metadata_ci(self):
        readme = read("README.md")
        metadata = read("metadata.json")
        ci = read(".github/workflows/ci.yml")

        readme_urls = RELEASE_URL_RE.findall(readme)
        ci_urls = RELEASE_URL_RE.findall(ci)
        self.assertTrue(readme_urls, "README has no pinned release tarball URL")
        self.assertEqual(readme_urls, ci_urls)
        self.assertIn(EXPECTED_VERSION, readme_urls[0])
        self.assertIn(EXPECTED_VERSION, ci_urls[0])

        readme_shas = SHA_LINE_RE.findall(readme)
        ci_shas = SHA_LINE_RE.findall(ci)
        self.assertEqual(readme_shas, [EXPECTED_SHA])
        self.assertEqual(ci_shas, [EXPECTED_SHA])
        self.assertIn(EXPECTED_SHA, metadata)

        # Provenance must cite the verified release tag/build, not the later
        # +b6702d36 main snapshot that the tag does not contain.
        self.assertIn(EXPECTED_TAG_COMMIT, readme)
        self.assertIn(EXPECTED_TAG_COMMIT, metadata)
        for label, text in (("README.md", readme), ("metadata.json", metadata)):
            self.assertNotIn("b6702d36", text, "%s cites stale build hash" % label)

    def test_qiime2_section_names_every_qiime2_rule_env(self):
        envs = qiime2_rule_envs(read("main.oxoflow"))
        self.assertIn("envs/qiime2.yaml", envs)
        self.assertIn("envs/dada2.yaml", envs)
        self.assertIn("envs/sidle.yaml", envs)
        readme = read("README.md")
        match = re.search(
            r"(?ms)^### QIIME2 environment\s*$(.*?)(?=^#{2,3} )", readme
        )
        self.assertIsNotNone(match, "README QIIME2 environment section missing")
        mentioned = set(re.findall(r"envs/[A-Za-z0-9_.-]+\.yaml", match.group(1)))
        self.assertEqual(mentioned, set(envs))

    def test_temp_workflows_stay_in_mktemp_directories(self):
        for name in ("test/run.sh", "test/sidle_test.sh"):
            text = read(name)
            self.assertIn('TMPWF="$TMP/main.oxoflow"', text)
            self.assertNotIn(".tmp-oxo-", text)
        self.assertIn(
            "for entry in assets envs scripts test; do", read("test/run.sh")
        )
        self.assertIn(
            "for entry in assets envs scripts test; do", read("test/sidle_test.sh")
        )


if __name__ == "__main__":
    unittest.main()
