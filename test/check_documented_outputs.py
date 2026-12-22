#!/usr/bin/env python3
"""Verify documented output paths against the workflow's declared outputs.

Usage:
    python3 test/check_documented_outputs.py [README.md ...]
    python3 test/check_documented_outputs.py --self-test [README.md ...]

The README "Outputs and QC" map is user-facing contract documentation.  This
guard parses every backticked path in that section, expands brace shorthand
(``{a,b}``) and resolves bare continuation names against the preceding output
directory, then checks that each documented path matches at least one
``output`` declaration in ``main.oxoflow`` (placeholders such as
``{sample}``/``{config.run_id}`` match one path component).  A path that no
rule produces -- for example the historical
``results/picrust/{EC,KO,METACYC}_pred_metagenome_unstrat_descrip.tsv``
expansion -- fails the guard.
"""
from __future__ import print_function

import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
MAIN = os.path.join(REPO, "main.oxoflow")
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import rule_harness as harness  # noqa: E402

SECTION_RE = re.compile(r"^## Outputs and QC\s*$")
SECTION_END_RE = re.compile(r"^(?:\*\*QC checklist\b|## )")
SPAN_RE = re.compile(r"`([^`]+)`")
PLACEHOLDER_RE = re.compile(r"\{[^{}]+\}")
DOC_TOKEN_RE = re.compile(r"<[^>]+>|\.\.\.|\*|\?")


def expand_braces(text):
    """Expand simple brace alternatives such as ``{EC,KO,METACYC}``."""
    match = re.search(r"\{([^{}]*)\}", text)
    if not match:
        return [text]
    expanded = []
    for alternative in match.group(1).split(","):
        replacement = text[: match.start()] + alternative + text[match.end():]
        expanded.extend(expand_braces(replacement))
    return expanded


def declared_regex(pattern):
    """Compile a declared output pattern (with ``{placeholder}``) to a regex."""
    body = []
    pos = 0
    for match in PLACEHOLDER_RE.finditer(pattern):
        body.append(re.escape(pattern[pos:match.start()]))
        body.append("[^/]+")
        pos = match.end()
    body.append(re.escape(pattern[pos:]))
    return re.compile("^" + "".join(body) + "$")


def documented_regex(pattern):
    """Compile a documented path/glob/placeholder pattern to a regex."""
    body = []
    pos = 0
    for match in DOC_TOKEN_RE.finditer(pattern):
        body.append(re.escape(pattern[pos:match.start()]))
        token = match.group(0)
        if token.startswith("<"):
            body.append("[^/]+")
        elif token == "...":
            body.append(".*")
        elif token == "*":
            body.append("[^/]*")
        else:  # "?"
            body.append("[^/]")
        pos = match.end()
    body.append(re.escape(pattern[pos:]))
    return re.compile("^" + "".join(body) + "$")


def load_declared(workflow_text=None):
    """Return declared (rule, output) pairs from main.oxoflow."""
    if workflow_text is None:
        with open(MAIN, "r", encoding="utf-8") as handle:
            workflow_text = handle.read()
    rules = harness.load_rules(workflow_text)
    declared = []
    for rule_name in sorted(rules):
        for output in rules[rule_name].get("output", []):
            declared.append((rule_name, output))
    return declared


def extract_documented(text):
    """Return (line_no, documented_path) pairs from the README Outputs map."""
    lines = text.splitlines()
    start = None
    for idx, line in enumerate(lines):
        if SECTION_RE.match(line):
            start = idx
            break
    if start is None:
        raise ValueError("no '## Outputs and QC' section found")
    end = len(lines)
    for idx in range(start + 1, len(lines)):
        if SECTION_END_RE.match(lines[idx]):
            end = idx
            break

    documented = []
    last_dir = None
    for idx in range(start + 1, end):
        line = lines[idx]
        if re.match(r"^\s*[-*]\s", line):
            last_dir = None
        for span in SPAN_RE.findall(line):
            value = span.strip()
            if not value or "=" in value or any(ch.isspace() for ch in value):
                continue  # prose/config expression, not a path
            if value.startswith(".") and "/" not in value:
                continue  # suffix shorthand such as ".zip"
            if value in ("results/", "intermediates/", "work/", "..."):
                continue
            if value.startswith(("results/", "intermediates/")):
                expanded = expand_braces(value)
                last_dir = expanded[0].rsplit("/", 1)[0] + "/"
                for item in expanded:
                    documented.append((idx + 1, item))
            else:
                # Bare continuation names (and subpaths such as
                # "multiqc_data/") resolve against the preceding output dir.
                for item in expand_braces(value):
                    documented.append((idx + 1, (last_dir or "") + item))
    return documented


def check_text(text, label, declared, workflow_text=None):
    issues = []
    declared = list(declared) if declared is not None else load_declared(workflow_text)
    if not declared:
        return [("", "workflow declares no outputs")]
    compiled = [(name, out, declared_regex(out)) for name, out in declared]
    try:
        documented = extract_documented(text)
    except ValueError as exc:
        return [("", str(exc))]
    if len(documented) < 5:
        issues.append(("", "too few documented output paths parsed (%d)" % len(documented)))
    for line_no, path in documented:
        regex = documented_regex(path)
        if not any(regex.match(out) for _, out, _ in compiled):
            issues.append(
                (
                    str(line_no),
                    "documented output path is not declared by any rule: %s" % path,
                )
            )
    return issues


def check_file(path, declared=None):
    with open(path, "r", encoding="utf-8") as handle:
        text = handle.read()
    issues = check_text(text, path, declared)
    for line_no, message in issues:
        print("FAIL: %s:%s: %s" % (path, line_no, message), file=sys.stderr)
    try:
        count = len(extract_documented(text))
    except ValueError:
        count = 0
    return issues, count


def self_test():
    declared = load_declared()
    assert len(declared) >= 50, "too few declared outputs: %d" % len(declared)

    # Positive and negative path checks against the real workflow declarations.
    def resolves(path):
        rx = documented_regex(path)
        return any(rx.match(out) for _, out in declared)

    assert resolves("results/picrust/EC_pred_metagenome_unstrat_descrip.tsv")
    assert resolves("results/picrust/KO_pred_metagenome_unstrat_descrip.tsv")
    assert resolves("results/picrust/METACYC_path_abun_unstrat_descrip.tsv")
    assert not resolves("results/picrust/METACYC_pred_metagenome_unstrat_descrip.tsv")
    assert resolves("results/pplace/<name>.taxonomy.tsv")
    assert resolves("results/fastqc/<sample>_1_fastqc.html")
    assert resolves("results/fastqc/<sample>_2_fastqc.html")
    assert resolves("results/qiime2/diversity/alpha_diversity/...")
    assert resolves("results/qiime2/diversity/beta_diversity/...")
    assert resolves("results/qiime2/ancom*/...")
    assert resolves("results/multiqc/multiqc_data/")
    assert resolves("results/SBDI/asv-table.tsv")

    # Fixed PICRUSt2 documentation passes; the old brace shorthand must fail.
    good_doc = (
        "## Outputs and QC\n\n"
        "- PICRUSt2: `results/picrust/EC_pred_metagenome_unstrat_descrip.tsv`,\n"
        "  `KO_pred_metagenome_unstrat_descrip.tsv`,\n"
        "  `METACYC_path_abun_unstrat_descrip.tsv` and `picrust_message.txt`.\n"
        "- SIDLE: `results/sidle/reconstructed_tree.{qza,nwk}`.\n"
        "- QIIME2 (`run_qiime2 = true`): `results/qiime2/ancom*/...`.\n"
        "- PPLACE: `results/pplace/<name>.taxonomy.tsv`.\n\n"
        "**QC checklist before interpreting results**\n"
    )
    good_issues = check_text(good_doc, "self-test-good", declared)
    assert not good_issues, good_issues
    bad_doc = good_doc.replace(
        "`results/picrust/EC_pred_metagenome_unstrat_descrip.tsv`,\n"
        "  `KO_pred_metagenome_unstrat_descrip.tsv`,\n"
        "  `METACYC_path_abun_unstrat_descrip.tsv`",
        "`results/picrust/{EC,KO,METACYC}_pred_metagenome_unstrat_descrip.tsv`",
    )
    assert bad_doc != good_doc
    bad_issues = check_text(bad_doc, "self-test-bad", declared)
    assert any(
        "METACYC_pred_metagenome_unstrat_descrip.tsv" in msg
        for _, msg in bad_issues
    ), bad_issues
    print("PASS: check_documented_outputs self-test")


def main(argv):
    args = list(argv[1:])
    if "--self-test" in args:
        self_test()
        args = [a for a in args if a != "--self-test"]
        if not args:
            return 0
    files = args or [os.path.join(REPO, "README.md")]
    declared = load_declared()
    total_issues = 0
    total_paths = 0
    for path in files:
        issues, count = check_file(path, declared)
        total_issues += len(issues)
        total_paths += count
    if total_issues:
        print(
            "FAIL: %d documented output path issue(s) in %d file(s)"
            % (total_issues, len(files)),
            file=sys.stderr,
        )
        return 1
    print(
        "PASS: documented output paths match workflow declarations (%d path(s) in %d file(s))"
        % (total_paths, len(files))
    )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
