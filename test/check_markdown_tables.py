#!/usr/bin/env python3
"""Guard Markdown docs against unescaped pipes splitting table cells.

Usage:
    python3 test/check_markdown_tables.py [DOC.md ...]   # default: all root *.md
    python3 test/check_markdown_tables.py --self-test [DOC.md ...]

GFM splits table rows on every unescaped ``|``, including pipes inside
backtick code spans.  This guard ignores fenced code blocks, groups contiguous
table rows, validates the separator row, and requires every row to have the
same cell count as its header.  It also reports any raw pipe inside a code span
so an accidental extra delimiter can never pass unnoticed.

With no file arguments it scans every top-level ``*.md`` document in the
repository (README.md, PORTING.md, NOTICE.md), so newly added or moved docs
are covered automatically.
"""
from __future__ import annotations

import glob
import os
import re
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEPARATOR_CELL_RE = re.compile(r"^:?-+:?$")


def ends_with_unescaped_pipe(text: str) -> bool:
    if not text.endswith("|"):
        return False
    backslashes = 0
    i = len(text) - 2
    while i >= 0 and text[i] == "\\":
        backslashes += 1
        i -= 1
    return backslashes % 2 == 0


def split_cells(line: str):
    cells = []
    current = []
    i = 0
    while i < len(line):
        ch = line[i]
        if ch == "\\" and i + 1 < len(line):
            current.append(line[i : i + 2])
            i += 2
            continue
        if ch == "|":
            cells.append("".join(current))
            current = []
            i += 1
            continue
        current.append(ch)
        i += 1
    cells.append("".join(current))
    stripped = line.strip()
    if stripped.startswith("|") and cells:
        cells = cells[1:]
    if ends_with_unescaped_pipe(stripped) and cells:
        cells = cells[:-1]
    return [cell.strip() for cell in cells]


def raw_pipes_in_code_spans(line: str):
    """Return indices of unescaped pipes encountered inside backtick spans."""
    hits = []
    i = 0
    in_code = False
    tick_len = 0
    while i < len(line):
        if line[i] == "\\" and i + 1 < len(line):
            i += 2
            continue
        if line[i] == "`":
            j = i
            while j < len(line) and line[j] == "`":
                j += 1
            run = j - i
            if not in_code:
                in_code = True
                tick_len = run
            elif run == tick_len:
                in_code = False
                tick_len = 0
            i = j
            continue
        if line[i] == "|" and in_code:
            hits.append(i)
        i += 1
    return hits


def check_text(text: str, label: str):
    lines = text.splitlines()
    issues = []
    tables = 0
    block = []
    fence_char = None
    fence_len = 0

    def flush():
        nonlocal block, tables
        if not block:
            return
        tables += 1
        if len(block) < 2:
            # A single line beginning with '|' is prose/list wrapping, not a
            # GFM table (tables require a header plus a separator row).
            block = []
            return
        header_line, header_text = block[0]
        header_cells = split_cells(header_text)
        if len(header_cells) < 2:
            issues.append(
                (header_line, "table header has fewer than two cells: %r" % header_text)
            )
        sep_line, sep_text = block[1]
        sep_cells = split_cells(sep_text)
        if not sep_cells or not all(SEPARATOR_CELL_RE.match(c) for c in sep_cells):
            issues.append((sep_line, "invalid table separator row: %r" % sep_text))
        if len(sep_cells) != len(header_cells):
            issues.append(
                (
                    sep_line,
                    "separator has %d cells, header has %d: %r"
                    % (len(sep_cells), len(header_cells), sep_text),
                )
            )
        for line_no, row in block:
            cells = split_cells(row)
            if len(cells) != len(header_cells):
                issues.append(
                    (
                        line_no,
                        "row has %d cells, header has %d: %r"
                        % (len(cells), len(header_cells), row),
                    )
                )
            if raw_pipes_in_code_spans(row):
                issues.append(
                    (
                        line_no,
                        "unescaped '|' inside inline code span (escape as '\\|'): %r"
                        % row,
                    )
                )
        block = []

    for line_no, line in enumerate(lines, 1):
        stripped = line.strip()
        fence_match = re.match(r"^(`{3,}|~{3,})", stripped)
        if fence_char is not None:
            if fence_match and fence_match.group(1)[0] == fence_char \
                    and len(fence_match.group(1)) >= fence_len:
                fence_char = None
                fence_len = 0
            continue
        if fence_match:
            fence_char = fence_match.group(1)[0]
            fence_len = len(fence_match.group(1))
            flush()
            continue
        if stripped.startswith("|"):
            block.append((line_no, line))
        else:
            flush()
    flush()
    return issues, tables


def check_file(path: str):
    with open(path, "r", encoding="utf-8") as handle:
        text = handle.read()
    issues, tables = check_text(text, path)
    for line_no, message in issues:
        print("FAIL: %s:%d: %s" % (path, line_no, message), file=sys.stderr)
    return issues, tables


def self_test():
    good = "\n".join(
        [
            "| key | value |",
            "|---|---|",
            "| a | `x \\| y` |",
            "",
            "```",
            "| not | a | table |",
            "```",
        ]
    )
    issues, tables = check_text(good, "self-test-good")
    assert not issues and tables == 1, (issues, tables)
    bad_pipe = "| a | b |\n|---|---|\n| x | `y | z` |\n"
    issues, _ = check_text(bad_pipe, "self-test-bad-pipe")
    assert any("cells" in msg or "code span" in msg for _, msg in issues), issues
    bad_sep = "| a | b |\n|--|\n| x | y |\n"
    issues, _ = check_text(bad_sep, "self-test-bad-sep")
    assert any("separator" in msg for _, msg in issues), issues
    # Regression: the four legacy fidelity-table rows from README/PORTING
    # contained raw pipes inside inline code spans.  Each broken form must be
    # rejected and its escaped form accepted.
    legacy_rows = [
        ("no `ls | tr` command substitution",
         "no `ls \\| tr` command substitution"),
        ("`head -c2 | od -An -t u1`",
         "`head -c2 \\| od -An -t u1`"),
        ("`gunzip -c … | head -n 1`",
         "`gunzip -c … \\| head -n 1`"),
        ("`head`/`tail -n +2 | sort`",
         "`head`/`tail -n +2 \\| sort`"),
    ]
    for bad_cell, good_cell in legacy_rows:
        bad_table = (
            "| A | B | C | D |\n|---|---|---|---|\n"
            "| a | b | c | %s |\n" % bad_cell
        )
        issues, _ = check_text(bad_table, "self-test-legacy-bad")
        assert any("code span" in msg for _, msg in issues), (bad_cell, issues)
        assert any("cells" in msg for _, msg in issues), (bad_cell, issues)
        good_table = (
            "| A | B | C | D |\n|---|---|---|---|\n"
            "| a | b | c | %s |\n" % good_cell
        )
        issues, _ = check_text(good_table, "self-test-legacy-good")
        assert not issues, (good_cell, issues)
    print("PASS: check_markdown_tables self-test")


def default_files():
    found = sorted(glob.glob(os.path.join(REPO_ROOT, "*.md")))
    if not found:
        return [os.path.join(REPO_ROOT, "README.md")]
    return found


def main(argv):
    args = list(argv[1:])
    self_test_only = False
    if "--self-test" in args:
        self_test()
        args = [a for a in args if a != "--self-test"]
        if not args:
            self_test_only = True
    if self_test_only:
        return 0
    files = args or default_files()
    total_issues = 0
    total_tables = 0
    for path in files:
        issues, tables = check_file(path)
        total_issues += len(issues)
        total_tables += tables
    if total_issues:
        print(
            "FAIL: %d Markdown table issue(s) in %d file(s)"
            % (total_issues, len(files)),
            file=sys.stderr,
        )
        return 1
    print(
        "PASS: Markdown tables clean (%d file(s), %d table(s))"
        % (len(files), total_tables)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
