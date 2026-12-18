#!/usr/bin/env python3
"""Reject container directives in tracked oxo-flow workflows.

Every tracked ``*.oxoflow`` file (from ``git ls-files``) is parsed and any
``docker``/``singularity`` key in a rule environment is reported.  The TOML
reader (``tomllib`` on Python >= 3.11) handles line-start directives, inline
tables, quoted keys and dotted keys uniformly and ignores comments/strings.
A dependency-free fallback scanner supports older interpreters such as the
bench login host's Python 3.6; it must agree with the TOML reader.

Tracked scope avoids false positives from untracked local engine checkouts or
temporary ``.oxoflow`` files; CI checks out a clean git working tree.
"""
from __future__ import print_function

import os
import subprocess
import sys

try:
    import tomllib  # Python >= 3.11
except ImportError:  # pragma: no cover - exercised on older interpreters
    tomllib = None

CONTAINER_KEYS = frozenset(("docker", "singularity"))


def is_container_path(path):
    """True when a TOML key path names a container directive."""
    if not path:
        return False
    if len(path) == 1 and path[0] in CONTAINER_KEYS:
        return True
    for idx, segment in enumerate(path):
        if segment in CONTAINER_KEYS and idx > 0:
            if path[0] == "rules" or path[idx - 1] == "environment":
                return True
    return False


def _walk_toml(obj, path=()):
    violations = []
    if isinstance(obj, dict):
        for key, value in obj.items():
            child = path + (key,)
            if key in CONTAINER_KEYS and is_container_path(child):
                violations.append((".".join(child), None))
            violations.extend(_walk_toml(value, child))
    elif isinstance(obj, list):
        for item in obj:
            violations.extend(_walk_toml(item, path))
    return violations


def scan_toml_text(text):
    if tomllib is None:
        raise RuntimeError("tomllib is unavailable")
    doc = tomllib.loads(text)
    return _walk_toml(doc)


class _FallbackScanner(object):
    """Small TOML subset scanner; tracks comments, strings and key paths."""

    def __init__(self, text):
        self.text = text
        self.i = 0
        self.n = len(text)
        self.path = ()
        self.violations = []

    def _line(self, pos):
        return self.text.count("\n", 0, pos) + 1

    def _skip_spaces(self):
        while self.i < self.n and self.text[self.i] in " \t\r":
            self.i += 1

    def _skip_ws_comments(self):
        while self.i < self.n:
            c = self.text[self.i]
            if c in " \t\r\n":
                self.i += 1
            elif c == "#":
                while self.i < self.n and self.text[self.i] != "\n":
                    self.i += 1
            else:
                break

    def _skip_to_eol(self):
        self._skip_spaces()
        if self.i < self.n and self.text[self.i] == "#":
            while self.i < self.n and self.text[self.i] != "\n":
                self.i += 1
        while self.i < self.n and self.text[self.i] != "\n":
            self.i += 1
        if self.i < self.n:
            self.i += 1

    def _parse_string(self):
        start = self.i
        quote = self.text[self.i]
        if self.text.startswith(quote * 3, self.i):
            self.i += 3
            end = self.text.find(quote * 3, self.i)
            if end < 0:
                raise ValueError("unterminated string at line %d" % self._line(start))
            value = self.text[self.i:end]
            self.i = end + 3
            return value
        self.i += 1
        out = []
        while self.i < self.n:
            c = self.text[self.i]
            if c == quote:
                self.i += 1
                return "".join(out)
            if quote == '"' and c == "\\":
                self.i += 1
                if self.i >= self.n:
                    raise ValueError("unterminated escape at line %d" % self._line(start))
                out.append(self.text[self.i])
                self.i += 1
                continue
            if c == "\n":
                raise ValueError("newline in string at line %d" % self._line(start))
            out.append(c)
            self.i += 1
        raise ValueError("unterminated string at line %d" % self._line(start))

    def _parse_key_path(self):
        keys = []
        while True:
            self._skip_spaces()
            if self.i >= self.n:
                raise ValueError("expected key at line %d" % self._line(self.i))
            c = self.text[self.i]
            if c in ('"', "'"):
                keys.append(self._parse_string())
            else:
                start = self.i
                while self.i < self.n and (
                    self.text[self.i].isalnum() or self.text[self.i] in "_-"
                ):
                    self.i += 1
                if start == self.i:
                    raise ValueError("expected key at line %d" % self._line(self.i))
                keys.append(self.text[start:self.i])
            self._skip_spaces()
            if self.i < self.n and self.text[self.i] == ".":
                self.i += 1
                continue
            break
        return keys

    def _record(self, path, pos):
        if is_container_path(path):
            self.violations.append((".".join(path), self._line(pos)))

    def _skip_value(self, in_table=False):
        sq = 0
        br = 0
        while self.i < self.n:
            c = self.text[self.i]
            if c in ('"', "'"):
                self._parse_string()
                continue
            if c == "#" and sq == 0 and br == 0 and not in_table:
                while self.i < self.n and self.text[self.i] != "\n":
                    self.i += 1
                break
            if c == "[":
                sq += 1
                self.i += 1
                continue
            if c == "]":
                if sq == 0:
                    break
                sq -= 1
                self.i += 1
                continue
            if c == "{":
                br += 1
                self.i += 1
                continue
            if c == "}":
                if br == 0:
                    break
                br -= 1
                self.i += 1
                continue
            if c == "," and in_table and sq == 0 and br == 0:
                break
            if c == "\n" and sq == 0 and br == 0:
                break
            self.i += 1

    def _parse_inline_table(self, base_path):
        self.i += 1  # consume '{'
        while True:
            self._skip_ws_comments()
            if self.i >= self.n:
                raise ValueError("unterminated inline table at line %d" % self._line(self.i))
            if self.text[self.i] == "}":
                self.i += 1
                return
            key_pos = self.i
            full = base_path + tuple(self._parse_key_path())
            self._skip_spaces()
            if self.i >= self.n or self.text[self.i] != "=":
                raise ValueError("expected '=' at line %d" % self._line(key_pos))
            self.i += 1
            self._record(full, key_pos)
            self._skip_spaces()
            if self.i < self.n and self.text[self.i] == "{":
                self._parse_inline_table(full)
            else:
                self._skip_value(in_table=True)
            self._skip_ws_comments()
            if self.i < self.n and self.text[self.i] == ",":
                self.i += 1
                continue
            if self.i < self.n and self.text[self.i] == "}":
                self.i += 1
                return
            raise ValueError("expected ',' or '}' at line %d" % self._line(self.i))

    def scan(self):
        while self.i < self.n:
            self._skip_ws_comments()
            if self.i >= self.n:
                break
            if self.text[self.i] == "[":
                start = self.i
                is_array = self.text.startswith("[[", self.i)
                self.i += 2 if is_array else 1
                path = tuple(self._parse_key_path())
                self._skip_spaces()
                close = "]]" if is_array else "]"
                if not self.text.startswith(close, self.i):
                    raise ValueError("bad table header at line %d" % self._line(start))
                self.i += len(close)
                self.path = path
                self._record(path, start)
                self._skip_to_eol()
                continue
            key_pos = self.i
            full = self.path + tuple(self._parse_key_path())
            self._skip_spaces()
            if self.i >= self.n or self.text[self.i] != "=":
                raise ValueError("expected '=' at line %d" % self._line(key_pos))
            self.i += 1
            self._record(full, key_pos)
            self._skip_spaces()
            if self.i < self.n and self.text[self.i] == "{":
                self._parse_inline_table(full)
            else:
                self._skip_value()
            self._skip_to_eol()
        return self.violations


def scan_fallback_text(text):
    return _FallbackScanner(text).scan()


def scan_text(text, force=None):
    """Return [(path, line-or-None)] violations for one workflow text."""
    if force == "fallback":
        return scan_fallback_text(text)
    if force == "toml" or (force is None and tomllib is not None):
        return scan_toml_text(text)
    return scan_fallback_text(text)


def _tracked_files():
    root = subprocess.check_output(
        ["git", "rev-parse", "--show-toplevel"], universal_newlines=True
    ).strip()
    raw = subprocess.check_output(
        ["git", "-C", root, "ls-files", "-z", "--", "*.oxoflow"],
        universal_newlines=True,
    )
    return root, [p for p in raw.split("\0") if p]


def check_paths(paths):
    """Return (reported, errors) for explicit files."""
    reported = []
    errors = []
    for path in paths:
        try:
            with open(path, "r") as handle:
                text = handle.read()
            violations = scan_text(text)
        except Exception as exc:  # fail closed on parse/read errors
            errors.append("%s: cannot check: %s" % (path, exc))
            continue
        for key_path, line in violations:
            where = "%s:%s" % (path, line) if line else "%s" % path
            reported.append("%s: container directive key '%s' remains"
                            % (where, key_path))
    return reported, errors


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    explicit = bool(argv)
    try:
        if explicit:
            files = argv
        else:
            root, rels = _tracked_files()
            files = [os.path.join(root, rel) for rel in rels]
            if not files:
                print("container guard: no tracked *.oxoflow files found", file=sys.stderr)
                return 2
    except (OSError, subprocess.CalledProcessError) as exc:
        print("container guard: cannot list tracked *.oxoflow files: %s" % exc,
              file=sys.stderr)
        return 2

    reported, errors = check_paths(files)
    if reported or errors:
        for line in reported:
            print(line)
        for line in errors:
            print(line, file=sys.stderr)
        print("container directives remain; convert every rule to conda/pixi envs",
              file=sys.stderr)
        return 1 if reported else 2
    scope = "file(s)" if explicit else "tracked *.oxoflow file(s)"
    print("OK: %d %s contain no docker/singularity directives" % (len(files), scope))
    return 0


if __name__ == "__main__":
    sys.exit(main())
