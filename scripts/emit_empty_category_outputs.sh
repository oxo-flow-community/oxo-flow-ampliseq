#!/usr/bin/env bash
# Emit explicit WARNING artifacts for every declared output of a QIIME2
# rule that legitimately has no metadata categories (empty category list).
# The rule may exit 0 (upstream error-ignore behaviour), but oxo-flow
# validates that every declared output path exists; silently exiting
# without artifacts makes the engine mark the rule failed. Directory
# outputs receive a WARNING.txt; file outputs receive a minimal warning
# HTML/SVG/text placeholder explaining that the analysis did not run.
set -euo pipefail
if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <warning-message> <output-path>..." >&2
    exit 2
fi
msg=$1
shift
for f in "$@"; do
    case "$f" in
        */)
            mkdir -p "$f"
            printf '%s\n' "$msg" > "$f/WARNING.txt"
            [ -s "$f/WARNING.txt" ] || { echo "ERROR: failed to write warning in $f" >&2; exit 1; }
            ;;
        *.html)
            mkdir -p "$(dirname "$f")"
            printf '<!doctype html>\n<html><body><p>%s</p></body></html>\n' "$msg" > "$f"
            [ -s "$f" ] || { echo "ERROR: failed to write warning artifact: $f" >&2; exit 1; }
            ;;
        *.svg)
            mkdir -p "$(dirname "$f")"
            printf '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="40"><text x="10" y="25">%s</text></svg>\n' "$msg" > "$f"
            [ -s "$f" ] || { echo "ERROR: failed to write warning artifact: $f" >&2; exit 1; }
            ;;
        *)
            mkdir -p "$(dirname "$f")"
            printf '%s\n' "$msg" > "$f"
            [ -s "$f" ] || { echo "ERROR: failed to write warning artifact: $f" >&2; exit 1; }
            ;;
    esac
done
