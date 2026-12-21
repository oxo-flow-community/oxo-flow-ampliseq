#!/usr/bin/env bash
# Resolve a workflow input path against the workflow root ($ROOT).
#
# The engine renders {input[i]} / {config.*} placeholders as the configured
# path string verbatim: relative paths are relative to the workflow root,
# absolute paths (e.g. bench-staged references under refdata/<repo>/) must
# stay absolute, and a leading "~" is a home path that shell quoting would
# otherwise prevent bash from expanding.  Rule shells use this helper so all
# three path forms work identically:
#   relative  -> "$ROOT/<path>"
#   absolute  -> unchanged
#   ~, ~/...  -> "$HOME", "$HOME/..."
#
# Usage (requires ROOT="$PWD" to be set in the calling shell):
#   src="$(resolve_input_path "$path")"
resolve_input_path() {
    local p="$1"
    if [ -z "$p" ]; then
        printf '\n'
        return 0
    fi
    case "$p" in
        "~")
            printf '%s\n' "$HOME"
            ;;
        "~/"*)
            printf '%s\n' "$HOME/${p#\~/}"
            ;;
        "~"*)
            echo "ERROR: unsupported tilde path (use ~/ or \$HOME): $p" >&2
            return 1
            ;;
        /*)
            printf '%s\n' "$p"
            ;;
        *)
            printf '%s\n' "$ROOT/$p"
            ;;
    esac
}
