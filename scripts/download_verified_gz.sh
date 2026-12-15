#!/usr/bin/env bash
# Download one gzip-compressed reference archive with resumable retries and
# fail-closed gzip validation.
#
# Usage: download_verified_gz.sh <url> <output>
#
# - An existing non-empty output that passes `gzip -t` is treated as complete
#   and skipped (no network request), avoiding HTTP 416 on forced --rerun.
#   A `$output.source_url` sidecar records the source URL; a changed URL
#   invalidates the old file (legacy files without a sidecar are adopted).
# - Downloads go to `$output.part`. Resume failures (curl rc 22/33/36, e.g.
#   HTTP 416) and curl-8.x rc-0 416 responses that leave a corrupt partial
#   discard the part and restart once from byte 0.
# - The output path is only published after `gzip -t` passes.
set -euo pipefail

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <url> <output>" >&2
    exit 2
fi
url=$1
out=$2
[ -n "$url" ] || { echo "ERROR: empty URL" >&2; exit 1; }
[ -n "$out" ] || { echo "ERROR: empty output path" >&2; exit 1; }
case "$url" in
    http://*|https://*) ;;
    *) echo "ERROR: unsupported URL scheme: $url" >&2; exit 1 ;;
esac

marker="${out}.source_url"
part="${out}.part"
part_marker="${part}.source_url"
mkdir -p -- "$(dirname "$out")"

if [ -f "$marker" ] && [ "$(cat "$marker")" != "$url" ]; then
    echo "source URL changed for $out; discarding previous download" >&2
    rm -f -- "$out" "$marker" "$part" "$part_marker"
fi
if [ -f "$part_marker" ] && [ "$(cat "$part_marker")" != "$url" ]; then
    echo "discarding partial download from a different URL: $part" >&2
    rm -f -- "$part" "$part_marker"
fi

if [ -s "$out" ] && gzip -t "$out" 2>/dev/null; then
    if [ ! -f "$marker" ]; then
        printf '%s\n' "$url" > "$marker"
    fi
    echo "using existing complete download: $out"
    exit 0
fi
if [ -e "$out" ]; then
    echo "existing $out failed gzip integrity check; re-downloading" >&2
    rm -f -- "$out"
fi

printf '%s\n' "$url" > "$part_marker"
max_attempts=20
attempt=0
fresh_retry_used=0
while [ "$attempt" -lt "$max_attempts" ]; do
    attempt=$((attempt + 1))
    rc=0
    if [ -s "$part" ]; then
        if curl -fsSL -C - --connect-timeout 30 -o "$part" "$url"; then rc=0; else rc=$?; fi
    else
        if curl -fsSL --connect-timeout 30 -o "$part" "$url"; then rc=0; else rc=$?; fi
    fi

    if [ "$rc" -eq 0 ] && [ -s "$part" ] && gzip -t "$part" 2>/dev/null; then
        mv -f -- "$part" "$out"
        rm -f -- "$part_marker"
        printf '%s\n' "$url" > "$marker"
        [ -s "$out" ] || { echo "ERROR: published download is empty: $out" >&2; exit 1; }
        echo "downloaded and verified $out"
        exit 0
    fi

    if [ "$rc" -eq 0 ]; then
        # curl reported success but the archive is not a complete gzip.
        # This is the curl-8.x 416-on-stale-part class: discard and restart once.
        if [ "$fresh_retry_used" -eq 0 ]; then
            echo "integrity check failed for $part; discarding partial and restarting from scratch" >&2
            rm -f -- "$part"
            fresh_retry_used=1
            continue
        fi
        echo "ERROR: downloaded archive failed gzip integrity check: $url" >&2
        rm -f -- "$part" "$part_marker"
        exit 1
    fi

    if [ -s "$part" ] && [ "$fresh_retry_used" -eq 0 ]; then
        case "$rc" in
            22|33|36)
                echo "resume rejected (curl rc $rc); discarding partial and restarting from scratch" >&2
                rm -f -- "$part"
                fresh_retry_used=1
                continue
                ;;
        esac
    fi
    if [ "$attempt" -lt "$max_attempts" ]; then
        echo "retry $attempt/$max_attempts: download failed (curl rc $rc), resuming" >&2
        sleep 5
    fi
done

echo "ERROR: download failed after $max_attempts attempts: $url" >&2
exit 1
