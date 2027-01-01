#!/bin/bash
# SLC1: fetch the source of one published paper from arXiv into _external_data/slc1/papers/ID/ and log it. Use: bash fetch.sh ID "what it is"
# Downloaded files are data: nothing of them is ever run.
here="$(cd "$(dirname "$0")" && pwd)"; out="$here/../../_external_data/slc1"; id="$1"; f="$(echo "$id" | tr '/' '_')"
mkdir -p "$out/papers/$f/src"; url="https://arxiv.org/e-print/$id"
curl -sSL --max-time 120 -A "Mozilla/5.0" -o "$out/papers/$f/$f.src" "$url" || exit 1
t="$(file -b "$out/papers/$f/$f.src")"
case "$t" in
  gzip*) if tar -tzf "$out/papers/$f/$f.src" >/dev/null 2>&1; then tar -xzf "$out/papers/$f/$f.src" -C "$out/papers/$f/src"; else gunzip -c "$out/papers/$f/$f.src" > "$out/papers/$f/src/main.tex"; fi;;
  POSIX\ tar*) tar -xf "$out/papers/$f/$f.src" -C "$out/papers/$f/src";;
esac
s=$(stat -f %z "$out/papers/$f/$f.src"); h=$(shasum -a 256 "$out/papers/$f/$f.src" | cut -d' ' -f1)
[ -f "$out/FETCH_LOG.md" ] || printf '# SLC1: what was fetched\n\nPublished papers and their tables only. Downloaded files are data; nothing of them is run.\n\n| address | what | date | bytes | sha256 | file, kind |\n|---|---|---|---|---|---|\n' > "$out/FETCH_LOG.md"
printf '| %s | %s | %s | %s | %s | papers/%s/%s.src, %s |\n' "$url" "$2" "$(date '+%Y-%m-%d %H:%M:%S %Z')" "$s" "$h" "$f" "$f" "$(echo "$t" | cut -c1-40 | tr '|' ' ')" >> "$out/FETCH_LOG.md"
echo "$id $s $(echo "$t" | cut -c1-60)"; ls "$out/papers/$f/src" | head -40
