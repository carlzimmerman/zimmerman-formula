#!/bin/bash
# Rebuild neon_push/sources/ from the repository's own history.
# The copies under sources/ are not committed: each is the repository's file at the same path, at the commit below.
# Usage, from anywhere inside a clone:  bash neon_push/make_sources.sh [output_dir]
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(git -C "$here" rev-parse --show-toplevel)"
out="${1:-$here/sources}"
commit=""
# the public commit first, then the lead session's local id for the same tree of files
for c in 2d8652e04de654d2f4714f337fbdb4c0f89a7843 b87641becaff3ec096762a09a1b93e1d2eda9e38; do
  if git -C "$root" cat-file -e "$c^{commit}" 2>/dev/null; then commit="$c"; break; fi
done
if [ -z "$commit" ]; then echo "neither pinned commit is in this clone; fetch the repository's main branch first" >&2; exit 1; fi
n=0
while read -r sum path; do
  mkdir -p "$out/$(dirname "$path")"
  git -C "$root" show "$commit:$path" > "$out/$path"
  n=$((n+1))
done < "$here/SOURCES_SHA256.txt"
cp "$here/SOURCES_SHA256.txt" "$out/SHA256SUMS.txt"
(cd "$out" && shasum -a 256 -c SHA256SUMS.txt --quiet)
echo "rebuilt $n files in $out from $commit; all checksums match"
