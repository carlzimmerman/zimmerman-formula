#!/bin/bash
# FBC1: recompile every Lean certificate the record already holds for form B and its action (2026-11-07 to 11-20),
# with the repository's own Lean build, three at a time. Mutation twins are not compiled here.
# kappa = 1/2 FITTED; not theory closed. Adopts nothing.
# Run from this folder: bash recompile_existing.sh
# Reads  existing_certificates.txt   (paths as seen from fable_independent_2026/lean_2026)
# Writes existing_certificates_recompile.txt  (one line per file, then a total). No lane file is written or changed.
HERE="$(cd "$(dirname "$0")" && pwd)"
TMP="$(mktemp -d)"
cd "$HERE/../../fable_independent_2026/lean_2026" || exit 2
one() {
  f="$1"; tmp="$2"
  tag=$(echo "$f" | sed 's#^\.\./\.\./##; s#/#__#g')
  lake env lean "$f" > "$tmp/$tag.out" 2>&1
  code=$?
  nthm=$(grep -cE "^[[:space:]]*(private |protected )?(theorem|lemma) " "$f")
  nerr=$(grep -c ": error" "$tmp/$tag.out")
  nsorry=$(grep -ci "sorry" "$tmp/$tag.out")
  nwarn=$(grep -c ": warning" "$tmp/$tag.out")
  printf '%s\texit %s\ttheorems %s\terrors %s\tsorry %s\twarnings %s\n' "$f" "$code" "$nthm" "$nerr" "$nsorry" "$nwarn" > "$tmp/$tag.line"
}
export -f one
cat "$HERE/existing_certificates.txt" | xargs -P 3 -I{} bash -c 'one "$@"' _ {} "$TMP"
OUT="$HERE/existing_certificates_recompile.txt"
cat "$TMP"/*.line | sort > "$OUT"
awk -F'\t' '{n++; if ($2=="exit 0") ok++; split($3,a," "); t+=a[2]; split($4,b," "); e+=b[2]; split($5,c," "); s+=c[2]; split($6,d," "); if (d[2]>0) w++}
  END {printf "TOTAL\tfiles %d\texit 0: %d\ttheorems and lemmas %d\terrors %d\tsorry %d\tfiles with linter warnings %d\n", n, ok, t, e, s, w}' "$OUT" >> "$OUT"
rm -rf "$TMP"
tail -n 1 "$OUT"
