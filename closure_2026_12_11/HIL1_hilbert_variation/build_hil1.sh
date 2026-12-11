#!/usr/bin/env bash
# HIL1 build from ZERO compiled files: the record chain the lane imports (FPC1 chain, BHS1, BHR1, the certificate
# sources from GCW1's copy, GCW1), then every HIL1 module in import order, HIL1_Axioms, the four twins, and the
# anchors before/after.
# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Usage: bash build_hil1.sh <out dir>   (the out dir must lie outside the repository; it is emptied)
# Writes into the lane folder only: hil1_build.out, hil1_axioms.out, hil1_twins.out, hil1_anchors.out.
set -u
OUTARG="${1:?usage: build_hil1.sh <out dir>}"
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
GCW="$REPO/closure_2026_12_11/GCW1_gravity_certificate_witness"
GRAV="$GCW/gravcert_src"
LEANDIR="$REPO/fable_independent_2026/lean_2026"
LANE="$REPO/closure_2026_12_10/FPC1_first_principles_chain"
BHR="$REPO/closure_2026_12_10/BHR1_black_hole_relations"
REPOP="$(cd "$REPO" && pwd -P)"
case "$OUTARG" in /*) ABS="$OUTARG";; *) ABS="$PWD/$OUTARG";; esac
case "$ABS/" in "$REPOP"/*|"$REPO"/*) echo "refusing: out dir is inside the repository"; exit 2;; esac
OUT="$(mkdir -p "$ABS" && cd "$ABS" && pwd -P)"
case "$OUT/" in "$REPOP"/*|"$REPO"/*) echo "refusing: out dir is inside the repository"; exit 2;; esac
[ "$OUT" != "/" ] || { echo "refusing: out dir is /"; exit 2; }
rm -rf "${OUT:?}"/* 2>/dev/null
mkdir -p "$OUT/BHS1"

HDR="# HIL1. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
B="$OUT/hil1_build.out"
san() { sed -e "s|$REPOP/||g" -e "s|$REPO/||g" -e "s|$OUT|<out>|g" -e "s|$HOME|<home>|g"; }
finish() { [ -f "$B" ] && san < "$B" > "$HERE/hil1_build.out"; }
trap finish EXIT

# HIL1 modules in import order (computed from the import lines; Axioms, twins and test files excluded)
MODS="$(python3 - "$HERE" <<'PY'
import os, re, sys
here = sys.argv[1]
mods = sorted(f[:-5] for f in os.listdir(here)
              if f.startswith("HIL1_") and f.endswith(".lean") and f != "HIL1_Axioms.lean" and "Test" not in f)
deps = {m: [d for d in re.findall(r"^import\s+(HIL1_\w+)", open(os.path.join(here, m + ".lean"), encoding="utf-8").read(), re.M)]
        for m in mods}
done, order = set(), []
def visit(m, stack=()):
    if m in done: return
    if m in stack: raise SystemExit("import cycle at " + m)
    for d in deps.get(m, []):
        if d not in deps: raise SystemExit("unresolved HIL1 import " + d + " in " + m)
        visit(d, stack + (m,))
    done.add(m); order.append(m)
for m in mods: visit(m)
print(" ".join(order))
PY
)" || { echo "module order failed"; exit 1; }

# anchors: every record source in the import closure of the lane (the lane's own files excluded)
anchors() {
  python3 - "$REPO" "$HERE" <<'PY'
import hashlib, os, re, sys
repo, here = sys.argv[1], sys.argv[2]
roots = ["fable_independent_2026/lean_2026", "closure_2026_12_10/FPC1_first_principles_chain",
         "closure_2026_12_10/BHR1_black_hole_relations",
         "closure_2026_12_11/GCW1_gravity_certificate_witness/gravcert_src",
         "closure_2026_12_11/GCW1_gravity_certificate_witness"]
def resolve(mod):
    rel = mod.replace(".", "/") + ".lean"
    for r in roots:
        if os.path.exists(os.path.join(repo, r, rel)):
            return os.path.join(r, rel)
    return None
files, seen, todo = set(), set(), []
for f in sorted(os.listdir(here)):
    if f.startswith("HIL1_") and f.endswith(".lean"):
        todo.append(os.path.relpath(os.path.join(here, f), repo))
lane = os.path.relpath(here, repo)
while todo:
    p = todo.pop()
    if p in seen: continue
    seen.add(p)
    if not p.startswith(lane): files.add(p)
    for line in open(os.path.join(repo, p), encoding="utf-8"):
        m = re.match(r"^import\s+(\S+)", line)
        if m and not m.group(1).startswith(("Mathlib", "Init", "Lean", "Std", "Batteries", "HIL1_")):
            q = resolve(m.group(1))
            if q is None: print("# unresolved import", m.group(1), "in", p)
            else: todo.append(q)
for p in sorted(files):
    print(hashlib.sha256(open(os.path.join(repo, p), "rb").read()).hexdigest(), p)
PY
}
anchors > "$OUT/anchors_pre.txt"

cd "$LEANDIR" || exit 1
export LEAN_NUM_THREADS=2
BASE="$(lake env printenv LEAN_PATH)"
LEANB="$(lake env which lean)"
export LEAN_PATH="$OUT:$BASE"
MLREV="$(python3 -c 'import json; m=json.load(open("lake-manifest.json")); print([p["rev"] for p in m["packages"] if p["name"]=="mathlib"][0])')"
{ echo "$HDR"
  echo "# toolchain: $("$LEANB" --version)"
  echo "# lean-toolchain file: $(cat lean-toolchain)"
  echo "# Mathlib revision (lake-manifest.json): $MLREV"
  echo "# LEAN_PATH = <out>:<lake env LEAN_PATH>; LEAN_NUM_THREADS=2; every lean call under nice -n 10, one at a time"
  echo "# zero compiled files: <out> emptied before the run"
  echo "# HIL1 module order: $MODS"
  echo "# format: <module> exit <code> <wall seconds>"
  echo "## record chain"; } > "$B"

FAIL=0
run() { # name olean source root
  local t0=$(date +%s)
  /usr/bin/time -l nice -n 10 "$LEANB" -R "$4" -o "$2" "$3" > "$OUT/$1.log" 2> "$OUT/$1.time"
  local rc=$?
  local t1=$(date +%s)
  local rss=$(grep -E "maximum resident set size" "$OUT/$1.time" | awk '{print $1}')
  echo "$1 exit $rc $((t1-t0))s rss ${rss:-na}" >> "$B"
  echo "$1 exit $rc $((t1-t0))s"
  if [ $rc -ne 0 ]; then { tail -40 "$OUT/$1.log"; grep -v "maximum resident\|real\|user\|sys" "$OUT/$1.time" | head -20; } | san >> "$B"; echo "BUILD FAILED: module $1" >> "$B"; FAIL=1; fi
  return $rc
}
for n in FPC1 FPC1_A1 FPC1_A2 FPC1_A5 FPC1_A6 FPC1_CLOSED FPC1_A9 FPC1_A11; do
  run "$n" "$OUT/$n.olean" "$LANE/$n.lean" "$LANE" || exit 1
done
for n in Stealth Horizons FarZone; do run "BHS1_$n" "$OUT/BHS1/$n.olean" "BHS1/$n.lean" . || exit 1; done
run BHR1 "$OUT/BHR1.olean" "$BHR/BHR1.lean" "$BHR" || exit 1
for n in FPC1_BH FPC1_FS FPC1_A10 FPC1_A14 FPC1_A13 FPC1_A12 FPC1_FULL; do
  run "$n" "$OUT/$n.olean" "$LANE/$n.lean" "$LANE" || exit 1
done
for n in Covariant Variations Stationary; do run "BHS1_$n" "$OUT/BHS1/$n.olean" "BHS1/$n.lean" . || exit 1; done
for n in GRAVCERT_Horizon GRAVCERT_Jstress GRAVCERT; do run "$n" "$OUT/$n.olean" "$GRAV/$n.lean" "$GRAV" || exit 1; done
run GCW1 "$OUT/GCW1.olean" "$GCW/GCW1.lean" "$GCW" || exit 1

echo "## HIL1 modules" >> "$B"
for n in $MODS; do
  run "$n" "$OUT/$n.olean" "$HERE/$n.lean" "$HERE" || exit 1
  NW=$(grep -c "warning" "$OUT/$n.log"); NE=$(grep -c ": error" "$OUT/$n.log"); NSW=$(grep -c "declaration uses" "$OUT/$n.log")
  echo "#   $n: errors $NE, warnings $NW, 'declaration uses sorry' lines $NSW, source lines $(wc -l < "$HERE/$n.lean" | tr -d ' ')" >> "$B"
  [ "$NSW" -eq 0 ] || FAIL=1
done

# axioms
nice -n 10 "$LEANB" -R "$HERE" "$HERE/HIL1_Axioms.lean" > "$OUT/HIL1_axioms.raw" 2>&1
ARC=$?
AN=$(grep -c "depends on axioms" "$OUT/HIL1_axioms.raw")
AS=$(grep -c "sorryAx" "$OUT/HIL1_axioms.raw")
ASTD=$(grep "depends on axioms" "$OUT/HIL1_axioms.raw" | grep -c "\[propext, Classical.choice, Quot.sound\]")
ANONE=$(grep -c "does not depend on any axioms" "$OUT/HIL1_axioms.raw")
AREQ=$(grep -c "^#print axioms" "$HERE/HIL1_Axioms.lean")
echo "HIL1_Axioms exit $ARC; #print lines $AREQ; axiom lines $AN, standard $ASTD, no-axiom lines $ANONE, sorryAx $AS" >> "$B"
[ $ARC -eq 0 ] && [ "$AS" -eq 0 ] && [ "$ASTD" -eq "$AN" ] && [ $((AN + ANONE)) -eq "$AREQ" ] || { echo "BUILD FAILED: axioms" >> "$B"; FAIL=1; }
{ echo "$HDR"
  echo "# command: lean -R <lane> HIL1_Axioms.lean -> exit $ARC"
  echo "# #print lines: $AREQ; axiom lines: $AN; standard [propext, Classical.choice, Quot.sound]: $ASTD; no-axiom lines: $ANONE; sorryAx lines: $AS"
  san < "$OUT/HIL1_axioms.raw"; } > "$HERE/hil1_axioms.out"

# source scan (code lines only; comment lines dropped)
SBAD=$(for n in $MODS HIL1_Axioms; do cat "$HERE/$n.lean"; done \
  | grep -E '(^|[^A-Za-z_])sorry([^A-Za-z_]|$)|^axiom |native_decide|(^|[^A-Za-z_])unsafe([^A-Za-z_]|$)|implemented_by' \
  | grep -vE '^\s*(--|/-|\*)' | wc -l | tr -d ' ')
echo "# HIL1 source scan: sorry / axiom / native_decide / unsafe / implemented_by code lines: $SBAD" >> "$B"
[ "$SBAD" -eq 0 ] || FAIL=1

# twins: each must fail to compile with an error in the twin file and no import error
{ echo "$HDR"
  echo "# Each twin must FAIL to compile: non-zero exit, an error in the twin file, no import error."
  TOK=0
  for i in 1 2 3 4; do
    f="$HERE/twins/HIL1_T$i.lean"
    nice -n 10 "$LEANB" -R "$HERE" "$f" > "$OUT/twin_T$i.log" 2>&1
    rc=$?
    E=$(grep -E ": error" "$OUT/twin_T$i.log" | head -1 | san | cut -c1-200)
    IMP=""; grep -q -E "unknown module|object file .* does not exist|unknown package|unknown constant|unknown identifier" "$OUT/twin_T$i.log" && IMP=" IMPORT OR NAME PROBLEM"
    if [ $rc -ne 0 ] && [ -z "$IMP" ] && [ -n "$E" ]; then V="FAILS AS REQUIRED"; TOK=$((TOK+1)); else V="DID NOT BITE$IMP"; fi
    echo "twin T$i exit $rc -> $V :: $E"
  done
  echo "# twins failing as required: $TOK/4"
  echo "$TOK" > "$OUT/twins_ok.txt"; } > "$HERE/hil1_twins.out"
TOK=$(cat "$OUT/twins_ok.txt")
echo "# twins failing as required: $TOK/4" >> "$B"
[ "$TOK" -eq 4 ] || { echo "BUILD FAILED: twins" >> "$B"; FAIL=1; }

# anchors after
anchors > "$OUT/anchors_post.txt"
{ echo "$HDR"
  echo "# SHA-256 of every record source in the import closure of the lane, before and after the build."
  if cmp -s "$OUT/anchors_pre.txt" "$OUT/anchors_post.txt"; then echo "# anchors: $(grep -vc '^#' "$OUT/anchors_pre.txt") files, UNCHANGED"; else echo "# anchors: CHANGED"; fi
  cat "$OUT/anchors_post.txt"; } > "$HERE/hil1_anchors.out"
cmp -s "$OUT/anchors_pre.txt" "$OUT/anchors_post.txt" || { echo "BUILD FAILED: anchors changed" >> "$B"; FAIL=1; }
grep -q "unresolved import" "$OUT/anchors_post.txt" && { echo "BUILD FAILED: unresolved import in anchors" >> "$B"; FAIL=1; }
echo "# anchors: $(grep -vc '^#' "$OUT/anchors_post.txt") files, $(cmp -s "$OUT/anchors_pre.txt" "$OUT/anchors_post.txt" && echo unchanged || echo CHANGED)" >> "$B"
PEAK=$(grep -hE "maximum resident set size" "$OUT"/*.time | awk '{print $1}' | sort -n | tail -1)
echo "# peak RSS over all modules (bytes): ${PEAK:-na}" >> "$B"
if [ $FAIL -eq 0 ]; then echo "HIL1 BUILD OK" >> "$B"; echo "HIL1 BUILD OK"; exit 0; else echo "HIL1 BUILD FAILED" >> "$B"; echo "HIL1 BUILD FAILED"; exit 1; fi
