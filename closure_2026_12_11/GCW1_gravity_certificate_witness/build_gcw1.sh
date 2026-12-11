#!/usr/bin/env bash
# GCW1 build from ZERO compiled files: R (GRAVCERT's chain, master, axioms, six mutants, its K0/K1 control on a
# scratch copy of its folder), then GCW1, GCW1_Axioms, the four twins, and the anchors before/after.
# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
# Usage: bash build_gcw1.sh <out dir>   (the out dir must lie outside the repository; it is emptied)
# Writes into the lane folder only: gcw1_build.out, gcw1_axioms.out, gcw1_twins.out, gcw1_anchors.out.
# Nothing is written into the GRAVCERT folder, FPC1, BHS1, BHR1, ELV1, DRV1 or lakefile.toml.
set -u
OUTARG="${1:?usage: build_gcw1.sh <out dir>}"
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
# GRAVCERT's sources: its own folder when present; otherwise (or with GCW1_FROM_COPY=1) the byte-identical copy
# `gravcert_src/` of this lane (see COPY_MANIFEST.md). In copy mode the four outputs carry the suffix _COPY.
GRAVREL="deepseek_push/AGENTS_2026_12_10/GRAVCERT"; MODE="original"; SUF=""
if [ "${GCW1_FROM_COPY:-0}" = "1" ] || [ ! -d "$REPO/$GRAVREL" ]; then
  GRAVREL="closure_2026_12_11/GCW1_gravity_certificate_witness/gravcert_src"; MODE="copy"; SUF="_COPY"
fi
GRAV="$REPO/$GRAVREL"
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
mkdir -p "$OUT/BHS1" "$OUT/tmp"

HDR="# GCW1. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
B="$OUT/gcw1_build.out"
san() { sed -e "s|$REPOP/||g" -e "s|$REPO/||g" -e "s|$OUT|<out>|g" -e "s|$HOME|<home>|g"; }
finish() { [ -f "$B" ] && san < "$B" > "$HERE/gcw1_build$SUF.out"; }
trap finish EXIT

# ---- C1: anchors before (every GRAVCERT file; every local source in the import closure of the GRAVCERT modules)
anchors() {
  python3 - "$REPO" "$GRAVREL" <<'PY'
import hashlib, os, re, sys
repo = sys.argv[1]
roots = ["fable_independent_2026/lean_2026", "closure_2026_12_10/FPC1_first_principles_chain",
         "closure_2026_12_10/BHR1_black_hole_relations", sys.argv[2]]
G = sys.argv[2]
def resolve(mod):
    rel = mod.replace(".", "/") + ".lean"
    for r in roots:
        if os.path.exists(os.path.join(repo, r, rel)):
            return os.path.join(r, rel)
    return None
files, seen, todo = set(), set(), []
for dp, dn, fn in os.walk(os.path.join(repo, G)):
    for f in fn:
        q = os.path.relpath(os.path.join(dp, f), repo)
        files.add(q)
        if f.endswith(".lean"):
            todo.append(q)
while todo:
    p = todo.pop()
    if p in seen:
        continue
    seen.add(p); files.add(p)
    for line in open(os.path.join(repo, p), encoding="utf-8"):
        m = re.match(r"^import\s+(\S+)", line)
        if m and not m.group(1).startswith(("Mathlib", "Init", "Lean", "Std", "Batteries")):
            q = resolve(m.group(1))
            if q is None:
                print("# unresolved import", m.group(1), "in", p)
            else:
                todo.append(q)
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
MLREV="$(python3 -c 'import json,sys; m=json.load(open("lake-manifest.json")); print([p["rev"] for p in m["packages"] if p["name"]=="mathlib"][0])')"
{ echo "$HDR"
  echo "# toolchain: $("$LEANB" --version)"
  echo "# lean-toolchain file: $(cat lean-toolchain)"
  echo "# Mathlib revision (lake-manifest.json): $MLREV"
  echo "# LEAN_PATH = <out>:<lake env LEAN_PATH>; LEAN_NUM_THREADS=2; every lean call under nice -n 10, one at a time"
  echo "# GRAVCERT sources ($MODE): $GRAVREL
# zero compiled files: <out> emptied before the run"
  echo "# format: <module> exit <code> <wall seconds>"
  echo "## R: GRAVCERT rebuild in build_gravecert.sh's order"; } > "$B"

FAIL=0
run() { # name olean source root
  local t0=$(date +%s)
  nice -n 10 "$LEANB" -R "$4" -o "$2" "$3" > "$OUT/$1.log" 2>&1
  local rc=$?
  local t1=$(date +%s)
  echo "$1 exit $rc $((t1-t0))s" >> "$B"
  echo "$1 exit $rc $((t1-t0))s"
  if [ $rc -ne 0 ]; then tail -40 "$OUT/$1.log" | san >> "$B"; echo "NOT REPRODUCED: module $1" >> "$B"; FAIL=1; fi
  return $rc
}
waitmem() { # wait while the system-wide free percentage is under 20
  local p
  while :; do
    p=$(memory_pressure | tail -1 | grep -oE '[0-9]+%' | tr -d '%')
    echo "# free memory before $1: ${p:-unknown}%" >> "$B"
    [ -z "$p" ] && break
    [ "$p" -ge 20 ] && break
    sleep 30
  done
}

for n in FPC1 FPC1_A1 FPC1_A2 FPC1_A5 FPC1_A6 FPC1_CLOSED FPC1_A9 FPC1_A11; do
  run "$n" "$OUT/$n.olean" "$LANE/$n.lean" "$LANE" || exit 1
done
for n in Stealth Horizons FarZone; do run "BHS1_$n" "$OUT/BHS1/$n.olean" "BHS1/$n.lean" . || exit 1; done
run BHR1 "$OUT/BHR1.olean" "$BHR/BHR1.lean" "$BHR" || exit 1
for n in FPC1_BH FPC1_FS FPC1_A10 FPC1_A14 FPC1_A13 FPC1_A12 FPC1_FULL; do
  run "$n" "$OUT/$n.olean" "$LANE/$n.lean" "$LANE" || exit 1
done
run BHS1_Covariant "$OUT/BHS1/Covariant.olean" "BHS1/Covariant.lean" . || exit 1
run BHS1_Variations "$OUT/BHS1/Variations.olean" "BHS1/Variations.lean" . || exit 1
run GRAVCERT_Horizon "$OUT/GRAVCERT_Horizon.olean" "$GRAV/GRAVCERT_Horizon.lean" "$GRAV" || exit 1
run GRAVCERT_Jstress "$OUT/GRAVCERT_Jstress.olean" "$GRAV/GRAVCERT_Jstress.lean" "$GRAV" || exit 1
waitmem GRAVCERT
t0=$(date +%s)
/usr/bin/time -l nice -n 10 "$LEANB" -R "$GRAV" -o "$OUT/GRAVCERT.olean" "$GRAV/GRAVCERT.lean" > "$OUT/GRAVCERT.log" 2> "$OUT/GRAVCERT.time"
rc=$?; t1=$(date +%s)
echo "GRAVCERT exit $rc $((t1-t0))s" >> "$B"
[ $rc -eq 0 ] || { tail -40 "$OUT/GRAVCERT.log" | san >> "$B"; echo "NOT REPRODUCED: module GRAVCERT" >> "$B"; exit 1; }
RSS=$(grep -E "maximum resident set size" "$OUT/GRAVCERT.time" | awk '{print $1}')
echo "# GRAVCERT.lean peak RSS (bytes): ${RSS:-unavailable} (record 5927780352)" >> "$B"
NWARNM=$(grep -c "warning" "$OUT/GRAVCERT.log"); NERRM=$(grep -c "error" "$OUT/GRAVCERT.log")
echo "# GRAVCERT.lean log errors / warnings: $NERRM / $NWARNM" >> "$B"

# R: axioms
nice -n 10 "$LEANB" -R "$GRAV" "$GRAV/GRAVCERT_Axioms.lean" > "$OUT/GRAVCERT_axioms.raw" 2>&1
rc=$?
echo "GRAVCERT_Axioms exit $rc" >> "$B"
N=$(grep -c "depends on axioms" "$OUT/GRAVCERT_axioms.raw")
NS=$(grep -c "sorryAx" "$OUT/GRAVCERT_axioms.raw")
NSTD=$(grep "depends on axioms" "$OUT/GRAVCERT_axioms.raw" | grep -c "\[propext, Classical.choice, Quot.sound\]")
NREC=$(grep "^# declarations with axiom lines:" "$GRAV/GRAVCERT_axioms.out" | grep -oE '[0-9]+' | head -1)
echo "# GRAVCERT axiom lines $N (committed record $NREC) / standard $NSTD / sorryAx $NS" >> "$B"
[ $rc -eq 0 ] && [ "$NS" -eq 0 ] && [ "$NSTD" -eq "$N" ] && [ "$N" -eq "$NREC" ] || { echo "NOT REPRODUCED: axioms" >> "$B"; FAIL=1; }
# R: source cleanliness (GRAVCERT modules and mutants, the chain sources)
NBAD=$(cat "$GRAV"/*.lean "$GRAV"/mutate/*.lean "$LANE"/FPC1.lean "$LANE"/FPC1_A1.lean "$LANE"/FPC1_A2.lean \
  "$LANE"/FPC1_A5.lean "$LANE"/FPC1_A6.lean "$LANE"/FPC1_CLOSED.lean "$LANE"/FPC1_A9.lean "$LANE"/FPC1_A11.lean \
  "$LANE"/FPC1_BH.lean "$LANE"/FPC1_FS.lean "$LANE"/FPC1_A10.lean "$LANE"/FPC1_A14.lean "$LANE"/FPC1_A13.lean \
  "$LANE"/FPC1_A12.lean "$LANE"/FPC1_FULL.lean BHS1/Stealth.lean BHS1/Horizons.lean \
  BHS1/FarZone.lean BHS1/Covariant.lean BHS1/Variations.lean "$BHR/BHR1.lean" \
  | grep -E '(^|[^A-Za-z_])sorry([^A-Za-z_]|$)|^axiom |native_decide' | grep -vE '^\s*(--|/-|\*)' | wc -l | tr -d ' ')
echo "# R source scan (GRAVCERT + mutants + chain sources built here): sorry / axiom / native_decide code lines: $NBAD" >> "$B"
[ "$NBAD" -eq 0 ] || FAIL=1

# R: the six mutants
MUT="$OUT/mutate.txt"; : > "$MUT"
for i in 1 2 3 4 5 6; do
  nice -n 10 "$LEANB" -R "$GRAV" "$GRAV/mutate/GRAVCERT_MUTATE_M$i.lean" > "$OUT/mutate_M$i.log" 2>&1
  rc=$?
  E=$(grep -E "error" "$OUT/mutate_M$i.log" | head -1 | san)
  IMP=""; grep -q -E "unknown module|object file .* does not exist|unknown package" "$OUT/mutate_M$i.log" && IMP=" IMPORT PROBLEM"
  if [ $rc -ne 0 ] && [ -z "$IMP" ]; then V="FAILS AS REQUIRED"; else V="DID NOT BITE$IMP"; fi
  echo "mutant M$i exit $rc -> $V :: $E" >> "$MUT"
done
cat "$MUT" >> "$B"
MUTOK=$(grep -c "FAILS AS REQUIRED" "$MUT")
echo "# mutants failing as required: $MUTOK/6" >> "$B"
[ "$MUTOK" -eq 6 ] || { echo "NOT REPRODUCED: mutants" >> "$B"; FAIL=1; }

# R: GRAVCERT's K0/K1 control. gravecert_k0.py writes gravecert_k0.json into its --root folder, so it is run on a
# scratch copy of the GRAVCERT folder (<out>/gravcert_copy), never on the folder itself; its temp files go to <out>/tmp.
cp -R "$GRAV" "$OUT/gravcert_copy"
waitmem K0K1
TMPDIR="$OUT/tmp" nice -n 10 python3 "$OUT/gravcert_copy/gravecert_k0.py" --lean "$LEANB" --leanpath "$LEAN_PATH" \
  --root "$OUT/gravcert_copy" --repo "$REPO" --k1 > "$OUT/k0.txt" 2>&1
K0RC=$?
echo "# GRAVCERT K0/K1 (run on a scratch copy of the folder; json written into the copy only): exit $K0RC" >> "$B"
san < "$OUT/k0.txt" >> "$B"

# ---- GCW1 (C3)
echo "## GCW1" >> "$B"
t0=$(date +%s)
nice -n 10 "$LEANB" -R "$HERE" -o "$OUT/GCW1.olean" "$HERE/GCW1.lean" > "$OUT/GCW1.log" 2>&1
rc=$?; t1=$(date +%s)
NW=$(grep -c "warning" "$OUT/GCW1.log"); NE=$(grep -c "error" "$OUT/GCW1.log")
echo "GCW1 exit $rc $((t1-t0))s; errors $NE, warnings $NW" >> "$B"
san < "$OUT/GCW1.log" | head -40 >> "$B"
GRC=$rc
nice -n 10 "$LEANB" -R "$HERE" "$HERE/GCW1_Axioms.lean" > "$OUT/GCW1_axioms.raw" 2>&1
ARC=$?
GN=$(grep -c "depends on axioms" "$OUT/GCW1_axioms.raw")
GS=$(grep -c "sorryAx" "$OUT/GCW1_axioms.raw")
GSTD=$(grep "depends on axioms" "$OUT/GCW1_axioms.raw" | grep -c "\[propext, Classical.choice, Quot.sound\]")
GNONE=$(grep -c "does not depend on any axioms" "$OUT/GCW1_axioms.raw")
echo "GCW1_Axioms exit $ARC; axiom lines $GN, standard $GSTD, no-axiom lines $GNONE, sorryAx $GS" >> "$B"
GBAD=$(cat "$HERE/GCW1.lean" "$HERE/GCW1_Axioms.lean" | grep -E '(^|[^A-Za-z_])sorry([^A-Za-z_]|$)|^axiom |native_decide' | wc -l | tr -d ' ')
echo "# GCW1 source scan: sorry / axiom / native_decide lines: $GBAD" >> "$B"
{ echo "$HDR"
  echo "# command: lean -R <lane> GCW1_Axioms.lean -> exit $ARC"
  echo "# axiom lines: $GN; standard-axiom lines [propext, Classical.choice, Quot.sound]: $GSTD; no-axiom lines: $GNONE; sorryAx lines: $GS"
  echo "# GRAVCERT_Axioms.lean rerun (R): axiom lines $N (record $NREC); standard $NSTD; sorryAx $NS"
  echo "## GCW1_Axioms.lean output"
  san < "$OUT/GCW1_axioms.raw"
  echo "## GRAVCERT_Axioms.lean output (rebuild)"
  san < "$OUT/GRAVCERT_axioms.raw"; } > "$HERE/gcw1_axioms$SUF.out"

# ---- twins (C5)
{ echo "$HDR"
  echo "# Each twin must FAIL to compile: non-zero exit, an error in the twin file, no import error."
  for i in 1 2 3 4; do
    f="$HERE/twins/GCW1_T$i.lean"
    nice -n 10 "$LEANB" -R "$HERE" "$f" > "$OUT/twin_T$i.log" 2>&1
    rc=$?
    PL=$(grep -n -- "-- planted" "$f" | head -1 | cut -d: -f1)
    echo "## T$i (planted statement line $PL)"
    grep -E "error" "$OUT/twin_T$i.log" | head -3 | san
    IMP=""; grep -q -E "unknown module|object file .* does not exist|unknown package" "$OUT/twin_T$i.log" && IMP="IMPORT PROBLEM"
    if [ $rc -ne 0 ] && [ -z "$IMP" ]; then echo "exit $rc -> FAILS AS REQUIRED"; else echo "exit $rc -> DID NOT FAIL AS REQUIRED $IMP"; fi
  done; } > "$HERE/gcw1_twins$SUF.out"
TOK=$(grep -c "FAILS AS REQUIRED" "$HERE/gcw1_twins$SUF.out")
echo "# twins failing as required: $TOK/4" >> "$B"

# ---- C1: anchors after
anchors > "$OUT/anchors_post.txt"
NA=$(grep -vc '^#' "$OUT/anchors_pre.txt")
if cmp -s "$OUT/anchors_pre.txt" "$OUT/anchors_post.txt"; then AV="UNCHANGED"; else AV="CHANGED"; fi
{ echo "$HDR"
  echo "# C1 anchors: SHA-256 of every file of the GRAVCERT folder (recursive) and every local Lean source in the"
  echo "# import closure of its modules (FPC1, BHS1, BHR1, ELV1, DRV1), before and after the run."
  echo "# files: $NA; before vs after: $AV"
  if [ "$AV" = "CHANGED" ]; then diff "$OUT/anchors_pre.txt" "$OUT/anchors_post.txt"; fi
  echo "## sha256 (before)"
  cat "$OUT/anchors_pre.txt"; } > "$HERE/gcw1_anchors$SUF.out"
echo "# anchors: $NA files, $AV" >> "$B"

OK=1
[ $FAIL -eq 0 ] && [ $K0RC -eq 0 ] || OK=0
[ $GRC -eq 0 ] && [ $NE -eq 0 ] && [ $ARC -eq 0 ] && [ "$GS" -eq 0 ] && [ "$GSTD" -eq "$GN" ] && [ "$GBAD" -eq 0 ] || OK=0
[ "$TOK" -eq 4 ] && [ "$AV" = "UNCHANGED" ] || OK=0
if [ $OK -eq 1 ]; then echo "GCW1 BUILD OK: R holds; GCW1 exit 0; axioms standard; twins 4/4; anchors unchanged" >> "$B"
else echo "GCW1 BUILD CONTROL FAILURE" >> "$B"; fi
san < "$B" > "$HERE/gcw1_build$SUF.out"
tail -5 "$HERE/gcw1_build$SUF.out"
[ $OK -eq 1 ]
