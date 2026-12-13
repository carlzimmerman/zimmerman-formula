#!/usr/bin/env bash
# QW5_VERIFY_LEAN_B rerun of record. Information only; adopts nothing; changes no gate word.
#
# usage: V5_rerun.sh <repo_root> <scratch_root>
#
# Stages byte-identical copies of the eight audited lane folders outside the repository
# (one-line REPO override on the copy only), rebuilds each lane from source with the record
# Lake project's .lake/build folder OFF LEAN_PATH into an empty <out> folder outside the
# repo, then runs the MOVING_ACTION covariant control + --mutate-measure twin, the Bridge
# rebuild (astra_63_push/check_bridge.sh) and its examples, and finally the audit
# (V5_audit.py). Nothing inside the repository is written except this lane's own folder.
set -euo pipefail

REPO=${1:?usage: V5_rerun.sh <repo_root> <scratch_root>}
S=${2:?usage: V5_rerun.sh <repo_root> <scratch_root>}
HERE=$(cd "$(dirname "$0")" && pwd)
export QW5B_REPO="$REPO"

python3 -B "$HERE/V5_stage.py" "$S" "$REPO"

run_lane () {  # $1 lane, $2 script
  rm -rf "$S/builds/$1"
  mkdir -p "$S/builds/$1"
  ( cd "$S/lanes/$1" && nice -n 10 python3 -B "$2" "$S/builds/$1" ) \
    > "$S/captures/$1.rerun.out" 2>&1
  echo "$1 $(tail -n 1 "$S/captures/$1.rerun.out")"
}

run_lane QW4_S12D_HELD      build_s12d.py
run_lane QW4_ELV1_CENTER    build_qw4ec.py
run_lane QW4_B7_NOVIKRUSAL  build_qw4b7.py
run_lane QW4_GAMMA_LIMIT    build_qw4gl.py
run_lane QW4_HEALTH_CONST   build_qw4hc.py
run_lane QW4_MOVING_ACTION  build_qw4.py
run_lane QW4_A1_CENTRES     build_qw4a1.py

# MOVING_ACTION frozen Python twin: control 16/16 (exit 0), --mutate-measure 13/16 (exit 1)
( cd "$S/lanes/QW4_MOVING_ACTION" && python3 -B qw4_covariant_lift.py ) \
  > "$S/captures/QW4_MOVING_ACTION.covariant_control.rerun.out" 2>&1
( cd "$S/lanes/QW4_MOVING_ACTION" && python3 -B qw4_covariant_lift.py --mutate-measure ) \
  > "$S/captures/QW4_MOVING_ACTION.covariant_mutate_measure.rerun.out" 2>&1 || true

# Bridge (record file, read-only): owner-extended scope, FROZEN_CRITERIA.md §10
( cd "$REPO/astra_63_push" && bash check_bridge.sh ) \
  > "$S/captures/BRIDGE.check_bridge.rerun.out" 2>&1
( cd "$REPO/astra_63_push" && python3 -B bridge_examples.py ) \
  > "$S/captures/BRIDGE.bridge_examples.rerun.out" 2>&1

# strict second rebuild: record .lake/build OFF LEAN_PATH, Unheld from source
LEANROOT="$REPO/fable_independent_2026/lean_2026"
O="$S/bridge_strict"; rm -rf "$O"; mkdir -p "$O"
BASE=$( cd "$LEANROOT" && lake env printenv LEAN_PATH )
BASE=$( python3 -c 'import sys
root, base = sys.argv[1], sys.argv[2]
print(":".join(p for p in base.split(":") if not p.startswith(root + "/.lake/build")))' \
  "$LEANROOT" "$BASE" )
LEANB=$( cd "$LEANROOT" && lake env which lean )
env LEAN_PATH="$O:$BASE" LEAN_NUM_THREADS=1 nice -n 10 "$LEANB" -DwarningAsError=true \
  -R "$REPO/astra_63_push" -o "$O/Unheld.olean" "$REPO/astra_63_push/Unheld.lean" \
  > "$S/captures/BRIDGE.strict_unheld.out" 2>&1
env LEAN_PATH="$O:$BASE" LEAN_NUM_THREADS=1 nice -n 10 "$LEANB" -DwarningAsError=true \
  "$REPO/astra_63_push/Bridge.lean" > "$S/captures/BRIDGE.strict_bridge.out" 2>&1

# audit + sanitized captures
python3 -B "$HERE/V5_audit.py" "$S" "$REPO" > "$S/captures/V5_audit.rerun.out" 2>&1
python3 -B "$HERE/V5_collect.py" "$S" "$REPO"

tail -n 3 "$S/captures/V5_audit.rerun.out"
