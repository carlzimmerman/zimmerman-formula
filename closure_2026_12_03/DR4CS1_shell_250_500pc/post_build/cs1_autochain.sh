#!/bin/bash
# DR4CS1 automatic chain (owner 2026-12-03, relayed: "okay run this all automatically please").
# Waits for the fetch lane's sealed catalogue, then runs post_build S5-S7, makes the commit point's explicit-path commit,
# and runs S8 (unseal once, score once). Rules fixed here before any shell data are read:
#   - DR3 proper motions for C2: used only if READY_PM exists (written after the delivered file is checked); the chain waits
#     for it at most PM_WAIT_H hours after the fetch lane's STATUS reads DONE, then runs without it (C2 NOT BUILT, criteria
#     section 6). VET1 columns: used if the fetch lane wrote them, else C2 NOT BUILT.
#   - any non-zero exit stops the chain and is written to the status file; nothing is retried automatically.
# Run from the repository root:  nohup caffeinate -i nice -n 10 bash <this file> > <scratch>/autochain.log 2>&1 &
# kappa = 1/2 FITTED; footings never pooled; adopts nothing.
set -u
P=closure_2026_12_03/DR4CS1_shell_250_500pc/post_build
D=real_research/data/widebinaries/dr4cs1_shell
L=real_research/data/widebinaries/dr4cs1_post
ST=$P/out/AUTOCHAIN_STATUS.txt
PM=$D/ids/cs1_dr3_pm.csv
READY_PM=$D/ids/cs1_dr3_pm.READY
VET1=$D/ids/cs1_vet1_columns.csv
PM_WAIT_H=3
mkdir -p "$L" "$P/out"
say() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" | tee -a "$ST"; }
[ -d .git ] || { echo "run from the repository root"; exit 2; }

say "autochain started (pid $$); waiting for $D/driver/STATUS = DONE"
while true; do
  s=$(cat "$D/driver/STATUS" 2>/dev/null | head -1)
  case "$s" in
    DONE*) break ;;
    FAIL*|STOP*) say "fetch lane driver reports '$s': chain stopped, nothing unsealed"; exit 3 ;;
  esac
  sleep 300
done
say "fetch lane DONE; waiting up to ${PM_WAIT_H} h for DR3 proper motions ($READY_PM)"
t_end=$(( $(date +%s) + PM_WAIT_H * 3600 ))
while [ ! -f "$READY_PM" ] && [ "$(date +%s)" -lt "$t_end" ]; do sleep 300; done

ARGS=""
if [ -f "$READY_PM" ] && [ -s "$PM" ]; then ARGS="$ARGS --dr3-pm $PM"; say "DR3 proper motions: $PM (sha256 $(shasum -a 256 "$PM" | cut -c1-16))"
else say "DR3 proper motions not delivered in time: C2 will be NOT BUILT (criteria section 6)"; fi
if [ -s "$VET1" ]; then ARGS="$ARGS --vet1-csv $VET1"; say "VET1 columns: $VET1 (sha256 $(shasum -a 256 "$VET1" | cut -c1-16))"
else say "VET1 columns absent: C2 will be NOT BUILT (criteria section 6)"; fi

say "S5-S7 starting"
python3 -B $P/cs1_post_build.py $ARGS all > "$L/post_build_all.log" 2>&1
rc=$?; say "S5-S7 exit $rc"
[ $rc -eq 0 ] || { say "chain stopped before the commit point; nothing unsealed"; exit 4; }
[ -s $P/out/COMMIT_POINT.txt ] || { say "COMMIT_POINT.txt missing: stopped; nothing unsealed"; exit 5; }

say "commit point: running the explicit-path command in $P/out/COMMIT_POINT.txt"
# the file is one shell command whose quoted message spans lines: check its shape, then run the file itself
head -c 8 $P/out/COMMIT_POINT.txt | grep -q '^git add ' || { say "commit command does not start with 'git add ': stopped"; exit 6; }
if grep -q -E 'git add (-A|\.|--all)( |$)' $P/out/COMMIT_POINT.txt; then say "commit command not explicit-path: stopped"; exit 6; fi
bash $P/out/COMMIT_POINT.txt >> "$ST" 2>&1
rc=$?; say "commit point exit $rc ($(git log -1 --format=%h -- $P/out/manifest_S5_S7.json))"
[ $rc -eq 0 ] || { say "commit failed: stopped; nothing unsealed"; exit 7; }

say "S8 starting (unseal once, score once)"
python3 -B $P/cs1_post_build.py $ARGS s8 > "$L/post_build_s8.log" 2>&1
rc=$?; say "S8 exit $rc"
[ $rc -eq 0 ] && say "S8 DONE: read $P/out/S8/cs1_score.out" || say "S8 FAILED: read $L/post_build_s8.log (a rerun needs --second-run-after-crash)"
exit $rc
