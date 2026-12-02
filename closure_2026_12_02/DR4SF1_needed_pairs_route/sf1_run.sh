#!/bin/bash
# DR4SF1 driver. E1 on DR3 (route, builder CSV, twin T1) gates everything on DR4; nothing on DR4 runs unless every gate
# passes. Usage: sf1_run.sh <side root> [nproc]. Run from the repository root. Low priority is set by the caller.
set -u
SD="$1"; NP="${2:-4}"; L=closure_2026_12_02/DR4SF1_needed_pairs_route
W=real_research/data/widebinaries
say() { echo "[$(date -u +%H:%M:%S)] $*"; }
gate() { python3 -I -c "import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if eval(sys.argv[2], {}, d) else 1)" "$1" "$2"; }

say "E1 on DR3: step 1"
rm -rf "$SD/dr3_twin"; mkdir -p "$SD/dr3_run" "$SD/dr3_twin"
if [ "${SF1_KEEP_DR3_STEP1:-0}" = 1 ] && [ -s "$SD/dr3_run/$W/dr3_extract/sf1_stage_f.json" ]; then say "DR3 step 1: kept from the earlier run of this driver"
else python3 -B $L/sf1_stage_f.py --release dr3 --side "$SD/dr3_run" --nproc "$NP" --needed builder --compare-live > "$SD/dr3_run/sf1_stage_f.out" 2>&1 || { say "DR3 step 1 failed"; exit 2; }
fi
J3="$SD/dr3_run/$W/dr3_extract/sf1_stage_f.json"
gate "$J3" "E1a_pairs_equal and E1a_features_equal and E1a_R_bit_equal == E1a_R_compared" || { say "E1(a) NOT IDENTICAL"; cat "$J3"; exit 3; }
say "E1(a) passes: R bit-equal on every needed pair"
# E1(b), as run (departure D1): the same launcher and the same correlation answers, once on the live complete stage-F
# file (reference) and once on the route's partial one; the two CSVs must have the same sha256
rm -rf "$SD/dr3_full"; mkdir -p "$SD/dr3_full"; rm -f "$SD/dr3_run/$W/dr3_extract/stage_G_corr.npz"
python3 -B $L/sf1_build.py --release dr3 --side "$SD/dr3_full" --reference-full-stage-f > "$SD/dr3_full/sf1_build.out" 2>&1 || { say "DR3 reference build failed"; tail -5 "$SD/dr3_full/sf1_build.out"; exit 4; }
python3 -B $L/sf1_build.py --release dr3 --side "$SD/dr3_run" > "$SD/dr3_run/sf1_build.out" 2>&1 || { say "DR3 build failed"; tail -5 "$SD/dr3_run/sf1_build.out"; exit 4; }
REF=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['csv_sha256'])" "$SD/dr3_full/$W/dr3_extract/sf1_build.json")
gate "$SD/dr3_run/$W/dr3_extract/sf1_build.json" "csv_sha256 == '$REF'" || { say "E1(b) NOT IDENTICAL: the route's CSV differs from the reference"; exit 5; }
say "E1(b) passes: the route's DR3 CSV equals the full-stage-F reference ($REF)"
gate "$SD/dr3_run/$W/dr3_extract/sf1_build.json" "csv_equal_to_live" && say "  and equals the committed live DR3 CSV" || say "  (the committed live DR3 CSV has a different sha256: see departure D1)"
# twin T1: the R of one kept pair (the first row of the builder's DR3 CSV) replaced by NaN
python3 -I -B - "$SD" <<'PY' || { echo "twin setup failed"; exit 6; }
import sys, csv, numpy as np
from pathlib import Path
sd = Path(sys.argv[1]); W = Path("real_research/data/widebinaries")
src = sd / "dr3_run" / W / "dr3_extract" / "stage_F.npz"; dst = sd / "dr3_twin" / W / "dr3_extract"; dst.mkdir(parents=True, exist_ok=True)
row = next(csv.DictReader(open(W / "dr3_extract" / "wide_binaries_dr3.csv")))
F = dict(np.load(src)); sid = np.load(W / "dr3_extract" / "stage_A.npz")["source_id"]
k = np.flatnonzero((sid[F["a"]] == int(row["source_id1"])) & (sid[F["b"]] == int(row["source_id2"])))
assert len(k) == 1 and np.isfinite(F["R"][k[0]])
F["R"][k[0]] = np.nan; np.savez(dst / "stage_F.npz", **F)
print("twin T1: R of pair", row["source_id1"], row["source_id2"], "replaced by NaN")
PY
python3 -B $L/sf1_build.py --release dr3 --side "$SD/dr3_twin" > "$SD/dr3_twin/sf1_build.out" 2>&1 || { say "twin build failed"; exit 7; }
gate "$SD/dr3_twin/$W/dr3_extract/sf1_build.json" "csv_sha256 != '$REF'" || { say "TWIN T1 DID NOT BITE"; exit 8; }
say "twin T1 bites. E1: PARALLEL ROUTE IDENTICAL"

# DR4: the frozen builder's own stage G cannot run on DR4 (its stage A has no non_single_star column; the release chain's
# driver does the cuts, step G8). The DR4 product of this lane is the side stage-F file alone (departure D2):
#   python3 -B closure_2026_12_02/DR4SF1_needed_pairs_route/sf1_stage_f.py --release dr4 --side <side>/dr4_run --needed wide
