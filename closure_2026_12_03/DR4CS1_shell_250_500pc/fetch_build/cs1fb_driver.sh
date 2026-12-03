#!/bin/bash
# DR4CS1 fetch-and-build lane: one background driver from the finished W1-shell download to the sealed catalogue.
# Each step writes a done marker and is skipped on a rerun; any failure stops the driver with its step name.
# One heavy stage at a time (swap near full); W2's resume (network, light) runs beside stage A-D.
# Run from the repository root:  nohup caffeinate -i nice -n 10 bash closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/cs1fb_driver.sh &
# kappa = 1/2 FITTED; footings never pooled; adopts nothing. Prints counts and hashes only.
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
F=closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build
L=real_research/data/widebinaries/dr4cs1_shell
SEXT=$L/side/real_research/data/widebinaries/dr4_extract
REL=dr4_push_2026_11_05/DP3_release_day/release_2026_12_02
DRV=$L/driver; mkdir -p $DRV
LOG=$DRV/driver.log
PY="python3 -B"
say() { echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] $*" | tee -a $LOG; }
done_() { [ -f $DRV/.done_$1 ]; }
mark() { date -u +%Y-%m-%dT%H:%M:%SZ > $DRV/.done_$1; }
stop() { say "STOP at $1: $2"; echo "STOPPED $1" > $DRV/STATUS; exit 3; }
run() { # name, command...
  local n=$1; shift
  if done_ $n; then say "skip $n (done)"; return 0; fi
  say "start $n"; local t0=$SECONDS
  "$@" > $DRV/$n.out 2>&1; local rc=$?
  [ $rc -eq 0 ] || stop $n "exit $rc (see $DRV/$n.out)"
  mark $n; say "OK $n ($((SECONDS - t0)) s)"
}
total_gb() { $PY - <<'EOF'
import json, glob
from pathlib import Path
L = Path("real_research/data/widebinaries/dr4cs1_shell")
b = sum(json.loads(p.read_text())["bytes"] for p in (L / "w1s_parts").glob("*.done.json"))
ob = L / "side/real_research/data/widebinaries/dr4_extract/w1_other_bytes.json"
b += sum(x["bytes"] for x in json.loads(ob.read_text())) if ob.exists() else 0
w2 = L / "w2/ledger.json"
b += sum(v.get("bytes", 0) for v in json.loads(w2.read_text()).values()) if w2.exists() else 0
tl = L / "transfer_ledger.json"
if tl.exists():
    d = json.loads(tl.read_text()); b += sum(v for k, v in d.items() if k not in ("w2_nss_ids",))
print(f"{b / 1e9:.3f}")
EOF
}
echo RUNNING > $DRV/STATUS

# 1. the download must have finished (the downloader prints RUN FINISHED); then assemble and check transport
if ! done_ w1s_run; then
  until grep -q "RUN FINISHED" $L/w1s_run.log 2>/dev/null; do
    grep -q "^STOP\|Traceback" $L/w1s_run.log 2>/dev/null && ! pgrep -qf "w1s_extract.py run --workers" && stop w1s_run "downloader stopped without finishing"
    sleep 60
  done
  mark w1s_run; say "OK w1s_run: $(grep 'RUN FINISHED' $L/w1s_run.log)"
fi
run w1s_assemble $PY $F/w1s_extract.py assemble
grep -q "^COMPLETE" $DRV/w1s_assemble.out || stop w1s_assemble "not COMPLETE"
say "$(grep -E '^total rows|^bytes' $DRV/w1s_assemble.out | tr '\n' ' ')"
cp $SEXT/manifest_dr4_bulk.json $F/w1s_manifest_dr4_bulk.json
run transport $PY $F/cs1fb_ids.py transport
say "transport: $(tail -1 $DRV/transport.out)"

# 2. W2 resumes in the background (network; at most 4 streams while no other transfer runs)
if ! done_ w2_fetch && ! pgrep -qf "w2s_nss_ids.py fetch"; then
  nohup nice -n 10 $PY $F/w2s_nss_ids.py fetch --workers 4 >> $L/w2/fetch.log 2>&1 &
  say "W2 fetch resumed in the background (pid $!)"
fi

# 3. builder stages A-D, then the component ids after cut 6 and their DR3 neighbours (for the DR3 proper-motion request)
run stage_abcd $PY $F/cs1fb_build.py stage-abcd --nproc 4
say "stage A-D: $(grep -E '^\[[ABCD]\]' $DRV/stage_abcd.out | tr '\n' ' ')"
run ids $PY $F/cs1fb_ids.py ids
say "ids: $(grep -E 'components_after_cut6|n_field\"' $DRV/ids.out | tr -d ' \n')"
# DR3 neighbourhood at once (the lead forwards the list): 4 streams beside W2's 4 (8 in all); projected bytes first, within the cap
if ! done_ dr3; then
  CAPDR3=$($PY -c "print(min(30.0, 300.0 - $(total_gb) - 25.0))")
  run dr3 $PY $F/cs1fb_ids.py dr3 --workers 4 --cap-gb $CAPDR3
  say "dr3: $(grep -E 'n_dr3_ids|components_with|dr3_ids_csv\"' $DRV/dr3.out | tr -d ' \n')"
  echo "DR3 ID LIST WRITTEN" > $DRV/STATUS_DR3
fi
# VET1 columns (Q4 of clean set C2) for the same components: spurious_signal and all_source_rvs by source_id, projected first
if ! done_ vet1; then
  CAPV=$($PY -c "print(min(60.0, 300.0 - $(total_gb) - 25.0))")
  if $PY $F/cs1fb_ids.py vet1 --workers 4 --cap-gb $CAPV > $DRV/vet1.out 2>&1; then mark vet1; say "vet1: $(grep -E 'csv_rows|\"bytes\"' $DRV/vet1.out | tr -d ' \n')"
  else say "vet1 NOT READ (C2 NOT BUILT by the frozen rule unless resolved): $(tail -2 $DRV/vet1.out | tr '\n' ' ')"; mark vet1; fi
fi

# 4. stage E (30 realisations, one file each), stage F (needed pairs, chunked chance density; re-worded gate passed)
run stage_e $PY $F/cs1fb_stage_e.py --ext $SEXT --out $L/stage_E --nproc 4
say "stage E: $(tail -1 $DRV/stage_e.out | cut -c1-200)"
run stage_f $PY $F/sf1s_stage_f.py --ext $SEXT --stage-e $L/stage_E --out $L/stage_F --shell-edges 250,500 --nproc 4
say "stage F: $(tail -1 $DRV/stage_f.out | cut -c1-240)"
cp $L/stage_F/sf1s_stage_f.json $F/shell_stage_f.json

# 5. W2 check and filter, correlation cache, candidates reaching cut 13
grep -q "W2 FETCH DONE" $L/w2/fetch.log || stop w2 "W2 not finished"
run w2_check1202 $PY $F/w2s_nss_ids.py check1202
grep -q "TRANSPORT IDENTICAL" $DRV/w2_check1202.out || stop w2_check1202 "W2 transport check differs"
run w2_filter $PY $F/w2s_nss_ids.py filter --ids $L/stage_F/sf1_needed_star_ids.npy --out-dir $L/w2/ids_shell --manifest-out $L/manifest_cs1_shell.json
cp $L/manifest_cs1_shell.json $F/manifest_cs1_shell.json
run corr_cache $PY $F/cs1fb_build.py corr-cache
run candidates $PY $F/cs1fb_build.py candidates
say "candidates: $(grep n_candidates $DRV/candidates.out | tr -d ' ')"

# 6. cut-13 cones by the W3 route (bulk), DP10's missing-source check, the neighbours manifest
if ! done_ w3; then
  [ -d $L/w3_footer_cache ] || cp -R real_research/data/widebinaries/dr4_extract_bulk/w3_footer_cache $L/w3_footer_cache
  CAPW3=$($PY -c "print(min(60.0, 300.0 - $(total_gb)))")
  run w3 $PY closure_2026_12_02/DR4BLK1_bulk_transport/w3_cones.py --stage-a $SEXT/stage_A.npz --pairs-csv $L/candidates_cs1_shell.csv \
      --spec-json $REL/spec_dr4.json --tag cs1_shell --out-dir $L/w3 --manifest $L/w3/w3_manifest_cs1_shell.json \
      --footer-cache $L/w3_footer_cache --cap-gb $CAPW3 --connections 8
fi
run dp10 $PY dr4_push_2026_11_05/DP10_cone_missing_check/b1_check.py --stage-a $SEXT/stage_A.npz --pairs-csv $L/candidates_cs1_shell.csv \
    --neighbours $L/w3/q1_cs1_shell_neighbours.fits --out-json $F/dp10_check_cs1_shell.json
$PY - <<EOF
import json, hashlib
nb = "$L/w3/q1_cs1_shell_neighbours.fits"
e = [dict(table="gaiadr4.all_source_astrometry (+ all_source_photometry G); transport: ESA bulk-download repository (W3 route, GO DR4CS1 FETCH 2026-12-03)",
          neighbours=nb, pairs="$L/candidates_cs1_shell.csv", include=True, sha256=hashlib.sha256(open(nb, "rb").read()).hexdigest(),
          dp10=json.load(open("$F/dp10_check_cs1_shell.json")).get("verdict")),
     dict(table="gaiadr4.crowded_field_source", include=False, reason="not searched (OWNER_DECISION_2026-11-15b Q10)"),
     dict(table="gaiadr4.gaia_source_environment", include=False, reason="not searched (OWNER_DECISION_2026-11-15b Q10)")]
json.dump(e, open("$L/neighbours_manifest_cs1_shell.json", "w"), indent=1)
json.dump(e, open("$F/neighbours_manifest_cs1_shell.json", "w"), indent=1)
EOF

# 7. the final catalogue, sealed at once; G-count against the planning count
run final $PY $F/cs1fb_build.py final
$PY -c "import json,sys; g=json.load(open('$F/wide_binaries_cs1_shell.json'))['G_count']; print(g); sys.exit(0 if g['within_factor_2'] else 1)" >> $LOG 2>&1 \
  || stop G_count "the shell count is outside a factor of 2 of the planning count 16,509"
say "final: $(grep -E 'n_pairs|_sha256' $DRV/final.out | tr -d ' \n')"
echo "SEALED CATALOGUE WRITTEN" > $DRV/STATUS_CATALOGUE

# 8. the ladder rungs (filters of the final catalogue), the NSS-off rung, then the K = 50 seed variants (builds only)
run ladder $PY $F/cs1fb_build.py ladder
run rung $PY $F/cs1fb_build.py final --rung --missing-cones extract-fallback
run seeds $PY $F/cs1fb_build.py final --seeds 50
say "ALL STEPS DONE"
echo "DONE" > $DRV/STATUS
