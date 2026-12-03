#!/bin/bash
# DR4VAR1: one offline build through the primary's G8 command (network removed), then optionally the frozen fit.
# usage: bash build_one.sh TAG READING CUT13 MISSING STAGE_DIR_OR_DEFAULT FIT(yes/no) [LAUNCHER]
# run from the repo root. Outputs: closure_2026_12_03/DR4VAR1_registered_reported_variants/out/TAG.*
set -u
TAG=$1; READING=$2; CUT13=$3; MISSING=$4; STAGE=$5; FIT=$6; LAUNCHER=${7:-prep_2026/gaia_dr4_prep/dr4_ready_1/dry_run_driver.py}
L=closure_2026_12_03/DR4VAR1_registered_reported_variants
O=$L/out; mkdir -p $O
R=dr4_push_2026_11_05/DP3_release_day/release_2026_12_02
SF1=real_research/data/widebinaries/dr4_extract_bulk/sf1/dr4_run/real_research/data/widebinaries/dr4_extract
STAGEARG=""
if [ "$STAGE" = "sf1" ]; then STAGEARG="--stage-dir $SF1"; fi
MISSARG=""
if [ "$MISSING" != "none" ]; then MISSARG="--missing-cones $MISSING"; fi
PY="caffeinate -i nice -n 17 python3 -I -B"
$PY dr4_push_2026_11_05/DP6_cut12_wiring/dp6_with_a17.py --a17-manifest $R/manifest_dr4.json --reading $READING \
  --report-json $O/$TAG.a17.json -- $LAUNCHER --release dr4 --manifest $R/manifest_dr4.json \
  --cut13 $CUT13 $MISSARG --neighbours-manifest $R/neighbours_manifest_dr4.json $STAGEARG \
  --out-csv $O/$TAG.csv > $O/$TAG.build.out 2>&1
echo "build exit $?" >> $O/$TAG.build.out
shasum -a 256 $O/$TAG.csv | awk '{print $1}' > $O/$TAG.sha256
echo "$TAG rows $(($(wc -l < $O/$TAG.csv) - 1)) sha $(cut -c1-16 $O/$TAG.sha256)"
if [ "$FIT" = "yes" ]; then
  $PY prep_2026/gaia_dr4_prep/wide_binary_pipeline.py --catalog $O/$TAG.csv > $O/$TAG.pipeline.log 2>&1
  echo "fit exit $?" >> $O/$TAG.pipeline.log
  grep -E 'catalog \[a0 (canonical|alt footing)\] +gamma_inf' $O/$TAG.pipeline.log
fi
