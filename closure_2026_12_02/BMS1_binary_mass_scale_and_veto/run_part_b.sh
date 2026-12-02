#!/bin/bash
# BMS1 Part B trigger (FROZEN_CRITERIA.md B3): wait until origin/main holds the release session's committed DR4 fit
# lines (release_2026_12_02/pipeline_dr4.log), then run the veto. Reads nothing of G8 / G5 / fits before that.
REPO=$(cd "$(dirname "$0")/../.." && pwd); cd "$REPO"
REL=dr4_push_2026_11_05/DP3_release_day/release_2026_12_02
LOGF=$REL/pipeline_dr4.log
LANE=closure_2026_12_02/BMS1_binary_mass_scale_and_veto
while true; do
  git fetch -q origin 2>/dev/null
  if git cat-file -e origin/main:$LOGF 2>/dev/null; then break; fi
  sleep 600
done
echo "trigger: $(git log -1 --format='%h %cI' origin/main -- $LOGF)"
mkdir -p $LANE/partb_dr4
git show origin/main:$LOGF > $LANE/partb_dr4/pipeline_dr4_committed.log
CAT=$REL/wide_binaries_dr4.csv
FL=$(ls real_research/data/widebinaries/dr4_extract/nss_ids/ 2>/dev/null | grep -i multiplicity | head -1)
echo "catalogue $CAT; flags file: ${FL:-NONE}"
[ -n "$FL" ] || { echo "no nss_multiplicity id file from G5: needs the narrow upload query (B1)"; exit 3; }
python3 -B $LANE/bms1_veto.py --catalog $CAT --flags real_research/data/widebinaries/dr4_extract/nss_ids/$FL \
  --ref-log $LANE/partb_dr4/pipeline_dr4_committed.log --work $LANE/partb_dr4
