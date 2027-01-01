#!/bin/bash
# SLC1, the whole reading with one command.   bash run_all.sh way     the runs of the frozen page (rule.json, slc1.out, slc1_own_check.out)
#                                             bash run_all.sh feet    WDS1's repaired runs (rule_feet.json, slc1_feet.out, slc1_own_check_feet.out)
# Reads points.json as it stands (made by slc1_points.py, then slc1_png.py). About five minutes.
# Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
set -e
cd "$(dirname "$0")"; n=${1:-way}; s=""; [ "$n" = way ] || s="_$n"
nice -n 10 python3 -I slc1_rule.py "$n" > "slc1_rule$s.out"
nice -n 10 python3 -I slc1.py "$n" > "slc1$s.out"
nice -n 10 python3 -I slc1_own_check.py "$n" > "slc1_own_check$s.out"
grep -E "^(WORDS, BY|WORDS, ALL)|^  (the rule|older rule|ordinary halo)(:| +window)" "slc1$s.out" | head -20
if [ -f slc1.out ] && [ -f slc1_feet.out ]; then echo; python3 -I slc1_both.py | tee slc1_both.out; fi
