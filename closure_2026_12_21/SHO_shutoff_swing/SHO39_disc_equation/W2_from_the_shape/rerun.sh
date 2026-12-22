#!/bin/sh
# W2: reruns everything in this folder (about 20 minutes on a busy machine, one process). Usage: sh rerun.sh
cd "$(dirname "$0")"; mkdir -p out; R="stars' pull rises with radius"; T="T (action's disc effect)"
for s in "clean" "clean inside" "beyond"; do python3 w2_vars.py run "$s"; done; python3 w2_vars.py print > out/cv.out
python3 w2_infl.py > out/infl.out
(for s in "clean" "clean inside" "beyond"; do python3 w2_target.py "$s"; done; python3 w2_target.py clean 0) > out/target.out
python3 w2_exact.py "clean inside" "$R" "ln R/Rd" "[ln orbital time x H0] x [$T]" > out/exact_in.out
python3 w2_exact.py "clean" "$R" "[sheet's own pull / total] x [ln orbital time x H0]" "gas share of pull" > out/exact_clean.out
python3 w2_exact.py "beyond" "$T" "gas mass offset" "ln enclosed-mass pull / gN" > out/exact_bey.out
python3 w2_dip.py > out/dip.out; python3 w2_nested.py > out/nested.out
if [ "$1" = all ]; then python3 w2_who.py "clean inside" "$R" > out/who_in.out; python3 w2_who.py beyond "gas share of pull" > out/who_bey.out; python3 w2_who.py clean "$R" > out/who_clean.out; python3 w2_more.py > out/more.out; python3 w2_eq.py contact > out/eq_contact.out; python3 w2_eq.py switch > out/eq_switch.out; fi
echo done > out/DONE
