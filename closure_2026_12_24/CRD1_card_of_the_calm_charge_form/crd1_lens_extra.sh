#!/bin/bash
# the two mixed shifts of FTC1's grid check (its DEPARTURES.md, D2), for the voting lens set; then the three full cards
cd "$(dirname "$0")"; L=../../_external_data/crd1/logs
for f in canonical alt; do for s in 0.3:0.1 0.1:0.3; do echo "$f 20 mean $s"; done; done | xargs -P 4 -L 1 python3 -B -W ignore crd1_lens.py > $L/lens_extra.log 2>&1
for a in calm eps0 round; do python3 -B -W ignore crd1_card.py $a > $L/card_$a.log 2>&1 & done; wait; echo done >> $L/lens_extra.log
