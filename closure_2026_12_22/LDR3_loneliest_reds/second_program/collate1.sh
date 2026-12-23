#!/bin/sh
# part 1 of second.out: B, C, A, final before ADDENDUM_A1.md or any other LDR3 number was opened
{
echo "PART 1. B, C, A. Written before ADDENDUM_A1.md or any other number of LDR3 was opened. Information only; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."
date
echo; echo "== catalogues, scales, red call"; cat cache/s1.txt
echo; echo "== depth"; head -4 cache/s2.txt
echo; echo "== counts"; cat cache/s3_counts.txt
echo; echo "== held mass"; cat cache/s4.txt
echo; echo "== close pairs, profile, chance floor"; cat cache/s5.txt; cat cache/prof.txt
echo; echo "== law and Jeans step, known answers"; cat cache/t_core.txt
echo; echo "== invented speeds on real places (before real speeds)"; cat cache/s6_*.txt
echo; echo "== simulated samples"; cat cache/s7_dens.txt; for v in n0 n1 n2 true vp0 vp2 mixcol area3000 area3833 iso7; do cat cache/s7_$v.txt cache/s8_$v.txt; done
echo; echo "== real speeds, main row"; cat cache/s9_main_BCA.txt
echo; echo "== words, main and rows"; cat cache/words_all.txt
echo; echo "== real lines of all rows"; for f in cache/s9_*.txt; do case $f in *main_BCA*) ;; *) cat $f;; esac; done
echo; echo "== noisy star masses"; cat cache/s11_*.txt
} > second.out
