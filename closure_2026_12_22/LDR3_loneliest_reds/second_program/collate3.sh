#!/bin/sh
# final look: what was on disk before E's speeds, then the lines, the words, the attack
{
echo "LDR3 second program, final look (sample E). Information only."
echo; echo "== PART 1. BEFORE E'S SPEEDS WERE GRADED (frozen file)"; cat cache/final_before_frozen.out
echo; echo "== PART 2. lines of E: main row and all rows"; cat cache/s9_main_E.txt; for f in cache/s9_*_E.txt; do [ $f = cache/s9_main_E.txt ] || cat $f; done
echo; echo "== rows made new for B, C, D: gas 0.45; near and far half of D; star masses raised with redshift"; cat cache/s9_gas45_BCD.txt cache/s9_zlow_D.txt cache/s9_zhigh_D.txt; for t in 1 2 1w 2w; do for n in BC D; do [ -f cache/s9_drift${t}_$n.txt ] && { echo "-- drift $t (1 DESI masses, 2 C's masses too, w: stars weighed again)"; cat cache/s9_drift${t}_$n.txt; }; done; done; cat cache/s19_E_dr1.txt cache/s19_D_dr1.txt
echo; echo "== PART 3. THE WORDS"; cat cache/s21_final.txt
echo; echo "== PART 4. THE ATTACK, after the word"; for f in cache/s25_why.txt cache/s26_odds.txt cache/s23_levels.txt cache/s22_sky.txt cache/s22_hosts.txt cache/s24_carriers_canonical.txt cache/s23_joint.txt cache/s23_trend.txt cache/s22_shreds.txt cache/s22_program.txt cache/s22_floor.txt; do echo "-- $f"; cat $f; done
} > second_final.out
