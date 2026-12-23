#!/bin/sh
# part 1 as it stood before ADDENDUM_A1.md was opened, then part 2
{
cat cache/part1_frozen.out
echo; echo "PART 2. Written after ADDENDUM_A1.md was read: sample D, the joint words, and the attack that followed."
echo; echo "== sample D"; cat cache/s12.txt cache/s6_D_*.txt; for f in cache/s9_*_D.txt cache/s9_no103_*.txt; do cat $f; done
echo; echo "== joint words"; cat cache/s14_wordsD.txt
echo; echo "== companions per lone host, and halos reweighted"; cat cache/s13_n0.txt cache/s13_n1.txt
echo; echo "== what the halos' misfit is made of"; cat cache/s16_yardstick.txt
echo; echo "== do the samples agree; how often each word; how many reds are lone"; grep -v "^simulated line n" cache/s15_more.txt
echo; echo "== redshift"; cat cache/s17_redshift.txt
echo; echo "== noisy star masses in the law's own line"; cat cache/s18_noiselaw.txt
} > second.out
