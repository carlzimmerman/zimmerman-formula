#!/bin/bash
# LBL3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
# the known answers that need no run through time; bash known.sh > ../../_external_data/lbl3/known.txt
cd "$(dirname "$0")"; D=../../_external_data/lbl3; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1; date
for g in 1e11 3e10; do A="ic=$D/ic_${g}_10000_1.bin cl=$D/cluster.tab"
echo "== $g: halo at rest"; nice -n 10 $D/lbl3 $A test=dump dump=$D/k.dump > /dev/null; python3 -B halo_at_rest.py $D/k.dump $g | tail -n 2
echo "== $g: cold charge moved by (137, -61, 23) kpc, stars left behind"; nice -n 10 $D/lbl3 $A shx=137 shy=-61 shz=23 test=dump dump=$D/k.dump > /dev/null; python3 -B halo_at_rest.py $D/k.dump $g 137 -61 23 | tail -n 2
echo "== $g: push against the slope of the energy, alone and in the cluster"; nice -n 10 $D/lbl3 $A test=slope | tail -n 1; for o in round500 o1000_150; do nice -n 10 $D/lbl3 $A orb=$o test=slope | tail -n 1; done
echo "== $g: way down: lone halo, then with a lump of 20, 3 and 0.5 per cent 300 kpc off"; for f in 1 .2 .03 .005; do nice -n 10 $D/lbl3 $A tend=$f test=way | tail -n 1; done
echo "== $g: a point on the orbits"; for o in round500 o1000_150; do nice -n 10 $D/lbl3 $A orb=$o test=orbit | tail -n 1; done; done
echo "== meetings against a second writing of the rules"; python3 -B checks_meetings.py | tail -n 12
echo "== rates"; nice -n 10 $D/lbl3 ic=$D/ic_1e11_10000_1.bin cl=$D/cluster.tab orb=round500 test=rate | tail -n 2; date
