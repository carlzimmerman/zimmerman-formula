# HOP3 addendum B: vote (1e10 and 1e11 first, DEPARTURES D9), control, sabotage, rows. sh hop3_addendum_b.sh PROCS
cd "$(dirname "$0")"; P=${1:-6}; S=1,2,4,5,7,8,10,11
python3 hop3_gal.py own $P 1e10,1e11 $S both loose=0 share=.5 tm=7 kick=1 own=1
python3 hop3_gal.py own1 $P 1e10,1e11 $S both loose=0 share=0 tm=7 kick=1 own=1
python3 hop3_gal.py ownnj $P 1e10 1,7 canonical loose=0 share=.5 tm=7 kick=1 own=1 nojoin=1 n=1500
python3 hop3_gal.py own2 $P 1e10,1e11 $S both loose=0 share=.5 tm=7 kick=1 own=2
python3 hop3_gal.py ownq $P 1e10,1e11 $S both loose=0 share=.25 tm=7 kick=1 own=1
python3 hop3_gal.py own0 $P 1e10,1e11 $S both loose=0 share=.5 tm=7 kick=0 own=1
