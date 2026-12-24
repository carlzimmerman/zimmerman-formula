# HOP3 addendum A: vote and control, then its rows. sh hop3_addendum.sh PROCS
cd "$(dirname "$0")"; P=${1:-6}; S=1,2,4,5,7,8,10,11
python3 hop3_gal.py kick $P 1e10,1e11,3e11,1e9 $S both loose=0 share=.5 tm=7 kick=1
python3 hop3_gal.py kick1 $P 1e10,1e11 $S both loose=0 share=0 tm=7 kick=1
python3 hop3_gal.py kickhalf $P 1e10,1e11 $S both loose=0 share=.5 tm=7 kick=.5
python3 hop3_gal.py kick2 $P 1e10,1e11 $S both loose=0 share=.5 tm=7 kick=1 part=.58
