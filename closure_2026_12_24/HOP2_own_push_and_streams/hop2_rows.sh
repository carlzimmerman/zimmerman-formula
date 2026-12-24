# HOP2: the vote, then the rows. sh hop2_rows.sh PROCS
cd "$(dirname "$0")"; P=${1:-4}; S=1,2,4,5,7,8,10,11
python3 hop2_gal.py vote $P 1e10,1e11,3e11,1e9 $S both loose=.5
python3 hop2_gal.py all $P 1e11,3e11 $S both loose=1 strict=0
python3 hop2_gal.py third $P 1e11,3e11 $S both loose=.5 rest=.3333333
python3 hop2_gal.py twelfth $P 1e11,3e11 $S both loose=.5 rest=.0833333
python3 hop2_gal.py quarter $P 1e11,3e11 $S both loose=.25
python3 hop2_gal.py seed2 $P 1e11,3e11 $S both loose=.5 seed=2
python3 hop2_gal.py none $P 1e11,3e11 $S both loose=0
