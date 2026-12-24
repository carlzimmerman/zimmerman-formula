# HOP1 part A: the rows of the frozen page and what is printed beside, after the vote. sh hop1_rows.sh PROCS
cd "$(dirname "$0")"; P=${1:-7}; S=1,2,4,5,7,8,10,11
python3 hop1_gal.py all $P 1e11,3e11 $S both loose=1 strict=0
python3 hop1_gal.py quarter $P 1e11,3e11 $S both loose=.25
python3 hop1_gal.py alone $P 1e11,3e11 $S both loose=.5 purse=1
python3 hop1_gal.py seed2 $P 1e11,3e11 $S both loose=.5 seed=2
python3 hop1_gal.py fine $P 1e11 $S both loose=.5 n=12000
python3 hop1_gal.py fine $P 3e11 $S both loose=.5 n=16000
python3 hop1_gal.py none $P 1e11,3e11 $S both loose=0
python3 hop1_gal.py x60 $P 1e11,3e11 12,13,14,15,16,17 both loose=.5
