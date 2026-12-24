# HOP3: the vote, then the rows. sh hop3_rows.sh PROCS
cd "$(dirname "$0")"; P=${1:-6}; S=1,2,4,5,7,8,10,11
python3 hop3_gal.py vote $P 1e10,1e11,3e11,1e9 $S both loose=0 share=.5 tm=7
python3 hop3_gal.py quarter $P 1e10,1e11 $S both loose=0 share=.25 tm=7
python3 hop3_gal.py mixed $P 1e10,1e11 $S both loose=0 share=.5 tm=0
python3 hop3_gal.py late $P 1e10,1e11 $S both loose=0 share=.5 tm=10
python3 hop3_gal.py seed2 $P 1e10,1e11 $S both loose=0 share=.5 tm=7 seed=2
python3 hop3_gal.py rub $P 1e10,1e11 $S both loose=0 share=.5 tm=7 rest=0
