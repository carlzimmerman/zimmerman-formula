while ps -axo command | grep -v grep | grep -q "^sh gq.sh"; do sleep 3; done
python3 galrun.py n3000 3 scaled 2 1e11 n=3000
python3 galrun.py n6000 3 scaled 2 1e11 n=6000
