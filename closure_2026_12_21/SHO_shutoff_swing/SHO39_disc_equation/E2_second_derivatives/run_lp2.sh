cd "$(dirname "$0")"
while pgrep -f "e2_basis.py 0 1" >/dev/null; do sleep 3; done
nice -n 10 python3 e2_vert.py > e2_vert.out 2>&1
nice -n 10 python3 e2_score.py rough lp > e2_score_lp.out 2>&1
nice -n 10 python3 e2_score.py smooth lp > e2_score_lp_smooth.out 2>&1
