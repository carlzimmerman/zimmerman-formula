cd "$(dirname "$0")"
while pgrep -f "e2_lp.py clouds" >/dev/null; do sleep 3; done
nice -n 10 python3 e2_lp.py smooth > e2_lp_smooth2.out 2>&1
nice -n 10 python3 e2_basis.py 0 1 rough lp > basis_lp.log 2>&1
nice -n 10 python3 e2_basis.py 0 1 smooth lp >> basis_lp.log 2>&1
nice -n 10 python3 e2_score.py rough lp > e2_score_lp.out 2>&1
nice -n 10 python3 e2_score.py smooth lp > e2_score_lp_smooth.out 2>&1
