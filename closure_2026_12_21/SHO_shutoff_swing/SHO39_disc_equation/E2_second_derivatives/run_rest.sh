cd "$(dirname "$0")"
nice -n 10 python3 e2_basis.py 0 1 smooth > basis_smooth.log 2>&1
nice -n 10 python3 e2_score.py smooth > e2_score_smooth.out 2>&1
nice -n 10 python3 e2_extra.py > e2_extra.out 2>&1
nice -n 10 python3 e2_score.py rest > e2_score.out 2>&1
nice -n 10 python3 e2_lp.py smooth > e2_lp_smooth.out 2>&1
nice -n 10 python3 e2_lp.py clouds > e2_lp_clouds.out 2>&1
