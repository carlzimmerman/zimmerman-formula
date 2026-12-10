#!/usr/bin/env python3
"""XKP1 step 5, G13a carried: RTG13's rtg13_carry.py text, unchanged in its statistic, run on the TIE cells (X = 16/3) that
xkp1_g13a.py wrote (carry_tie/cache_jobs/, named as RTG13 names its BASE / GASP / GASM jobs). Only HERE and REPO are pinned
so the inputs and outputs are this folder's. Its twins compare with ZN4's +4.41 at X = 5.2715, so under the tie the
reproduction twin is expected to fail (it is a check of the native share, not of the tie). Adopts nothing."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
RT = os.path.join(REPO, "closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.py"); T = open(RT).read()
A = 'HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))'
assert T.count(A) == 1
T = T.replace(A, f'HERE = {os.path.join(HERE, "carry_tie")!r}; REPO = {REPO!r}')
exec(compile(T, RT, "exec"), {"__file__": os.path.join(HERE, "carry_tie", "rtg13_carry.py"), "__name__": "__main__"})
