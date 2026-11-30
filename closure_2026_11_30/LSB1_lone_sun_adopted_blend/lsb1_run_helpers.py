"""LSB1 helper: the continuation path of lsb1_run.py (theta 0 -> target), for lsb1_compare.py. Adopts nothing."""
from lsb1_core import Stiff

THETAS = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0]


def continuation_solve(S, theta):
    Y = None
    for th in [t for t in THETAS if t <= theta] or [0.0]:
        Y = S.solve(Stiff(S.Zb, th), Y=Y)
    return Y
