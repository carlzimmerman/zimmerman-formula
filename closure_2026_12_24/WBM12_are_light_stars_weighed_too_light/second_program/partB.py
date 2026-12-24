"""part B: slope of ln(speed / circular speed) on ln mass in five lists, before and after the measured masses"""
from s1_lib import *
import partA
STEP_LO, STEP_HI = np.array([.6, 3, 4, 5, 6, 7, 8]), np.array([3, 4, 5, 6, 7, 8, 9.]); MID = (STEP_LO + STEP_HI) / 2
MU = np.array([-.098, -.143, -.118, -.077, -.098, -.001, .090]); SMU = np.array([.062, .039, .021, .019, .027, .026, .024])


def r_of(MG, mu=MU): return np.interp(MG, MID, mu)


def corrected(p, C, mu=MU, b=0.):
    q = dict(p); m = [p["M" + n] * np.exp(r_of(p["MG" + n], mu) + b * np.nan_to_num(C.excess(p["MG" + n], p["c" + n]))) for n in "12"]; return derive(q, *m)


def rows(Q, names, strong=None):
    """y and X for one of the five lists; strong: masks fixed beforehand or None (own pull)"""
    T = []
    for j, l in enumerate(names):
        p = Q[l]; k = (p["strong"] if strong is None else strong[l]) & (p["v"] > 0); T.append(np.stack([np.log(p["v"] / p["vc"]), np.log(p["M"]), p["ratio"], np.log(p["d"] / 100), np.log(p["sep"] / 1e3)] + [np.full(len(k), float(i == j)) for i in range(len(names))], 1)[k])
    T = np.concatenate(T); T[:, 1] -= T[:, 1].mean(); return T


def slope(T, est="middle"): return (middle_reg if est == "middle" else shape_reg)(T[:, 0], T[:, 1:])[0]


def five(Q, est="middle", strong=None): return np.array([slope(rows(Q, n, strong), est) for n in FIVE.values()])


def errors(Q, est="middle", strong=None, B=60, seed=3):
    e = []
    for n in FIVE.values(): T = rows(Q, n, strong); e.append(np.std(boot(lambda i: slope(T[i], est), len(T), B, seed)))
    return np.array(e)
