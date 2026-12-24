"""part A: the two slopes"""
from s1_lib import *


def _excess_sys(self, d, cut=CUT): return np.clip(d["c"] - self.together(d["MG1"], d["MG2"]), -cut, cut)
Colours.excess_sys = _excess_sys


def pick(d, lo1=4.5, lo2=4.5, hi=8.5, extra=None):
    q = (d["MG1"] > lo1) & (d["MG1"] < hi) & (d["MG2"] > lo2) & (d["MG2"] < hi) & np.isfinite(d["c"])
    if lo1 != lo2: q = (np.minimum(d["MG1"], d["MG2"]) > lo1) & (np.maximum(d["MG1"], d["MG2"]) > lo2) & (np.maximum(d["MG1"], d["MG2"]) < hi) & np.isfinite(d["c"])
    if extra is not None: q &= extra(d)
    return {k: v[q] for k, v in d.items()}


def orbit_xy(d, C):
    lnr = np.log((d["m1"] + d["m2"]) / (d["F1"] + d["F2"])); sig = (d["m1"] * d["sl1"] + d["m2"] * d["sl2"]) / (d["m1"] + d["m2"]); return C.excess_sys(d), d["MGs"], lnr, sig


def b_orbit(d, C): return orbit_fit(*orbit_xy(d, C))


def table(P, C, lo=4.5, hi=8.5, extra=None, lists=LISTS):
    """strong pairs, both stars in the range: response 2 ln(speed / circular speed), excess of the pair (weighted by mass), brightness, error over orbital speed, list"""
    T = []
    for j, l in enumerate(LISTS):
        if l not in lists: continue
        p = P[l]; q = p["strong"] & np.isfinite(p["c1"] + p["c2"]) & (p["v"] > 0)
        for n in "12": q = q & (p["MG" + n] > lo) & (p["MG" + n] < hi)
        if extra is not None: q = q & extra(p)
        w1 = p["M1"] / p["M"]; e = w1 * C.excess(p["MG1"], p["c1"]) + (1 - w1) * C.excess(p["MG2"], p["c2"]); m = w1 * p["MG1"] + (1 - w1) * p["MG2"]; T.append(np.stack([2 * np.log(p["v"] / p["vc"]), e, m - 6.5, p["ratio"], np.full(len(e), j)], 1)[q])
    return np.concatenate(T)


def b_pairs(T, est="middle", full=False):
    js = np.unique(T[:, 4]); X = np.concatenate([T[:, 1:4], (T[:, 4:5] == js[None]).astype(float)], 1); b = (middle_reg if est == "middle" else shape_reg)(T[:, 0], X); return b if full else b[0]
