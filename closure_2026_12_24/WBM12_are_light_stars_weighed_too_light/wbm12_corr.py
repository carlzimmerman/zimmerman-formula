"""WBM12: r = measured mass / our mass, star by star, as the rules say: BMS1's seven steps in MG, straight lines between their middles, flat beyond. No colour term (part A: b_orbit is not above 0 by 2 errors)."""
from wbm12_lib import *
EDGE = np.array([0.6, 3, 4, 5, 6, 7, 8, 9]); MID = (EDGE[1:] + EDGE[:-1]) / 2; STEP_ = np.array([-.098, -.143, -.118, -.077, -.098, -.001, .090]); ERR = np.array([.062, .039, .021, .019, .027, .026, .024])


def lnr(MG, steps=STEP_, on=False):
    r = np.interp(MG, MID, steps)
    if on:
        s = (steps[-1] - steps[-3]) / (MID[-1] - MID[-3]); r = np.where(MG > MID[-1], steps[-1] + s * (np.minimum(MG, 11.1) - MID[-1]), r)
    return r


def pair_lnr(p, kind="main", steps=STEP_, colour=0.):
    """ln of the factor on the mass of the pair. kinds: main; on (straight on beyond MG 8.5); speeds (what the pairs' own speeds ask for in part A); shape (level taken out: mean 0 over the strong pairs of this list). colour: slope on redness added"""
    if kind == "speeds":
        a = [1.84 * p["x" + n] + .010 * (p["MG" + n] - 6) for n in "12"]
    else:
        a = [lnr(p["MG" + n], steps, kind == "on") + colour * p["x" + n] for n in "12"]
    a = [np.where(np.isfinite(q), q, lnr(p["MG" + n], steps)) for q, n in zip(a, "12")]
    d = np.log((p["w1"] * np.exp(a[0]) + p["w2"] * np.exp(a[1])) / (p["w1"] + p["w2"]))
    return d - d[p["strong"]].mean() if kind == "shape" else d
