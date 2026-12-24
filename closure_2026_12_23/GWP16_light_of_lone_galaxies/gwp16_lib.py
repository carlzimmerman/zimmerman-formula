"""GWP16 library: the light of the final law's own halos, and WLS1's repaired reading of the sky (amendment A1). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); D23 = os.path.join(HERE, ".."); W = os.path.join(D23, "WLS1_where_light_stops"); sys.path.insert(0, W); sys.argv = ["wls1_a1.py", "sight"]
import wls1_grade as WG; from wls1_grade import *; A1 = os.path.join(W, "wls1_a1.py"); ns = {"__name__": "a1", "__file__": A1}; s_ = open(A1).read(); assert s_.count("L.Field = Field_;") == 1; exec(compile(s_.split("L.Field = Field_;")[0], "wls1_a1", "exec"), ns); HERE = os.path.dirname(os.path.abspath(__file__)); B16 = os.path.join(D23, "..", "_external_data", "gwp16")
XS, AS, MS = (5.41, 8., 12.5, 20., 30., 60.), (.5, 1.), (1e10, 1e11); RG = np.geomspace(1., 6000., 500)
RHOC = 2.7754e2 * .674 ** 2 * (.0224 / .674 ** 2) * 5.41      # mean cold density today, Msun/kpc^3
def proj(r, m, R):
    """mass of thin shells seen inside the projected radius R"""
    o = np.argsort(r); r, m = r[o], m[o]; return np.array([m[:i].sum() + (m[i:] * (1 - np.sqrt(1 - (x / r[i:]) ** 2))).sum() for x, i in zip(R, np.searchsorted(r, R))])
def light(r, m, M, mean=True, R=RG, d=.06):
    """excess surface density at R, Msun/pc^2: shells, less the mean density, and the galaxy as a point"""
    ro = r.max(); u = lambda x: 4 * np.pi / 3 * RHOC * mean * (ro ** 3 - np.maximum(ro ** 2 - x ** 2, 0) ** 1.5); f = lambda x: proj(r, m, x) - u(x); a, b = R * np.exp(-d), R * np.exp(d); return ((f(R) + M) / (np.pi * R ** 2) - (f(b) - f(a)) / (np.pi * (b ** 2 - a ** 2))) / 1e6
def runs(ft, opt=""):
    """{(M, X, a): R times light}"""
    return {(M, X, a): RG * light(z["r"], z["m"], M, opt != "nomean") for M in MS for X in XS for a in AS for z in [np.load("%s/%s_%g_%g_%g.npz" % (B16, ft, M, X, a))]}
def lens(tab, M, X, aa, only=None):
    """rings of lenses of ordinary mass M: lengths go as root M, so light at R is the run's at R / root(M / M0)"""
    w = np.clip(np.log10(M / MS[0]), 0, 1) if only is None else np.full(len(M), float(only)); o = 0
    for M0, q in ((MS[0], 1 - w), (MS[1], w)): x = RM[None] / np.sqrt(M / M0)[:, None]; y = np.mean([tab[M0, X, a] for a in aa], 0); o = o + q[:, None] * np.interp(np.log(x), np.log(RG), y) / x
    return np.maximum(ring(o), 1e-4)
Field = ns["Field_"]
