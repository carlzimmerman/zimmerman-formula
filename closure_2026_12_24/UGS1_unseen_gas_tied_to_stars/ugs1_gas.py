"""UGS1: the unseen ordinary gas in step with the stars: amounts (FROZEN_CRITERIA.md) and shapes.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, numpy as np
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
G = 4.30091e-6; A0 = dict(canonical=2888.307771, alt=3490.54384)
MOLX = (9.406, 9.643, 9.854, 10.07, 10.25, 10.46, 10.68, 10.82, 11.10, 11.31); MOLY = (-.93, -.89, -.96, -.89, -1.05, -.99, -1.10, -1.26, -1.41, -1.68)   # xCOLD GASS table 5, main sequence, stacked, helium in
mol = lambda ms: 10 ** np.interp(ms, MOLX, MOLY)
_g = np.geomspace(.02, 3000, 3000); _c = {}
def beta(r, b=.43, rc=6., edge=250.):
    """share of the gas inside r for a beta model cut at edge"""
    k = (b, rc, edge)
    if k not in _c: d = _g ** 3 * (1 + (_g / rc) ** 2) ** (-1.5 * b); m = np.cumsum(d); _c[k] = m / np.interp(np.log(edge), np.log(_g), m)
    return np.minimum(np.interp(np.log(r), np.log(_g), _c[k]), 1)
line = lambda r, edge=160.: np.minimum(np.asarray(r) / edge, 1)
def SET(name="BEST", rc=6., nocool=False, bymass=False):
    q, h, c = dict(LOW=(.5, .3, .25), BEST=(1, 1., 2.3), HIGH=(2, 2., 3.4), NONE=(0, 0, 0))[name]; return dict(q=q, h=h, c=0 if nocool else c, rc=rc, bymass=bymass)
FBAR = .6
def halo(ms, mg, r, s):
    """unseen halo gas inside r, solar masses; ms, mg logs, broadcast against r. s: a SET, or a function (star mass, r) for planted or searched-for gas"""
    S = 10 ** ms
    if callable(s): return s(S, r)
    return S * s["h"] * beta(r, rc=s["rc"]) + (FBAR * (S + 10 ** mg) if s["bymass"] else S) * s["c"] * line(r)
molec = lambda ms, s: 0. if callable(s) else s["q"] * mol(ms)
VAR = dict(BEST=SET(), LOW=SET("LOW"), HIGH=SET("HIGH"), **{"no cool gas": SET(nocool=True), "cool gas by ordinary mass": SET(bymass=True), "hot core 1 kpc": SET(rc=1.), "hot core 30 kpc": SET(rc=30.)})
SHAPES = [("beta %.2f core %g edge %g" % (b, rc, e), (lambda b, rc, e: lambda r: beta(r, b, rc, e))(b, rc, e)) for b, rc, e in ((.43, 6, 250), (.4, 1, 250), (.5, 6, 250), (.6, 1, 250), (.6, 6, 250), (.6, 20, 250), (.6, 50, 250), (.43, 6, 100), (.43, 6, 300), (.6, 6, 100))] + [("mass as r, edge 160", line), ("mass as r, edge 300", lambda r: line(r, 300.))]
END = "UGS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
