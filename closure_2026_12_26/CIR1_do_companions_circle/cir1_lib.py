"""CIR1 library: rules, pairs, shares and their errors. Used for the real and for the simulated skies alike.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); X = os.path.join(REPO, "_external_data"); S = os.path.join(X, "cir1"); C = 299792.458
xyz = lambda ra, de: np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], 1)
_z = np.linspace(0, .25, 2501); _c = np.r_[0, np.cumsum(.5 * (1 / np.sqrt(.3089 * (1 + _z[1:]) ** 3 + .6911) + 1 / np.sqrt(.3089 * (1 + _z[:-1]) ** 3 + .6911)) * np.diff(_z))] * C / 67.74
DA = lambda z: np.interp(z, _z, _c) / (1 + z)      # Mpc, angular diameter distance, H0 67.74, matter 0.3089, flat
# ------------------------------------------------------------- claim A (2014): lone galaxies, small companions, all pairs
vmax = lambda R: 300 * np.exp(-(R / 300) ** .8)
CUT = dict(claim=dict(m=(10.0, 11.6), z=(.002, .05), R=(20., 150.), V=vmax, lo=35.4, iso=500., isov=1500., gap=.4), wide=dict(m=(10.0, 11.6), z=(.002, .08), R=(20., 300.), V=lambda R: 400 + 0 * R, lo=35.4, iso=500., isov=1500., gap=.4))
def lone(mh, l, R, dv, m, c): return not ((m[l] > mh) & (R < c["iso"]) & (np.abs(dv) < c["isov"])).any()
def comps(mh, l, R, dv, m, c): return ~(m[l] > mh - c["gap"]) & (R >= c["R"][0]) & (R < c["R"][1]) & (np.abs(dv) > c["lo"]) & (np.abs(dv) < c["V"](R))
def pairs(x, dv):
    """all pairs of companions of one host: angle away from straight opposite (0 to 180 degrees) and +1 (same way) or -1 (against)"""
    n = len(dv); a, b = np.triu_indices(n, 1); R = np.hypot(*x.T); cs = (x[a] * x[b]).sum(1) / (R[a] * R[b]); return 180 - np.degrees(np.arccos(np.clip(cs, -1, 1))), np.sign(dv[a] * dv[b]), a, b
# ------------------------------------------------------------- claim B (2024): rich systems, the two heaviest companions
RB = dict(m=(11., 11.5), sat=10.08, R=(100., 1000.), lo=35.4, hi=1000., gap=.4, iso1=500., iso2=1000., isov=1000., all=False)
VB = {"main": {}, "masses 0.1 lower": dict(m=(10.9, 11.4), sat=9.98), "masses 0.1 higher": dict(m=(11.1, 11.6), sat=10.18), "alone in 2 Mpc and 2000 km/s": dict(iso2=2000., isov=2000.), "no gap asked": dict(gap=0.), "gap 0.6": dict(gap=.6), "both within 642 kpc": dict(R=(100., 642.)), "faster than 60 km/s": dict(lo=60.), "slower than 700 km/s": dict(hi=700.), "all companions, all pairs": dict(all=True)}
def pick_b(mh, m, x, R, dv, c):
    """rows (first, second, angle away from opposite) for one host, or None"""
    v = np.abs(dv)
    if ((m > mh) & (R < c["iso2"]) & (v < c["isov"])).any() or ((R < c["iso1"]) & (v < c["isov"]) & (m > mh - c["gap"])).any(): return None
    k = np.where((m > c["sat"]) & (R > c["R"][0]) & (R < c["R"][1]) & (v > c["lo"]) & (v < c["hi"]))[0]
    if len(k) < 2: return None
    k = k[np.argsort(-m[k], kind="stable")]; k = k if c["all"] else k[:2]; a, b = np.triu_indices(len(k), 1); a, b = k[a], k[b]; return np.stack([a, b, 180 - np.degrees(np.arccos(np.clip((x[a] * x[b]).sum(1) / (R[a] * R[b]), -1, 1)))], 1)
# ------------------------------------------------------------- shares and errors
def share(host, patch, hit, k, nb=500, seed=1, w=None, minus=None):
    """share of pairs k with hit = True; with `minus`, that share less the share in pairs `minus`. Error: the larger of drawing hosts again and drawing sky patches again"""
    w = np.ones(len(hit)) if w is None else w; r = np.random.default_rng(seed); f = lambda a, b: a / np.where(b > 0, b, np.nan); one = lambda q: f((w * hit)[q].sum(), w[q].sum()); v = one(k) - (one(minus) if minus is not None else 0); e = []
    if k.sum() < 3: return np.nan, np.nan, int(k.sum())
    for g in (host, patch):
        if g is None: continue
        u, i = np.unique(g, return_inverse=True); W = r.multinomial(len(u), np.full(len(u), 1 / len(u)), size=nb); s = 0
        for q, sg in ((k, 1), (minus, -1)):
            if q is not None: s = s + sg * f(W @ np.bincount(i[q], (w * hit)[q], len(u)), W @ np.bincount(i[q], w[q], len(u)))
        e.append(np.nanstd(s))
    return v, max(max(e), 0 if minus is not None or k.sum() > 60 else .5 / np.sqrt(k.sum())), int(k.sum())
END = "CIR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
