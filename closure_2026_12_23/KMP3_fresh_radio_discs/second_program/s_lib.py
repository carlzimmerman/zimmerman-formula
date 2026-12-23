"""Second program, shared parts. Written from PAGE.md alone. Information only; adopts nothing.
Open choices taken (plainest, fixed before any real number):
 - star mass spread: 7-point Gauss-Hermite average of log V; S is taken from the averaged log V.
 - the robust fit has no weight other than the 1/|miss| one; spreads are recomputed at each of 40 rounds.
 - a mass step with under 20 discs borrows the spread of the next step towards the middle.
 - moving each mass for the uneven numbers of discs is LEFT OUT.
 - sub-samples (LONE, snr, D ...) keep the u of the full clean-up; all terms and group levels are free again in the slope fit.
 - rows that change speeds, masses or terms redo the clean-up.
 - group side of dec 32.375 is used only in a set with at least 30 discs on both sides.
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k, "2")
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NUM = json.load(open(HERE / "numbers.json"))
SETS = ["one", "edge", "cf4"]
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}
G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
GX, GW = np.polynomial.hermite_e.hermegauss(7); GW = GW / GW.sum()

def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)], -1)

def apex():
    l, b = np.radians([264.02, 48.25]); ragp, dgp, lcp = np.radians([192.85948, 27.12825, 122.93192])
    sd = np.sin(dgp)*np.sin(b) + np.cos(dgp)*np.cos(b)*np.cos(lcp-l)
    ra = ragp + np.arctan2(np.cos(b)*np.sin(lcp-l), np.cos(dgp)*np.sin(b)-np.sin(dgp)*np.cos(b)*np.cos(lcp-l))
    return unit(np.degrees(ra), np.degrees(np.arcsin(sd)))

def cmb(ra, dec, cz): return cz + 369.8 * unit(ra, dec) @ apex()

def discs(): return pd.read_csv(ROOT / "_external_data/kmp3/fresh.csv")

def big(cut=True):
    t = pd.read_csv(ROOT / "real_research/data/2mrs_catalog.csv").dropna()
    t.columns = ["ra", "dec", "K", "cz"]
    t["D"] = cmb(t.ra.values, t.dec.values, t.cz.values) / 70
    if not cut: return t.reset_index(drop=True)
    t = t[(t.D > 5) & (t.D < 140)].copy()
    t["MK"] = t.K - 5*np.log10(t.D) - 25
    t = t[t.MK < -24].reset_index(drop=True)
    t["lm"] = -0.4*(t.MK - 3.28) - 0.2
    return t

def crowd(d, t, D, R=8.0):
    """count within R of place + distance D, own entry out"""
    u = unit(d.ra.values, d.dec.values); ut = unit(t.ra.values, t.dec.values); P = ut * t.D.values[:, None]
    L = cKDTree(P).query_ball_point(u * np.asarray(D)[:, None], R)
    cosa = np.cos(np.radians(1/60)); cz = d.cz.values; tc = t.cz.values
    return np.array([len(j) - np.sum((ut[j] @ u[i] > cosa) & (np.abs(tc[j]-cz[i]) < 300)) if j else 0 for i, j in enumerate(L)], float)

def lone(d, t):
    u = unit(d.ra.values, d.dec.values); ut = unit(t.ra.values, t.dec.values); D = d.D.values
    L = cKDTree(ut).query_ball_point(u, 2*np.sin(1/D/2)); out = np.ones(len(d), bool)
    for i, j in enumerate(L):
        j = np.array(j, int)
        if not len(j): continue
        dv = np.abs(t.cz.values[j]-d.cz.values[i]); own = (ut[j] @ u[i] > np.cos(np.radians(1/60))) & (dv < 300)
        out[i] = not np.any(~own & (dv < 1000) & (t.lm.values[j] > d.lms.values[i]))
    return out

def crowdedness(N, D, st, ok=None):
    y = np.full(len(N), np.nan); ok = np.ones(len(N), bool) if ok is None else ok
    for s in SETS:
        i = (st == s) & ok; m = np.maximum(np.polyval(np.polyfit(D[i], N[i], 2), D[i]), 0.1)
        y[i] = np.log10(1 + N[i]/m)
    return y

def logV(lms, lmhi, a0):
    r = 1.10 * 10**(0.506*lmhi - 3.293)/2 * KPC; Mg = 1.33*10**lmhi
    Ms = 10**(lms[:, None] + 0.12*GX)
    b = G*MSUN*(1.12*Ms + 1.28*Mg[:, None])/r[:, None]
    return (0.5*np.log10((b + np.sqrt(b*b + 4*a0*r[:, None]*b))/2) @ GW) - 3

def physics(d, a0, W=None, lms=None, lmhi=None):
    lms = d.lms.values if lms is None else lms; lmhi = d.lmhi.values if lmhi is None else lmhi
    W = np.fmax(d.W20.values, d.W50.values) if W is None else W
    lg = lmhi + np.log10(1.33); mb = np.log10(10**lms + 10**lg)
    x = lg - lms - np.polyval(NUM["usual_gas_share"], np.clip(mb, 8.5, 11.5))
    p = NUM["width_fashi"]
    lv = np.log10(150) + p["p0"] + p["p1"]*np.log10(W/(2*np.sin(np.radians(d.inc.values)))/150) + NUM["lean"]*x
    S = (logV(lms, lmhi, a0*10**.1) - logV(lms, lmhi, a0*10**-.1))/0.2
    return dict(e=lv - logV(lms, lmhi, a0), S=S, mb=mb, x=x)

def step(mb): return np.clip(((mb - 9)/0.25).astype(int), 0, 9)

def terms(mb, x, inc, D, dec, extra=()):
    k = step(mb); c = []
    for j in range(10):
        i = k == j
        if i.sum() == 0: continue
        c.append(i*1.0)
        if i.sum() >= 60: c.append(i*(mb - (9.125 + .25*j)))
    lD = np.log10(D/70); ti = (inc - inc.mean())/10
    c += [x, x*x, ti, ti**2, lD, lD**2, lD**3]
    side = dec > 32.375; two = min(side.sum(), (~side).sum()) >= 30
    if two: c.append(side*1.0)
    return np.column_stack(c + list(extra)), side & two

def solve(X, y, w=None):
    n = np.sqrt((X*X).mean(0)); n[n == 0] = 1; Z = X/n; Zw = Z if w is None else Z*w[:, None]
    return np.linalg.pinv(Zw.T @ Z, rcond=1e-11, hermitian=True) @ (Zw.T @ y) / n

def spreads(r, k):
    s = np.full(10, np.nan)
    for j in range(10):
        q = r[k == j]
        if len(q) >= 20: s[j] = 1.4826*np.median(np.abs(q - np.median(q)))
    for j in list(range(4, -1, -1)) + list(range(5, 10)):
        if np.isnan(s[j]): s[j] = s[j+1] if j < 5 else s[j-1]
    return s[k]

def clean(e, T, k):
    w = np.ones(len(e))
    for _ in range(40):
        fit = T @ solve(T, e, w); r = e - fit; s = spreads(r, k)
        w = 1/np.maximum(np.abs(r)/(1.5*s), 1)
    return fit, s

def groups(D, side):
    g = np.searchsorted(np.quantile(D, np.arange(.1, .95, .1)), D, side="right")
    return np.unique(g + 10*side, return_inverse=True)[1]

def demean(v, g):
    n = np.bincount(g)
    if v.ndim == 1: return v - (np.bincount(g, v)/n)[g]
    return np.column_stack([demean(c, g) for c in v.T])

class One:
    """one set on one footing, cleaned"""
    def __init__(s, e, S, mb, x, inc, D, dec, extra=()):
        s.S, s.k, s.D = S, step(mb), D
        s.T, side = terms(mb, x, inc, D, dec, extra); s.g = groups(D, side); s.reclean(e)
    def reclean(s, e):
        s.e = e; s.fit, s.sp = clean(e, s.T, s.k); s.z = (e - s.fit)/s.sp
        s.u = demean(np.clip(s.z, -3, 3), s.g); return s
    def design(s, y, i):
        """slope column with everything else projected out, among discs i"""
        g = np.unique(s.g[i], return_inverse=True)[1]; h = (s.S/s.sp)[i]
        N = demean(np.column_stack([h, s.T[i]/s.sp[i][:, None]]), g); c = demean(h*y[i], g)
        return c, N, g
    def slope(s, y, i=None, u=None):
        i = np.ones(len(s.e), bool) if i is None else i; u = s.u if u is None else u
        c, N, g = s.design(y, i); t = c - N @ solve(N, c)
        return float(t @ u[i]/(t @ t))

def cubes(ra, dec, D, L=40.0):
    P = np.floor(unit(ra, dec)*np.asarray(D)[:, None]/L).astype(int)
    return np.unique(P, axis=0, return_inverse=True)[1].ravel()

def full_slope(o, y, i, cube, draws):
    """q and its values when whole cubes are drawn again (every term free each time)"""
    c, N, g = o.design(y, i); h = (o.S/o.sp)[i]
    B = np.column_stack([h*y[i], h, o.T[i]/o.sp[i][:, None], np.eye(g.max()+1)[g]])
    B /= np.sqrt((B*B).mean(0)) + 1e-300; sc = np.sqrt(((h*y[i])**2).mean()); u = o.u[i]
    nc = draws.shape[1]; cu = cube[i]; p = B.shape[1]; A = np.zeros((nc, p, p)); b = np.zeros((nc, p))
    for j in np.unique(cu): m = cu == j; A[j] = B[m].T @ B[m]; b[j] = B[m].T @ u[m]
    AA = np.tensordot(draws, A, 1); bb = draws @ b
    q = (np.linalg.pinv(AA, rcond=1e-10, hermitian=True) @ bb[..., None])[:, 0, 0]/sc
    return o.slope(y, i), q

def shuffles(o, y, i, n, rng):
    c, N, g = o.design(y, i); t = c - N @ solve(N, c); t /= t @ t; u = o.u[i]
    order = np.argsort(g, kind="stable"); out = []
    for _ in range(n):
        a = np.lexsort((rng.random(len(g)), g)); v = np.empty_like(u); v[order] = u[a]; out.append(t @ v)
    return np.array(out)

def measure(O, Y, I, C, seed=1, nb=300, ns=200):
    """O sets, Y crowding, I masks, C cube ids: q, error per set and joined"""
    rng = np.random.default_rng(seed); nc = 1 + max(C[s].max() for s in O)
    draws = rng.multinomial(nc, np.ones(nc)/nc, nb).astype(float); r = {}; Q = []; H = []
    for s in O:
        q, b = full_slope(O[s], Y[s], I[s], C[s], draws); sh = shuffles(O[s], Y[s], I[s], ns, rng)
        eb = 0.7413*np.subtract(*np.percentile(b, [75, 25])) if b.std() > 3*np.subtract(*np.percentile(b, [75, 25])) else b.std()
        r[s] = dict(q=q, err=max(eb, sh.std()), cube=eb, shuf=sh.std(), n=int(I[s].sum())); Q.append(b); H.append(sh)
    w = np.array([1/r[s]["err"]**2 for s in O]); w /= w.sum()
    eb, es = (w @ np.array(Q)).std(), (w @ np.array(H)).std()
    r["joined"] = dict(q=float(w @ [r[s]["q"] for s in O]), err=max(eb, es), cube=eb, shuf=es, n=sum(r[s]["n"] for s in O))
    r["w"] = dict(zip(O, w)); return r

def size_terms(d, s):
    a = np.log10(d.d26.values*d.D.values); a = a - a.mean(); c = [a, a*a]
    if s != "cf4":
        b = np.clip(np.log10(d.W20.values/d.W50.values), 0, .6); b = b - b.mean(); c += [b, b*b]
    return c

def load():
    d = discs(); z = np.load(HERE / "s_counts.npz"); return d, z

def build(d, foot, extra=None, W=None, lms=None, lmhi=None, D=None):
    P = physics(d, A0[foot], W, lms, lmhi); O = {}
    D = d.D.values if D is None else D
    for s in SETS:
        i = np.where(d.set == s)[0]
        O[s] = One(P["e"][i], P["S"][i], P["mb"][i], P["x"][i], d.inc.values[i], D[i], d.dec.values[i],
                   extra(d.iloc[i], s) if extra else ())
    return O

def split(d, v): return {s: np.asarray(v)[(d.set == s).values] for s in SETS}
def show(n, r):
    f = lambda k: f"{r[k]['q']:+.3f} +- {r[k]['err']:.3f} ({r[k]['n']})" if k in r else "-"
    return f"{n:44s} " + " | ".join(f"{k} {f(k)}" for k in ["joined"]+SETS)
