#!/usr/bin/env python3
"""LBL1 test D on paper: how long until one kind is left? python3 -B test_d.py
Part 1: two kinds in a lone galaxy, from the touch rate of RULES.md section 4. Part 2: many kinds, round shells, only the labels move, the charge stays at rest on the law.
Units kpc, km/s, Msun. Alt a0. Nothing here is a run of bodies; those are in _external_data/lbl1/runs (two50, two15)."""
import warnings
import numpy as np
warnings.filterwarnings("ignore", message=".*matmul.*")   # false alarms of this machine's numpy
D0, EPS, B, G, A0, GYR, KM = 0.0740741, 0.003, 0.0752, 4.30197e-6, 3490.54, 1.022712, 2.0889e-5
E1 = D0/(1-D0); CAP = 40.   # touches per billion years, a cap for the dense middle only (makes the middle slower than it is)
def Eh(x): b = 1+EPS-x; return 2*x/(b+np.sqrt(b*b+4*EPS*x))
def E(x): return np.where(x <= D0, 0, np.minimum((x-D0)/EPS, Eh(x)))
def bS1(x): t = np.clip(2*x/D0-1, 0, 1); return 12*B*t*(1-t)/D0
def Dof(g):
    lo, hi = np.zeros_like(g), 2*g/(1-EPS)+5
    for _ in range(80): m = .5*(lo+hi); s = m-m/(1+m)-EPS*m > g; hi = np.where(s, m, hi); lo = np.where(s, lo, m)
    return np.maximum(D0, lo/(1+lo))+EPS*lo
def halo(Ms, Re, n):
    a = Re/1.8153; r = np.geomspace(.3, 600, n); g = G*Ms*np.minimum((r/(r+a))**2/(60/61)**2, 1)/(r*r*A0); ok = g >= E1-(D0+EPS*E1); i = np.flatnonzero(ok)[-1]
    mc = np.maximum.accumulate(np.where(ok, Dof(g)*A0*r*r/G, 0)); mc[i+1:] = mc[i]; return r, mc, i
BOD = {"1e9": (1e9, 1.), "1e10": (1e10, 2.), "3e10": (3e10, 3.), "1e11": (1e11, 5.)}
print("PART 1. Touches of a bit at rest with its own charge, per billion years (RULES.md section 4), and the time in billion years until a share x of a second kind has come down to 0.05,\nif every touch of two kinds takes one bit over to the deeper one (best case) and if half of them do. dx/dt = -p nu x (1-x).")
print("  stars | edge kpc | " + " | ".join(f"{z:>24s}" for z in ("10 kpc", "50 kpc", "a quarter of the edge", "half the edge", "the edge")))
for k, (Ms, Re) in BOD.items():
    r, mc, i = halo(Ms, Re, 4000); rho = np.gradient(mc, r)/(4*np.pi*r*r); o = []
    for R in (10, 50, r[i]/4, r[i]/2, r[i]*.97):
        if R > r[i]: o.append(f"{'outside':>24s}"); continue
        nu = KM*np.interp(R, r, rho)*GYR; T = lambda x, p: (np.log(x/(1-x))-np.log(.05/.95))/(p*nu); o.append(f"{nu:6.1f}: 0.5 {T(.5,1):5.2f} {T(.5,.5):5.2f}")
    print(f"  {k:5s} | {r[i]:7.1f} | "+" | ".join(o))
def many(Ms, Re, n, N, mix, tie, rng, tmax=30., ns=60):
    """n kinds, N bits dealt at random; returns the time when the largest kind has 0.95 of the charge inside half the edge / inside the edge"""
    r, mc, i = halo(Ms, Re, 2000); R = np.geomspace(1., r[i], ns+1); M = np.interp(R, r, mc); dm = np.diff(M); dm[0] += M[0]; rm = np.sqrt(R[1:]*R[:-1]); dr = np.diff(R)
    nu = KM*dm/(4/3*np.pi*(R[1:]**3-R[:-1]**3))*GYR; nb = np.maximum(rng.poisson(N*dm/dm.sum()), 1); x = np.array([rng.multinomial(b, np.ones(n)/n)/b for b in nb]).T   # kinds, shells
    half = rm < r[i]/2; t = 0; T = [np.inf, np.inf]; wt = dm/dm.sum()
    if mix: x = np.tile((x@wt)[:, None], (1, ns))
    nu = np.minimum(nu, CAP)
    while t < tmax:
        Mi = np.cumsum(x*dm, 1); D = G*Mi/(rm**2*A0); out = lambda f: np.cumsum((f*dr)[:, ::-1], 1)[:, ::-1]
        # beyond the edge the kind's own pull falls as 1/r^2: its push and its wall go on until D0 and D0/2
        rr = r[i]*np.geomspace(1, 8, 60); Dx = (G*Mi[:, -1:]/A0)/rr**2; add = lambda f: (f(Dx)[:, :-1]*np.diff(rr)).sum(1)[:, None]
        H = np.round(A0*(out(E(D)-bS1(D))+add(E)-add(bS1))); P = A0*out(D)+G*Mi[:, -1:]/r[i]      # equal within 1 (km/s)^2 counts as equal
        key = H*1e8-P if tie else H; o = np.argsort(key, 0, kind="stable"); xs = np.take_along_axis(x, o, 0); c = np.cumsum(xs, 0); below, above = c-xs, c[-1]-c   # below: the share of kinds that are deeper
        if not tie:
            h = np.take_along_axis(H, o, 0); new = np.vstack([np.ones((1, ns), bool), h[1:] != h[:-1]]); idx = np.arange(n)[:, None]
            first = np.maximum.accumulate(np.where(new, idx, 0), 0); last = np.minimum.accumulate(np.where(np.vstack([new[1:], np.ones((1, ns), bool)]), idx, n)[::-1], 0)[::-1]
            below = np.take_along_axis(c-xs, first, 0); above = c[-1]-np.take_along_axis(c, last, 0)
        up = np.zeros_like(x); np.put_along_axis(up, o, above-below, 0); g = nu*up; h = .02 if t < 1 else .05
        x = x*np.exp(h*((g*wt).sum(1)[:, None] if mix else g)); x /= x.sum(0); t += h
        b = np.argmax(x@wt); s1, s2 = (x[b]*dm)[half].sum()/dm[half].sum(), x[b]@wt
        if s1 >= .95 and T[0] == np.inf: T[0] = t
        if s2 >= .95 and T[1] == np.inf: T[1] = t; break
        if not np.any(up): break
    return T, float(np.max(x@wt))
rng = np.random.default_rng(11)
print("\nPART 2. Many kinds at the start, 1e11 and 1e10 Msun of stars, every touch counts (p = 1). Time in billion years until one kind has 0.95 of the charge inside half the edge / inside the whole edge.\nENERGY ONLY: a bit goes over if the field energy falls. AND DEPTH: where neither kind has a field (equal heights), it goes over to the kind with the deeper own potential P.\nUNMIXED: every bit stays at its radius (worst). MIXED: bits run through all radii (best).")
print("  stars | kinds | bits |        energy only, unmixed |          energy only, mixed |           and depth, unmixed |             and depth, mixed")
for k in ("1e11", "1e10"):
    for n, N in ((2, 1e6), (3, 1e6), (5, 1e6), (10, 1e6), (30, 1e6), (100, 1e6), (300, 1e6), (300, 1e8)):
        o = []
        for tie in (0, 1):
            for mix in (0, 1): T, big = many(*BOD[k], n, int(N), mix, tie, rng); o.append(f"{T[0]:6.2f} /{T[1]:6.2f} (largest {big:.2f})")
        print(f"  {k:5s} | {n:5d} | {N:4.0e} | "+" | ".join(o), flush=True)
