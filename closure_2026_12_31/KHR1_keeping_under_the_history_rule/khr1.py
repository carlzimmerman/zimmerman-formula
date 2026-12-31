#!/usr/bin/env python3
"""KHR1 part A: LTF1's second.py with the grid on ALL the mass (LTC1's switch) and the galaxies' cold charge laid by HKR1's history rule.
second.py is read, not written. Nothing else of the rules changes.
python3 -B khr1.py k0                                   known answer K0 (laid cold mass and edge against HKR1)
python3 -B khr1.py run SET GAL ORB N DRAW OUT.json [nomeet] [broken] [zf=2] [rules]
python3 -B khr1.py queue LANES GROUP...                 groups: known, alone, vote, rows, mutate, rowzf, rowrules
KHR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NT"): os.environ.setdefault(v, "1")
import sys, json, time, math, subprocess; sys.dont_write_bytecode = True
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); BOX = os.path.join(ROOT, "_external_data", "khr1")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_29", "LTF1_the_final_check"))
import second as T
SRC0 = T.SRC; os.makedirs(os.path.join(BOX, "so"), exist_ok=True); T.SO = os.path.join(BOX, "so")
RHO_M = 0.315 * 2.7754e11 * 0.674 ** 2 / 1e9; DELTA = 200.

def lay(gal, zf=1.0, r=None):
    """HKR1's body for LTF1's galaxies: law of RULES.md section 5 with no present-pull edge, cut where the mean density of all held falls to Delta rho_m (1+zf)^3"""
    Ms, Re = {"3e10": (3e10, 3.), "1e11": (1e11, 5.)}[gal]; a = Re / 1.8153; top = (60 / 61) ** 2
    r = np.geomspace(1e-3, 4e3, 6000) if r is None else r; ms = Ms * np.minimum((r / (r + a)) ** 2 / top, 1)
    g = T.G * ms / (r * r * T.A0); lo, hi = np.zeros_like(g), 2 * g / (1 - T.EPS) + 5
    for _ in range(80):
        m = .5 * (lo + hi); s = m - m / (1 + m) - T.EPS * m > g; hi = np.where(s, m, hi); lo = np.where(s, lo, m)
    D = np.maximum(T.D0, lo / (1 + lo)) + T.EPS * lo; mc = np.maximum.accumulate(D * T.A0 * r * r / T.G)
    rho = (ms + mc) / (4 / 3 * np.pi * r ** 3); j = int(np.flatnonzero(rho <= DELTA * RHO_M * (1 + zf) ** 3)[0])
    mc = np.where(np.arange(len(r)) < j, mc, mc[j]); return r, ms, mc, float(r[j]), Ms, Re, a, top

def galaxy_hkr(gal, N, rng, ns=8000, zf=1.0):
    """as second.galaxy (Eddington stars in the pull of stars and charge), with the cold charge laid by lay()"""
    r, ms, mc, redge, Ms, Re, a, top = lay(gal, zf); Mc = mc[-1]; SOFT = T.SOFT; cum = T.cum
    psi = cum(T.G * (ms + mc) * r / (r * r + SOFT ** 2) ** 1.5, r, True) + T.G * (ms[-1] + mc[-1]) / r[-1]
    rho = 1 / (r * (r + a) ** 3) * Ms * a / (2 * np.pi * top); dr = -rho * (1 / r + 3 / (r + a)); dp = -T.G * (ms + mc) * r / (r * r + SOFT ** 2) ** 1.5
    d1 = dr / dp; d2 = np.gradient(d1, psi); e = np.geomspace(psi[-1] * 1.01, psi[0] * .9999, 700); f = np.empty_like(e)
    th = (np.arange(400) + .5) * np.pi / 800; ps, dd = psi[::-1], d2[::-1]
    for i, x in enumerate(e): f[i] = np.sum(np.interp(x * np.sin(th) ** 2, ps, dd) * np.sin(th), dtype=float) * 2 * np.sqrt(x) * np.pi / 800
    f = np.maximum(f + d1[-1] / np.sqrt(e), 0)
    def iso(k): u = rng.normal(size=(k, 3)); return u / np.linalg.norm(u, axis=1)[:, None]
    s = np.sqrt((rng.permutation(ns) + rng.random(ns)) / ns * top); rst = a * s / (1 - s); pst = np.interp(rst, r, psi)
    u = np.linspace(0, 1, 301)[1:]; vst = np.empty(ns)
    for i in range(ns): vm = np.sqrt(2 * pst[i]); c = np.cumsum(u * u * np.interp(pst[i] * (1 - u * u), e, f, left=0)); vst[i] = vm * np.interp(rng.random() * c[-1], c, u)
    k = r <= redge; rc = np.interp((np.arange(N) + rng.random(N)) / N * Mc, mc[k], r[k])
    x = np.vstack([iso(ns) * rst[:, None], iso(N) * rc[:, None]]); v = np.vstack([iso(ns) * vst[:, None], np.zeros((N, 3))]); v[:ns] -= v[:ns].mean(0)
    return x, v, np.r_[np.full(ns, Ms / ns), np.full(N, Mc / N)], Re

class Sim(T.Sim):
    def mid(s): s.L.middle(s.n, T.P_(s.x), T.P_(s.v), T.P_(s.cen), T.P_(s.vc))

def run(S, gal, orb, N, draw, out, nomeet=False, broken=False, zf=1.0, rules=False):
    T.SRC = SRC0
    for a, b in (("middle(ns,x,v,cen,vc);accel", "middle(n,x,v,cen,vc);accel"), ("middle(ns,x,v,cen,vc);}\n", "middle(n,x,v,cen,vc);}\n")):
        assert T.SRC.count(a) == 1, a; T.SRC = T.SRC.replace(a, b)
    g0 = T.galaxy
    if not rules: T.galaxy = lambda gal_, N_, rng_, ns=8000: galaxy_hkr(gal_, N_, rng_, ns, zf)
    t0 = time.time(); s = Sim(S, gal, orb, N, draw, nomeet); T.galaxy = g0
    if broken: s.st[s.ns:] = 3; s.force()
    o = [s.read(0)]
    for i in range(1, round(float(os.environ.get("KHR1_TMAX", 5)) * 10) + 1):
        s.go(round(100 / s.tm)); o.append(s.read(i / 10))
        if i % 10 == 0: print(f"t {i/10:.0f} share G C X {o[-1]['share'][0]:.3f} {o[-1]['share'][1]:.3f} {o[-1]['share'][2]:.3f}", flush=True)
    with open(out + ".part", "w") as f: json.dump(dict(set=S, gal=gal, orb=orb, N=N, draw=draw, nomeet=nomeet, broken=broken, zf=zf, rules=rules, sec=time.time() - t0, U0=s.U0, F0=s.F0, out=o), f)
    os.replace(out + ".part", out)

G2, O = ("1e11", "3e10"), ("round500", "o1500_300", "o1000_150"); ND = dict(round500=4, o1500_300=6, o1000_150=4); NV = 160000
J = {"known": [(s, g, "alone", NV, 1, "") for s in "PJ" for g in G2] + [("P", g, o, NV, 1, "broken nomeet") for g in G2 for o in ("alone",) + O],
     "alone": [(s, g, "alone", NV, d, "") for d in range(2, 7) for s in "PJ" for g in G2],
     "vote": [(s, g, o, NV, d, "") for d in range(1, 7) for o in O if d <= ND[o] for g in G2 for s in "PJ"],
     "rows": [(s, g, o, 2 * NV, 1, "") for s in "PJ" for g, o in (("1e11", "o1000_150"), ("1e11", "alone"), ("3e10", "round500"), ("3e10", "alone"))],
     "mutate": [("P", g, o, NV, 1, "broken") for g in G2 for o in ("o1000_150", "round500", "alone")],
     "rowzf": [("P", g, o, NV, 1, "zf=2") for g in G2 for o in ("alone", "o1000_150")],
     "rowrules": [("P", g, o, NV, 1, "rules") for g in G2 for o in ("alone", "o1000_150")]}
def name(j): return "%s_%s_%s_%d_d%d%s" % (*j[:5], "".join("_" + q.replace("=", "") for q in j[5].split()))
def one(j):
    p = os.path.join(BOX, "runs", name(j) + ".json")
    if os.path.exists(p): return
    t = time.time(); c = subprocess.call([sys.executable, "-W", "ignore", "-B", os.path.abspath(__file__), "run", *map(str, j[:5]), p] + j[5].split(),
                                         stdout=open(os.path.join(BOX, "logs", name(j) + ".log"), "w"), stderr=subprocess.STDOUT)
    print("%s %s, %.0f s, exit %d" % (time.strftime("%H:%M"), name(j), time.time() - t, c), flush=True)

if __name__ == "__main__":
    a = sys.argv
    if a[1] == "k0":
        ok = True
        for gal, Mh, eh in (("3e10", 3.152e12, 229.), ("1e11", 3.287e12, 233.)):
            r, ms, mc, re, *_ = lay(gal); good = abs(mc[-1] / Mh - 1) <= .01 and abs(re / eh - 1) <= .02; ok &= good
            print(f"K0 {gal}: laid cold mass {mc[-1]:.4e} (HKR1 {Mh:.3e}), edge {re:.1f} kpc (HKR1 {eh:.0f})  {'PASS' if good else 'FAIL'}")
        x, v, m, Re = galaxy_hkr("3e10", 20000, np.random.default_rng(1)); print(f"K0 sampled 3e10: cold mass in bits {m[8000:].sum():.4e}, farthest bit {np.linalg.norm(x[8000:], axis=1).max():.1f} kpc")
        print("K0", "PASS" if ok else "FAIL")
    elif a[1] == "run":
        fl = a[8:]; zs = [q[2:] for q in fl if q.startswith("zf")]
        run(a[2], a[3], a[4], int(a[5]), int(a[6]), a[7], "nomeet" in fl, "broken" in fl, float(zs[0]) if zs else 1.0, "rules" in fl)
    elif a[1] == "queue":
        [os.makedirs(os.path.join(BOX, d), exist_ok=True) for d in ("runs", "logs")]
        Q = [j for g in a[3:] for j in J[g]]; print("%d runs" % len(Q), flush=True); list(ThreadPoolExecutor(int(a[2])).map(one, Q)); print("QUEUE DONE", *a[3:], flush=True)
