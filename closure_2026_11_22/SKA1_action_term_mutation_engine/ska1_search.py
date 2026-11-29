#!/usr/bin/env python3
"""SKA1 Stage A search (FROZEN_CRITERIA.md sections 3-5): every e = R + sum c_j T_j (roots R0, R1; up to three
corrections from T1-T12; c in {-2,-1,-1/2,1/2,1,2}) graded on G4, G2, G3, G1. Each candidate's G1 and G3 status and its
margins are kept (first failing gate in the cheap-first order is also recorded). Output ska1_search.out / .json.
Units a0 = 1. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, itertools, time, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np, sympy as sp
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sh, sd, y = sp.symbols("s_h s_d y", nonnegative=True)
w = lambda s: -s - sp.log(1 - s)
wp = lambda s: sp.diff(w(sp.Symbol("x")), sp.Symbol("x")).subs(sp.Symbol("x"), s)
wpp = lambda s: sp.diff(w(sp.Symbol("x")), sp.Symbol("x"), 2).subs(sp.Symbol("x"), s)
ROOTS = {"R0": w(sh), "R1": w(sh + sd) - w(sd)}
TB = {"T1": sh * sd, "T2": sh * sd**2, "T3": sh**2 * sd, "T4": sd * wp(sh), "T5": sd**2 * wpp(sh), "T6": sh * sd * y,
      "T7": sh * sd / (1 - sh), "T8": sh * sd**2 / (1 - sh)**2, "T9": sd * (wp(sh) - sh), "T10": sh * sd * sp.sqrt(y),
      "T11": sh**2 * sd**2, "T12": sh * sd**2 * y}
COEF = (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0)
def lam(expr):
    d = {"e": expr, "h": sp.diff(expr, sh), "d": sp.diff(expr, sd), "y": sp.diff(expr, y),
         "hh": sp.diff(expr, sh, 2), "hd": sp.diff(expr, sh, sd), "dd": sp.diff(expr, sd, 2)}
    return {k: sp.lambdify((sh, sd, y), v, "numpy") for k, v in d.items()}
F = {k: lam(v) for k, v in {**ROOTS, **TB}.items()}
def ev(name, key, a, b, c):
    out = F[name][key](a, b, c)
    return np.broadcast_to(np.asarray(out, float), np.broadcast(a, b, c).shape)

YG = np.geomspace(1e-3, 10.0, 41)
def slaw(yy): return (-yy + np.sqrt(yy * yy + 4 * yy)) / 2
PAIRS = []
for yy in YG:
    for s_d in np.linspace(0.0, min(3 * yy, 0.3), 8):
        if slaw(yy) - s_d >= 0.02: PAIRS.append((yy, s_d))
PY = np.array([p[0] for p in PAIRS]); PD = np.array([p[1] for p in PAIRS])
NG = 2000
# G3 mesh
H3, D3, Y3 = np.meshgrid(np.geomspace(1e-3, 0.95, 40), np.concatenate([[0.0], np.geomspace(1e-3, 0.3, 19)]), YG, indexing="ij")
OK3 = (H3 + D3) < 0.999                      # R1's domain (sigma < 1); R0 rows use s_h < 1 automatically
def mesh_for(root):
    smax = (1 - PD - 1e-9) if root == "R1" else np.full(PD.size, 1 - 1e-9)
    u = np.geomspace(1e-6, 1.0, NG)[None, :]
    S = smax[:, None] * u
    return S, np.broadcast_to(PD[:, None], S.shape), np.broadcast_to(PY[:, None], S.shape)
CACHE = {}
def pre(root):
    S, Dm, Ym = mesh_for(root)
    base = {"h": ev(root, "h", S, Dm, Ym), "y": ev(root, "y", S, Dm, Ym)}
    T = {t: {"h": ev(t, "h", S, Dm, Ym), "y": ev(t, "y", S, Dm, Ym)} for t in TB}
    g3 = {k: ev(root, k, H3, D3, Y3) for k in ("hh", "hd", "dd")}
    T3 = {t: {k: ev(t, k, H3, D3, Y3) for k in ("hh", "hd", "dd")} for t in TB}
    g4 = max(float(np.max(np.abs(ev(root, "e", H3[:, :1, :], 0 * D3[:, :1, :], Y3[:, :1, :]) - ev("R0", "e", H3[:, :1, :], 0 * D3[:, :1, :], Y3[:, :1, :])))), 0.0)
    g2 = float(np.max(np.abs(ev(root, "e", 0 * H3[:1], D3[:1], Y3[:1]))))
    T4 = {t: float(np.max(np.abs(ev(t, "e", H3[:, :1, :], 0 * D3[:, :1, :], Y3[:, :1, :])))) for t in TB}
    T2 = {t: float(np.max(np.abs(ev(t, "e", 0 * H3[:1], D3[:1], Y3[:1])))) for t in TB}
    CACHE[root] = dict(S=S, base=base, T=T, g3=g3, T3=T3, g4=g4, g2=g2, T4=T4, T2=T2)

def grade(args):
    root, terms = args
    C = CACHE[root]
    g4 = C["g4"] + sum(abs(c) * C["T4"][t] for t, c in terms); g2 = C["g2"] + sum(abs(c) * C["T2"][t] for t, c in terms)
    a = C["g3"]["hh"] + sum(c * C["T3"][t]["hh"] for t, c in terms)
    b = C["g3"]["hd"] + sum(c * C["T3"][t]["hd"] for t, c in terms)
    d = C["g3"]["dd"] + sum(c * C["T3"][t]["dd"] for t, c in terms)
    emin = (a + d) / 2 - np.sqrt(((a - d) / 2) ** 2 + b * b)
    emin = np.where(OK3, emin, np.inf); g3m = float(np.min(emin))
    eh = C["base"]["h"] + sum(c * C["T"][t]["h"] for t, c in terms)
    ey = C["base"]["y"] + sum(c * C["T"][t]["y"] for t, c in terms)
    S = C["S"]; Fh = eh - (PY[:, None] + S + PD[:, None])
    sgn = np.sign(Fh); ch = (sgn[:, :-1] * sgn[:, 1:]) < 0
    nroot = ch.sum(axis=1)
    g1ok = bool(np.all(nroot == 1)); g1dev = float("inf")
    if np.all(nroot >= 1):
        i = np.argmax(ch, axis=1); r_ = np.arange(PD.size)
        f0 = Fh[r_, i]; f1 = Fh[r_, i + 1]; s0 = S[r_, i]; s1 = S[r_, i + 1]; t = f0 / (f0 - f1)
        sr = s0 + t * (s1 - s0); eyr = ey[r_, i] + t * (ey[r_, i + 1] - ey[r_, i])
        gobs = PY + sr + PD - eyr; glaw = PY + slaw(PY)
        dev = np.abs(np.log10(np.maximum(gobs, 1e-300) / glaw)); g1dev = float(np.max(dev))
        g1ok = g1ok and g1dev <= 0.02
    else:
        g1ok = False
    g3ok = g3m >= -1e-12; g4ok = g4 <= 1e-10; g2ok = g2 <= 1e-12
    first = "PASS" if (g4ok and g2ok and g3ok and g1ok) else ("G4" if not g4ok else "G2" if not g2ok else "G3" if not g3ok else "G1")
    return dict(root=root, terms=[[t, c] for t, c in terms], G4=g4ok, G2=g2ok, G3=g3ok, G1=g1ok, g3_min_eig=g3m,
                g1_max_dex=g1dev, g1_roots_min=int(nroot.min()), g1_roots_max=int(nroot.max()), first_fail=first)

def init():
    for r in ROOTS: pre(r)

def cands():
    names = list(TB)
    for root in ROOTS:
        yield (root, ())
        for n in (1, 2, 3):
            for combo in itertools.combinations(names, n):
                for cs in itertools.product(COEF, repeat=n):
                    yield (root, tuple(zip(combo, cs)))

if __name__ == "__main__":
    T0 = time.time(); nw = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    allc = list(cands())
    print(f"SKA1 Stage A: {len(allc)} candidates, {len(PAIRS)} G1 pairs, workers {nw}", flush=True)
    with Pool(nw, initializer=init) as p:
        res = p.map(grade, allc, chunksize=200)
    L = []
    def P(s): print(s, flush=True); L.append(s)
    P(f"SKA1 Stage A ({len(res)} candidates; criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}); {time.time() - T0:.0f} s")
    for root in ROOTS:
        rr = [r for r in res if r["root"] == root]
        P(f"root {root}: {len(rr)} | G4 {sum(r['G4'] for r in rr)} G2 {sum(r['G2'] for r in rr)} G3 {sum(r['G3'] for r in rr)} G1 {sum(r['G1'] for r in rr)} "
          f"| G1 and G3 {sum(r['G1'] and r['G3'] for r in rr)} | PASS ALL {sum(r['first_fail'] == 'PASS' for r in rr)}")
        base = [r for r in rr if not r["terms"]][0]
        P(f"   bare {root}: G3 min eig {base['g3_min_eig']:.3g}, G1 max dev {base['g1_max_dex']:.3g} dex, roots {base['g1_roots_min']}-{base['g1_roots_max']}")
        g1 = sorted([r for r in rr if r["G1"]], key=lambda r: -r["g3_min_eig"])[:5]
        for r in g1: P(f"   best G3 among G1-passers: {r['terms']} min eig {r['g3_min_eig']:.3g}, G1 {r['g1_max_dex']:.3g} dex")
        g3 = sorted([r for r in rr if r["G3"] and r["G4"] and r["G2"]], key=lambda r: r["g1_max_dex"])[:5]
        for r in g3: P(f"   best G1 among G3-passers: {r['terms']} G1 dev {r['g1_max_dex']:.3g} dex (roots {r['g1_roots_min']}-{r['g1_roots_max']}), min eig {r['g3_min_eig']:.3g}")
    passing = [r for r in res if r["first_fail"] == "PASS"]
    P(f"STAGE A WORD: {'TERM PASSES ALL: ' + str(len(passing)) if passing else 'NO TERM PASSES (Stage A)'}")
    open(os.path.join(HERE, "ska1_search.out"), "w").write("\n".join(L) + "\n")
    json.dump(dict(passing=passing, summary=L, n=len(res)), open(os.path.join(HERE, "ska1_search.json"), "w"), indent=1)
    json.dump(res, open(os.path.join(HERE, "ska1_search_all.json"), "w"))
