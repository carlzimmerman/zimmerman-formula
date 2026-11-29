#!/usr/bin/env python3
"""SKA2 Stage A (FROZEN_CRITERIA.md): e = R + c1 M1 (+ c2 M2), M = s_h^a s_d^b, wide log coefficients.
Gates G1, G3r, G3h, G3m. Units a0 = 1. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, itertools, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
def wp(s): return s / (1 - s)
def wpp(s): return 1 / (1 - s) ** 2
def slaw(y): return (-y + np.sqrt(y * y + 4 * y)) / 2
MON = [(a, b) for a in (1, 2, 3) for b in (1, 2, 3)]
MAG = [10 ** k for k in np.arange(-1, 3.0001, 0.25)]
COEF = [s * m for m in MAG for s in (1, -1)]
def root_d(root, h, d):
    if root == "R0": return wp(h), wpp(h), 0 * h, 0 * h
    s = h + d; return wp(s), wpp(s), wpp(s), wpp(s) - wpp(d)
def mon_d(a, b, h, d):
    Mh = a * h ** (a - 1) * d ** b
    Mhh = a * (a - 1) * h ** max(a - 2, 0) * d ** b if a >= 2 else 0 * h
    Mhd = a * b * h ** (a - 1) * d ** (b - 1)
    Mdd = b * (b - 1) * h ** a * d ** max(b - 2, 0) if b >= 2 else 0 * h
    return Mh, Mhh, Mhd, Mdd
# G1 grid
YG = np.geomspace(1e-3, 10.0, 41); PAIRS = []
for yy in YG:
    for s_d in np.linspace(0.0, min(3 * yy, 0.3), 8):
        if slaw(yy) - s_d >= 0.02: PAIRS.append((yy, s_d))
PY = np.array([p[0] for p in PAIRS]); PD = np.array([p[1] for p in PAIRS])
NG = 1500
# G3 grid
H3, D3 = np.meshgrid(np.geomspace(1e-3, 0.95, 40), np.concatenate([[0.0], np.geomspace(1e-3, 0.3, 19)]), indexing="ij")
# halo
B = 0.3
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
R = np.linspace(0.3, 20.0, 400); dr = R[1] - R[0]; Yh = Mb(R) / R**2; SLh = slaw(Yh)
rho = np.gradient(SLh * R**2, R) / (4 * math.pi * R**2); VC2 = Yh + SLh; SDh = 0.1 * SLh
C = {}
def init():
    for root in ("R0", "R1"):
        for tag, Y, D in (("g1", PY, PD), ("halo", Yh, SDh)):
            smax = (1 - D - 1e-9) if root == "R1" else np.full(D.size, 1 - 1e-9)
            S = smax[:, None] * np.geomspace(1e-6, 1.0, NG)[None, :]; Dm = np.broadcast_to(D[:, None], S.shape)
            C[(root, tag, "S")] = S; C[(root, tag, "base")] = root_d(root, S, Dm)[0]
            for (a, b) in MON: C[(root, tag, a, b)] = mon_d(a, b, S, Dm)[0]
        C[(root, "g3")] = root_d(root, H3, D3)
        for (a, b) in MON: C[(root, "g3", a, b)] = mon_d(a, b, H3, D3)
def solve(root, tag, Y, D, terms):
    S = C[(root, tag, "S")]; eh = C[(root, tag, "base")] + sum(c * C[(root, tag, a, b)] for (a, b), c in terms)
    Fh = eh - (Y[:, None] + S + D[:, None]); sg = np.sign(Fh); ch = (sg[:, :-1] * sg[:, 1:]) < 0
    n = ch.sum(axis=1)
    if np.any(n < 1): return None, n
    i = np.argmax(ch, axis=1); r_ = np.arange(D.size); f0 = Fh[r_, i]; f1 = Fh[r_, i + 1]
    return S[r_, i] + f0 / (f0 - f1) * (S[r_, i + 1] - S[r_, i]), n
def krel(root, h, d, terms):
    eh, ehh, ehd, edd = root_d(root, h, d)
    for (a, b), c in terms:
        _, Mhh, Mhd, Mdd = mon_d(a, b, h, d); ehh = ehh + c * Mhh; ehd = ehd + c * Mhd; edd = edd + c * Mdd
    return ehh - 2 * ehd + edd, ehh
def grade(args):
    root, terms = args
    sh, n = solve(root, "g1", PY, PD, terms)
    if sh is None: g1dev = float("inf"); G1 = False
    else:
        g = PY + sh + PD; g1dev = float(np.max(np.abs(np.log10(np.maximum(g, 1e-300) / (PY + slaw(PY))))))
        G1 = bool(np.all(n == 1)) and g1dev <= 0.02 and bool(np.all(sh > 0))
    ok = (H3 + D3) < 0.999 if root == "R1" else np.ones_like(H3, bool)
    eh, ehh, ehd, edd = C[(root, "g3")]
    for (a, b), c in terms:
        _, Mhh, Mhd, Mdd = C[(root, "g3", a, b)]; ehh = ehh + c * Mhh; ehd = ehd + c * Mhd; edd = edd + c * Mdd
    kr = np.where(ok, ehh - 2 * ehd + edd, np.inf); kh = np.where(ok, ehh, np.inf)
    G3r = bool(np.min(kr) >= -1e-12); G3h = bool(np.min(kh) > 0)
    hh, nh = solve(root, "halo", Yh, SDh, terms)
    if hh is None: N = float("inf")
    else:
        k, _ = krel(root, hh, SDh, terms); gam = np.sqrt(np.maximum(0.0, -k) * 16 * math.pi**2 * rho)
        N = max(float(2 * np.sum(gam / np.sqrt(u0 * VC2)) * dr) for u0 in (0.5, 1, 2, 4))
    G3m = N <= 1.0
    return dict(root=root, terms=[[list(m), c] for m, c in terms], G1=G1, g1_dev=g1dev, G3r=G3r, k_rel_min=float(np.min(kr)),
                G3h=G3h, G3m=G3m, efolds=N, passes=G1 and G3r and G3h and G3m)
def cands():
    for root in ("R0", "R1"):
        yield (root, ())
        for m in MON:
            for c in COEF: yield (root, ((m, c),))
        for m1, m2 in itertools.combinations(MON, 2):
            for c1 in COEF:
                for c2 in COEF: yield (root, ((m1, c1), (m2, c2)))
if __name__ == "__main__":
    T0 = time.time(); nw = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    allc = list(cands())
    with Pool(nw, initializer=init) as p: res = p.map(grade, allc, chunksize=300)
    L = []
    def P(s): print(s, flush=True); L.append(s)
    P(f"SKA2 Stage A: {len(res)} candidates, {time.time() - T0:.0f} s. sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}")
    for root in ("R0", "R1"):
        rr = [r for r in res if r["root"] == root]
        P(f" {root}: G1 {sum(r['G1'] for r in rr)} | G3r {sum(r['G3r'] for r in rr)} | G3h {sum(r['G3h'] for r in rr)} | G3m {sum(r['G3m'] for r in rr)} | "
          f"G1&G3r {sum(r['G1'] and r['G3r'] for r in rr)} | G1&G3m {sum(r['G1'] and r['G3m'] for r in rr)} | ALL {sum(r['passes'] for r in rr)}")
        for r in sorted([r for r in rr if r["G1"]], key=lambda r: r["efolds"])[:4]:
            P(f"   law-passer, fewest e-folds: {r['terms']} N {r['efolds']:.2f} k_rel_min {r['k_rel_min']:.3g} G3r {r['G3r']} G3h {r['G3h']}")
        for r in sorted([r for r in rr if r["G3r"] and r["G3h"] and r["G3m"]], key=lambda r: r["g1_dev"])[:4]:
            P(f"   healthy, closest to law: {r['terms']} G1 dev {r['g1_dev']:.3f} dex")
    ps = [r for r in res if r["passes"]]
    P(f"WORD: {'FOUND (Stage A): ' + str(len(ps)) if ps else 'NO TERM PASSES'}")
    for r in ps[:30]: P(f"  PASS {r}")
    open(os.path.join(HERE, "ska2_search.out"), "w").write("\n".join(L) + "\n")
    json.dump(dict(passing=ps, n=len(res)), open(os.path.join(HERE, "ska2_search.json"), "w"), indent=1)
