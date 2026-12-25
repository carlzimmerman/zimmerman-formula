#!/usr/bin/env python3
"""CRD1 amendment A2 (AMENDMENT_A2_G8.md, 722c2cde86): the health gate G8 of the calm-charge form with the action on record since 25 December 2026 (STA1's).
  python3 -W ignore -B crd1_g8_a2.py first [a|b]   STA1's programs (imported, read only)               -> crd1_g8_a2_first_a.json, _b.json
  python3 -W ignore -B crd1_g8_a2.py second        the blind worker's programs (imported, read only)   -> crd1_g8_a2_second.json
  python3 -W ignore -B crd1_g8_a2.py read          both together, known answers, controls, the word    -> crd1_g8_a2.out
kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, re, json; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
import numpy as np, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); S1 = os.path.join(HERE, "..", "..", "closure_2026_12_25", "STA1_a_push_that_redshifts"); S2 = os.path.join(HERE, "..", "..", "closure_2026_12_25", "STA1B_second_way")
FEET = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; AGE = 13.8e9; NPROC = int(os.environ.get("G8_PROC", "3"))
def patches():
    """(a) A1's 72 and (b) the 120 new ones by the page's seed: footing, pull/a0, angle in degrees, wave in kpc, lam"""
    a = [(f, x, an, wl, 1e-3) for f in FEET for x in (.0805, .1, .3, 1., 10., 100.) for an in (0, 45, 80) for wl in (10, 1)]; g = np.random.default_rng(20261225); b = []
    for f in FEET:
        for _ in range(60):
            x = .0805 * (100 / .0805) ** g.random(); an = float(np.degrees(np.arccos(g.random()))); wl = .1 * 3000 ** g.random(); lam = 1e-6 * 1000 ** g.random(); b.append((f, float(x), an, float(wl), float(lam)))
    return a, b
def save(name, o): json.dump(o, open(os.path.join(HERE, "crd1_g8_a2_%s.json" % name), "w"), indent=0); print("written", name, len(o), flush=True)
# ---------------------------------------------------------------- first program
def slow_roots(E, v):
    """matter's two slow motions in units of omega^2 = 1/kpc^2: gravity between calm and free charge, push on the calm one"""
    n = lambda s: mp.mpf(v[s].p) / v[s].q; C2, S2_ = n(E.cs) ** 2, n(E.sn) ** 2; Kd = n(E.K) * C2 + n(E.p0) / n(E.s0) * S2_; c, r = 4 * mp.pi * n(E.rho[0]), 4 * mp.pi * n(E.rho[1]); b = c - n(E.rho[0]) / Kd; t, d = b + r, b * r - c * r; q = mp.sqrt(t * t / 4 - d); return sorted((-(t / 2 + q), -(t / 2 - q)))
def one_a(job):
    import sta1_patch as P
    keep = []; old = P.E.roots
    def rec(*a): o = old(*a); keep.append(o[0]); return o
    P.E.roots = rec
    try: r = P.one(job)
    finally: P.E.roots = old
    k2 = r["k2"]; kx = P.E.fr(2 * mp.pi / job[4]); kx = mp.mpf(kx.p) / kx.q; return dict(job=list(job), n=r["n"], extra=[dict(w=z[0] / k2, om=z[1], sign=z[2], formula=z[3]) for z in r["ex"]], gw=[float(abs(z.real / kx ** 2 - 1)) for z in sorted(keep[0], key=lambda z: abs(z.real / k2 - 1))[:2]], matter=[r["mat"], r["slow"]], im=r["im"])
def one_b(job):
    import sta1_rest as R
    j, out = R.one(job); E = R.E; c, ft, x, an, wl, l_ = job; v = E.patch(E.FOOT[ft], x, 3e6, 1e6, 0, l_, 0, an, 2 * mp.pi / wl); four = 4 * mp.pi * 4e6 * E.GM; U = (E.C_ / E.KPC) ** 2
    return dict(job=list(job), rows=[dict(w=a["k2"], om=float(a["o"] * U), sign=a["e"], formula_off=a["off"], gw=a["gw"], false=a["false"], im=a["im"]) for a in out], matter=[sorted(out[0]["slow"]), [float(z / four) for z in slow_roots(E, v)]])
def first(which):
    sys.path.insert(0, S1); a, b = patches()
    if "a" in which:
        import sta1_patch as P; P.prep([1, 0, .5])
        with Pool(NPROC, P.start, (P.MM,)) as p: save("first_a", p.map(one_a, [(c,) + q for c in (1, 0, .5) for q in a], chunksize=4))
    if "b" in which:
        import sta1_rest as R; mats = {c: R.matrix(R.action(c)) for c in (0, 1)}
        with Pool(NPROC, R.start, (mats,)) as p: save("first_b", p.map(one_b, [(c,) + q for c in (1, 0) for q in b], chunksize=4))
# ---------------------------------------------------------------- second program
def one_2(job):
    """omega^2 of the extra motion with the falling of the patch kept (order by order, two ways of naming places); count, sign of energy and the root again with matter thinned a billion times (the frozen patch is a trap at small lam: the worker's report, section 2)"""
    act, ft, x, an, wl, lam = job; import s1_modes as M, s1_table as T; a = M.mp.mpf(repr(A0[ft])) / M.c ** 2; M.a0 = a; T.a0 = a; K = 2 * M.mp.pi / (M.mp.mpf(repr(wl)) * M.kpc)
    p = T.P(repr(x), an, lam=repr(lam)); d, lo, r, _ = M.modes("A", p, K); n = d // 2; q = T.P(repr(x), an, lam=repr(lam), rc=3e6 * 1e-9, rs=1e6 * 1e-9); d_, lo_, r_, mat = M.modes("A", q, K); big = [z for z in r_ if abs((z / K) ** 2 - 1) > 1e-3 and abs((z / K) ** 2) > .5]; out = dict(job=list(job), n=n, extra=None)
    if big:
        z = max(big, key=abs); sg = M.modesign("A", mat, z)[0]; w = []
        for g in "AB": s = M.series(g, p, K, nmax=5); w.append(float(M.mp.re(-s[4] / s[2]) / K ** 2))
        out["extra"] = dict(w=w, thin=float(M.mp.re((z / K) ** 2)), sign=int(M.mp.sign(sg)), om=w[0] * float((K * M.c) ** 2))
    return out
def second():
    act = os.environ["ACTION"]; os.chdir(S2); sys.path.insert(0, S2); _a = sys.argv; sys.argv = sys.argv[:1]; a, b = patches()
    with Pool(NPROC) as p: save("second_%s" % act, p.map(one_2, [(act,) + q for q in a + b], chunksize=4))
if __name__ == "__main__":
    w = sys.argv[1]
    if w == "first": first(sys.argv[2] if len(sys.argv) > 2 else "ab")
    elif w == "second": second()
    elif w == "time":
        import time
        if sys.argv[2] == "2": os.chdir(S2); sys.path.insert(0, S2); sys.argv = sys.argv[:1]; f, j = one_2, (os.environ["ACTION"], "canonical", .3, 45, 10, 1e-3); t = time.time(); print(f(j), time.time() - t); t = time.time(); print(f(j[:3] + (0,) + j[4:]), time.time() - t)
    else: import crd1_g8_a2_read as R; sys.exit(R.main())
