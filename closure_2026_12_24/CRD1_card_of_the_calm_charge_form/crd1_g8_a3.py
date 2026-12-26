#!/usr/bin/env python3
"""CRD1 amendment A3 (AMENDMENT_A3_G8.md, 68b813f076): the health gate G8 of the calm-charge form with the even clock, on record since 26 December 2026.
  python3 -W ignore -B crd1_g8_a3.py first even|lam|forced|off|even_thin|lam_thin   OWH13's program with STA1's free flux (imported, read only)  -> crd1_g8_a3_first_<clock>.json
  python3 -W ignore -B crd1_g8_a3.py second helper|lam|lam_thin           the blind worker's (OWH12B, imported, read only)             -> crd1_g8_a3_second_<clock>.json
  python3 -W ignore -B crd1_g8_a3.py read                        both together, controls, whole galaxies, the word            -> crd1_g8_a3.out
kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import get_context
HERE = os.path.dirname(os.path.abspath(__file__)); D25 = os.path.join(HERE, "..", "..", "closure_2026_12_25"); S1, S2 = os.path.join(D25, "OWH13_a_clock_that_keeps_even_slices"), os.path.join(D25, "OWH12B_second_way"); NPROC = int(os.environ.get("G8_PROC", "3")); LAMS = {"even": 0, "forced": 0, "off": 0, "lam": 1, "even_thin": 0, "lam_thin": 1}                                      # _thin: matter a billion times thinner (DEPARTURES.md, A3 D1)
def patches(): import crd1_g8_a2 as A; return A.patches()
def save(name, o): json.dump(o, open(os.path.join(HERE, "crd1_g8_a3_%s.json" % name), "w"), indent=0); print("written", name, len(o), flush=True)
# ---------------------------------------------------------------- first program
def one_1(job):
    """number of motions, omega^2/k^2 of all that is no matter, matter over 4 pi G rho, and the sign of energy of every motion that rings"""
    w, ft, x, an, wl, lam = job; T, O, E, mp = W.T, W.O, W.E, W.mp; th = 1e-9 if w.endswith("_thin") else 1; v = O.patch(ft, [float(O.flux(x))], (3e6 * th, 1e6 * th, 0), lam if LAMS[w] else 0, [O.at_angle(an)], wl); M = T.MM[w]
    if w == "off": v.update({s: 0 for s in (E.s0, E.p0, E.K, E.F0)})
    n = int(E.count(M, v)[0] * 2); r, still = E.roots(M, v, n); g = lambda s: mp.mpf(v[s].p) / v[s].q; kk = g(E.k) ** 2; four = 4 * mp.pi * sum(g(z) for z in E.rho[:2]); im = max([float(abs(mp.im(z) / mp.re(z))) for z in r if abs(z) > 0] + [0]); r = [mp.re(z) for z in r]
    sg = lambda z: 0 if z <= 0 else int(mp.sign(E.energy(M, v, mp.sqrt(z) * OFF))); gw = [z for z in r if abs(z / kk - 1) < 1e-3]; mat = sorted([z for z in r if abs(z) < .5 * kk and abs(z) > 1e-9 * four], key=float); ex = [z for z in r if abs(z) >= .5 * kk and z not in gw]
    C2, S2_ = g(E.cs) ** 2, g(E.sn) ** 2; c, b_ = 4 * mp.pi * g(E.rho[0]), 4 * mp.pi * g(E.rho[1]); push = 0 if w == "off" else g(E.rho[0]) / (g(E.K) * C2 + g(E.p0) / g(E.s0) * S2_); q = mp.matrix([[c - push, c], [b_, b_]]); slow = sorted([-mp.re(z) for z in mp.eig(q, left=False, right=False)], key=float)
    return dict(job=list(job), n=n // 2, still=still, gw=[float(abs(z / kk - 1)) for z in gw], gw_sign=[sg(z) for z in gw], ex=[[float(z / kk), sg(z)] for z in ex], mat=[float(z / four) for z in mat], mat_sign=[sg(z) for z in mat], slow=[float(z / four) for z in slow], im=im)
def load():
    global W, OFF; sys.path.insert(0, S1); import owh13 as W; W.algebra(); OFF = 1 + W.mp.mpf(10) ** -12; return W                        # OFF: a hair beside the root, where a row of the matrix can be exactly zero
def matrices(w): return W.matrix(w.split("_")[0] if w != "off" else "even", 2, 0, free=w != "off")
def first(w):
    load(); W.T.MM[w] = matrices(w); a, b = patches(); J = [(w,) + q for q in a + ([] if w in ("forced", "off") else b)]
    with get_context("fork").Pool(NPROC) as p: save("first_%s" % w, p.map(one_1, J, chunksize=2))
def sign_control():
    """the sign of gravity's own part turned round (G -> -G), no push: a gravity wave must read as negative energy"""
    E, O, mp = W.E, W.O, W.mp; M = matrices("off"); v = O.patch("canonical", [float(O.flux(.3))], (3e6, 1e6, 0), 0, [O.at_angle(45)], 10); v.update({s: 0 for s in (E.s0, E.p0, E.K, E.F0)}); o = []
    for G in (1, -1): v[E.G] = G; r, _ = E.roots(M, v, int(E.count(M, v)[0] * 2)); kk = (mp.mpf(v[E.k].p) / v[E.k].q) ** 2; o.append([int(mp.sign(E.energy(M, v, mp.sqrt(mp.re(z)) * OFF))) for z in r if abs(z / kk - 1) < 1e-3])
    return o
# ---------------------------------------------------------------- second program
def roots10(var, form, lam, p, gauge="h"):
    """the worker's own lines (t10c_patches.py), which cannot be imported without running that file"""
    from t10_equations import ripple, charpoly, MP; import patches as P; mp = P.mp; act, M = ripple(MP, var, form, lam, p["kinds"], p["ords"], gauge); nd = len(p["kinds"]) + len(p["ords"]); pol = charpoly(MP, M, 2 * (2 + 3 * nd) + 6); m = max(abs(x) for x in pol); pol = [x if abs(x) > m * mp.mpf(10) ** -170 else mp.mpf(0) for x in pol]; q = pol[0::2]; odd = max(abs(x) for x in pol[1::2]) / m
    while q[-1] == 0: q.pop()
    z = 0
    while q[0] == 0: q.pop(0); z += 1
    return 2 * (len(q) - 1 + z), z, sorted(mp.polyroots(q[::-1], maxsteps=2000, extraprec=1200), key=abs), odd
def one_2(job):
    w, ft, x, an, wl, lam = job; import patches as P; mp = P.mp; P.a0 = mp.mpf({"canonical": "9.3603e-11", "alt": "1.1312e-10"}[ft]); m = lambda z: mp.mpf(repr(z)); th = mp.mpf("1e-9") if w.endswith("_thin") else 1; p = P.patch(m(wl), [(P.DofE(m(x)), 3 * mp.mpf(10) ** 6 * th, m(an), 0)], [mp.mpf(10) ** 6 * th]); d, z, r, odd = roots10(w.split("_")[0], "B", m(lam) if w.startswith("lam") else 0, p)
    return dict(job=list(job), n=d // 2, still=z, gw=[float(abs(y - 1)) for y in r if abs(y - 1) < 1e-3], ex=[float(y.real) for y in r if abs(y) > .5 and abs(y - 1) > 1e-3], mat=sorted(float((y / p["rt"]).real) for y in r if abs(y) <= .5), odd=float(odd))
def second(w):
    os.chdir(S2); sys.path.insert(0, S2); sys.argv = sys.argv[:1]; a, b = patches(); J = [(w,) + q for q in (a + b if w == "helper" else b[:6] + b[60:66])]
    with get_context("fork").Pool(NPROC) as p: save("second_%s" % w, p.map(one_2, J, chunksize=2))
if __name__ == "__main__":
    w = sys.argv[1]; sys.path.insert(0, HERE)
    if w == "first": first(sys.argv[2])
    elif w == "second": second(sys.argv[2])
    elif w == "time":
        import time; t = time.time(); q = patches()[1][3]
        if sys.argv[2] == "1": load(); W.T.MM["even"] = matrices("even"); print("built", time.time() - t); t = time.time(); print(one_1(("even",) + q), time.time() - t); print(sign_control())
        else: os.chdir(S2); sys.path.insert(0, S2); sys.argv = sys.argv[:1]; print(one_2(("helper",) + q), time.time() - t)
    else: import crd1_g8_a3_read as R; sys.exit(R.main())
