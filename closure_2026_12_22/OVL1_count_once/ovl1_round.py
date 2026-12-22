#!/usr/bin/env python3
"""OVL1 part B, round systems with the range term: T5, T8, T9 (FROZEN_CRITERIA.md section 3).   python3 -W ignore -B ovl1_round.py [threshold] [MUTATE] -> ovl1_round[_threshold].out
Round static equations of the action:  r^2 N = G (M_b + M_c),  r^2 P = G M_b + Int (m^2/2)(eta - eta_bar) r^2 dr,  eta' = u,  u = law(P - s) - y with y = a0 (N - P + s)/(a0 - (N - P + s)) while that is positive (s = threshold x a0, 0 for the first equation; the second has n = 2 and xi 30, 1000, 30000), else the pulls are locked (u = 0, y = N).
The wells, m^2(K), K(eta) and the shooting idea are SYN11A's (its class Well, executed read-only; credit SYN11A, NWT26R); the pull is this lane's. Halos: NWT28 counts at z 0, normal concentration, cut at R200.
MUTATE: range term x 100: T5 and T8 must fail, exit 1. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; import numpy as np
np.seterr(all="ignore"); HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE); from ovl1_s import S as THR, TAG; MUT = "MUTATE" in sys.argv[1:]; OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
src = open(os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN11A_join", "syn11a_wells.py")).read(); G_ = {"np": np, "math": math, "MUT": MUT, "FT": ["canonical", "alt"], "eigh": None}; exec(src[src.index("C, MPC, G, MS ="):src.index("    def solve(s):")], G_); Base = G_["Well"]; GM, A0, H0, C, MPC = (G_[k] for k in ("GM", "A0", "H0", "C", "MPC"))
J = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LR = np.array(J["lgMb"]), np.array(J["lgM200"]["a"]) - np.array(J["lgMb"]); mn = lambda x: math.log1p(x) - x / (1 + x)
class Round(Base):
    """cold: total halo mass M200 (Msun) or 0; rng 0 switches the range term off"""
    def __init__(s, f, n, z, M, a, M200=0.0, rng=1.0, parent=False, xi=None):
        Base.__init__(s, f, n, z, M, a, xi); s.rng = rng; s.parent = parent; s.m2 = M200; s.c = 5.71 * (max(M200, 1) / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47; rc = 3 * H0 ** 2 * G_["E"](z) ** 2 / (8 * math.pi * GM); s.R2 = (3 * M200 / (800 * math.pi * rc)) ** (1 / 3) if M200 else 1.0
    def Mc(s, r): return 5.41 / 6.41 * s.m2 * mn(min(r, s.R2) * s.c / s.R2) / mn(s.c) if s.m2 else 0.0
    def pulls(s, r, Pp):
        """P (array, signed) -> u (signed), y, total. parent: SYN11A's own law, extra pull law(P) - P on top of Newton's"""
        N = GM * (s.Mb(r) + s.Mc(r)) / r ** 2; a0 = s.a0; Pp = np.asarray(Pp, float); ap = np.maximum(np.abs(Pp), 1e-16); T = 0.5 * ap + np.sqrt(0.25 * ap * ap + a0 * ap)
        if s.parent: return np.sign(Pp) * (T - ap), N * np.ones(Pp.shape), N + np.sign(Pp) * (T - ap)
        h = THR * a0; q = np.maximum(ap - h, 0); T = 0.5 * q + np.sqrt(0.25 * q * q + a0 * q); lk = ap <= N * N / (a0 + N) + h; d = np.clip(N - ap + h, 0, 0.999 * a0); y = np.where(lk, N, d / (1 - d / a0)); u = np.where(lk, 0, np.maximum(T - y, 0)) * np.sign(Pp); return u, y, np.where(lk, N, y + u)
    def rhs(s, t, D, eta, rng=None):
        r = math.exp(t); g = (D + GM * s.Mb(r)) / r ** 2; return s.rng * r ** 3 * (s.Te(eta) - s.Teb) / 4, r * s.pulls(r, g)[0]
    def shoot(s, ec, keep=False):
        """as SYN11A's, but P may change sign while the pulls stay locked: a start value is too low only when an open law pushes eta down"""
        D, eta = np.zeros_like(ec), ec.copy(); st = np.zeros(len(ec), int); T = [(D, eta)]; d = s.t[1] - s.t[0]
        for t in s.t[:-1]:
            a1, b1 = s.rhs(t, D, eta); a2, b2 = s.rhs(t + d / 2, D + d / 2 * a1, eta + d / 2 * b1); a3, b3 = s.rhs(t + d / 2, D + d / 2 * a2, eta + d / 2 * b2); a4, b4 = s.rhs(t + d, D + d * a3, eta + d * b3); live = st == 0; de = d / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            D = np.where(live, D + d / 6 * (a1 + 2 * a2 + 2 * a3 + a4), D); eta = np.where(live, eta + de, eta); st = np.where(live & (eta >= s.eb), 1, st); st = np.where(live & (st == 0) & (D + GM * s.Mb(math.exp(t + d)) < 0) & (de < 0), -1, st)
            if keep: T.append((D, eta))
            elif not (st == 0).any(): break
        return (st, T) if keep else np.where(st == 0, -1, st)
    def solve(s):
        g = s.eb - np.geomspace(1e-11, 1e-3, 240)[::-1]; st = s.shoot(g); ix = np.nonzero(st[1:] != st[:-1])[0]; s.nsol = len(ix)
        if not len(ix):                                                         # no start value: allowed only if the pulls are locked at every radius; then eta = eta_bar exactly
            s.r = np.exp(s.t); s.k = len(s.r); s.eta = np.full(len(s.r), s.eb); s.P = np.array([GM * s.Mb(r) / r ** 2 for r in s.r]); q = [s.pulls(r, p) for r, p in zip(s.r, s.P)]; assert max(abs(float(v[0])) for v in q) == 0, "no start value found"; s.tot = np.array([float(v[2]) for v in q]); return s
        lo, hi, sl = g[ix[0]], g[ix[0] + 1], st[ix[0]]
        for _ in range(9): q = np.linspace(lo, hi, 50); w = s.shoot(q) != sl; j = int(np.nonzero(w)[0][0]) if w.any() else 49; lo, hi = q[max(j - 1, 0)], q[j]
        st, T = s.shoot(np.array([lo, hi]), True); s.r = np.exp(s.t); D = np.array([q[0] for q in T]); e = np.array([q[1] for q in T]); same = np.abs(e[:, 0] - e[:, 1]) < 1e-3 * np.abs(e[:, 0] - s.eb) + 1e-12; k = int(np.argmin(same)) if not same.all() else len(s.r)
        s.k = k; s.eta = np.where(np.arange(len(s.r)) < k, e.mean(1), s.eb); s.P = np.array([(D[i].mean() + GM * s.Mb(s.r[i])) / s.r[i] ** 2 if i < k else 0.0 for i in range(len(s.r))]); s.tot = np.array([float(s.pulls(s.r[i], s.P[i])[2]) for i in range(len(s.r))]); return s
    def at(s, R, what="tot"):
        """total pull (or extra beyond Newton's) at R with the range term, over the same without it"""
        b, N = GM * s.Mb(R) / R ** 2, GM * (s.Mb(R) + s.Mc(R)) / R ** 2; b = max(b - (0 if s.parent else THR * s.a0), 0); full = max(0.5 * b + math.sqrt(0.25 * b * b + s.a0 * b), N); got = float(np.interp(math.log(R), s.t, s.tot)); return got / full if what == "tot" else (got - N) / (full - N)
    def crit(s): K = s.K(s.eta); return float((s.n * (s.n + 1) / 2 * s.xi * (K / G_["K0"]) ** (s.n - 2) * s.eta ** 2).max())
M200 = lambda Mb: Mb * 10 ** float(np.interp(math.log10(Mb), LB, LR))
P(f"OVL1 part B, round systems{f', threshold s = {THR:.5f} a0' if THR else ''}{' MUTATE (range term x 100)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); WORD = {}
P("\n== 1. Control: with SYN11A's own law and no cold matter this code returns SYN11A's numbers (canonical, n 8: T5 1.000 / 0.995 / 0.980 at z 0.2; T8 0.990; its cluster 1e14, z 2.5: 0.0687)")
s = Round("canonical", 8, 0.2, 1e11, 2e-3, parent=True).solve(); v = [s.at(R, "extra") for R in (0.1, 0.3, 0.5)]; w8 = Round("canonical", 8, 2.5, 1e10, 2e-3, parent=True).solve().at(0.01, "extra"); c9 = Round("canonical", 8, 2.5, 1e14, 0.1, parent=True).solve().crit()
if not MUT: check("SYN11A_returned", abs(v[0] - 1.000) < 0.004 and abs(v[1] - 0.995) < 0.006 and abs(v[2] - 0.980) < 0.008 and abs(w8 - 0.990) < 0.005 and abs(c9 - 0.0687) < 0.002, " / ".join(f"{q:.3f}" for q in v) + f"; {w8:.3f}; {c9:.4f}")
for f in ("canonical", "alt"):
    for n, xi in ((2, 30.0), (2, 1e3), (2, 3e4)) if THR else ((8, None), (10, None)):
        P(f"\n[{f}] n = {n}" + (f", xi = {xi:g}" if xi else "")); r5 = {}
        for z in (0.2, 0.0):
            s = Round(f, n, z, 1e11, 2e-3, M200(1e11), xi=xi).solve(); r5[z] = [s.at(R) for R in (0.03, 0.1, 0.2, 0.3, 0.5)]; lk = [R for R in np.geomspace(0.003, 1, 200) if GM * (s.Mb(R) + s.Mc(R)) / R ** 2 >= (lambda b: math.sqrt(0.25 * b * b + s.a0 * b) + 0.5 * b)(max(GM * s.Mb(R) / R ** 2 - THR * s.a0, 0))]
            P(f"   T5, z {z}: 1e11 Msun in {M200(1e11):.2g} (cut at {s.R2:.3f} Mpc; locked " + (f"{1e3 * lk[0]:.0f} to {1e3 * lk[-1]:.0f} kpc" if lk else "nowhere") + "): total pull over the same without range term at 0.03 / 0.1 / 0.2 / 0.3 / 0.5 Mpc: " + " / ".join(f"{q:.3f}" for q in r5[z]))
        ok5 = min(r5[0.2]) >= 0.9 and max(r5[0.2]) <= 1.1; w = Round(f, n, 2.5, 1e10, 2e-3, xi=xi).solve(); e8 = w.at(0.01, "extra"); N8 = GM * w.Mb(0.01) / 1e-4; e8 *= (max(0.5 * (N8 - THR * w.a0) + math.sqrt(0.25 * (N8 - THR * w.a0) ** 2 + w.a0 * (N8 - THR * w.a0)), N8) - N8) / (0.5 * N8 + math.sqrt(0.25 * N8 * N8 + w.a0 * N8) - N8); h8 = Round(f, n, 2.5, 1e10, 2e-3, M200(1e10), xi=xi).solve(); ok8 = e8 >= 0.9
        P(f"   T8: 1e10 Msun, z 2.5, 10 kpc: extra pull of the law alone {e8:.3f} of full; total pull with the counted halo {h8.at(0.01):.3f}")
        cr = {}
        for nm, M, a, z in (("galaxy 1e11, z 0", 1e11, 2e-3, 0.0), ("galaxy 1e11, z 2.5", 1e11, 2e-3, 2.5), ("cluster 1e14, z 1", 1e14, 0.1, 1.0), ("cluster 1e14, z 2.5", 1e14, 0.1, 2.5)): cr[nm] = [Round(f, n, z, M, a, q, xi=xi).solve().crit() for q in (0.0, M200(M) if M < 1e13 else 6.41 * M)]
        ok9 = max(max(q) for q in cr.values()) < 2 / 3; P("   T9: n(n+1)/2 e eta^2 (limit 0.667), no cold / with cold: " + "; ".join(f"{k}: {q[0]:.4f} / {q[1]:.4f}" for k, q in cr.items())); WORD[f, n, xi] = [k for k, o in (("T5", ok5), ("T8", ok8), ("T9", ok9)) if not o]
        check(f"T5_T8_T9 {f} n {n}" + (f" xi {xi:g}" if xi else ""), not WORD[f, n, xi], "met" if not WORD[f, n, xi] else "missed: " + ", ".join(WORD[f, n, xi]))
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"ovl1_round{TAG}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
