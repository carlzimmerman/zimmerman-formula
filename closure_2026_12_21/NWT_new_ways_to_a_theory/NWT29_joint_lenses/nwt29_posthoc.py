#!/usr/bin/env python3
"""NWT29 after the first numbers (DEPARTURES D4; information, sets no word): why Li et al. refuse the profile, whether any profile of the class serves all three
sets, and what happens when the whole amount MUST sit inside r_ta (what lane NWT28 needs, since a cap lets a profile use less).
    nice -n 10 python3 -B nwt29_posthoc.py  -> nwt29_posthoc.out / .json
Li et al.'s line used here: chi2 30.58 on 15 bins (p 0.01). Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nwt29_core import *
OUT = []; RES = {}; LL = 30.58
def P(s=""): print(s, flush=True); OUT.append(s)
def solve(J, li, use, share, exact=False, seed=0, nrand=5):
    """min max of the excesses named in use (K, R, L); exact: every mass node holds exactly the share inside r_ta. Local descent from several starts."""
    a0, B0 = li; F = J.F
    def ev(th):
        m = J.m + J.B @ th; r = m - J.dk; e = {}; e["K"] = (r @ F.PK @ r - LK, 2 * (F.PK @ r) @ J.B); L = np.zeros(4); dL = np.zeros((4, 48))
        for b, Pm in enumerate(J.PI): x = Pm @ m; y = Pm @ J.dr; w = m @ x; L[b] = m @ y / w; dL[b] = (y - 2 * L[b] * x) / w
        t = L[BIN] * m - J.dr; y = 2 * F.PR @ t; e["R"] = (0.5 * t @ y - LR, (y * L[BIN] + sum((y * m)[BIN == b].sum() * dL[b] for b in range(4))) @ J.B); r = (a0 + B0 @ th - LI.d)[LI.ii]; e["L"] = (r @ LI.PL @ r - LL, 2 * r @ LI.PL @ B0[LI.ii]); return e
    G = np.zeros((7, J.n + 1)); rng = np.random.default_rng(seed); best = (np.inf,)
    for g in range(7): G[g, g * J.nb:(g + 1) * J.nb] = 1
    cons = [dict(type="eq" if exact else "ineq", fun=lambda x: 1 - G @ x, jac=lambda x: -G)] + [dict(type="ineq", fun=lambda x, u=u: x[-1] - ev(x[:-1] * share)[u][0] / 10, jac=lambda x, u=u: np.r_[-ev(x[:-1] * share)[u][1] * share / 10, 1.0]) for u in use]
    for i in range(nrand):
        t0 = rng.dirichlet(np.full(J.nb, 0.5), 7).ravel(); x = minimize(lambda x: x[-1], np.r_[t0, max(ev(t0 * share)[u][0] for u in use) / 10], jac=lambda x: np.eye(J.n + 1)[-1], bounds=[(0, 1)] * J.n + [(None, None)], constraints=cons, method="SLSQP", options=dict(maxiter=400, ftol=1e-9)).x[:-1]
        x = np.maximum(x, 0).reshape(7, J.nb); s = x.sum(1, keepdims=True); th = (x / (s if exact else np.maximum(s, 1)) * share).ravel(); e = ev(th); v = max(e[u][0] for u in use)
        if v < best[0]: best = (v, th, {k: float(z[0]) for k, z in e.items()})
    return best
M = json.load(open(os.path.join(HERE, "nwt29.json"))); P("NWT29 post hoc (information; sets no word). Excess = chi2 minus the line: KRR 73.68, RAW11 68.71, Li et al. 30.58 (p 0.01 on 15 bins)")
for q, f in enumerate(FEET):
    F = Foot(q); LI = Li(q); R = RES[f] = {}; P(f"\n===== {f}"); r_ = LI.L["Rl"][LI.ii]; sg = np.sqrt(np.diag(LI.C))[LI.ii]
    g = LI.grade(0.30, np.zeros(28)); c = abs(g["chi2"] - (74.0, 58.7)[q]) < 0.1; P(f"  cross-check of this lane's Li et al. path, law alone: chi2 {g['chi2']:.2f}; SYN1 (a21e3783b4) {(74.0, 58.7)[q]} -> {'PASS' if c else 'FAIL'}"); R["law_check"] = [g["chi2"], bool(c)]
    for dex in (0.30, 0.15):
        J = Joint(F, dex); li = LI.lin(dex); th = np.array(M[f]["joint"][str(dex)]["th"]); res = ((LI.d - li[0] - li[1] @ th)[LI.ii] / sg); a = solve(J, li, "L", X); b = solve(J, li, "KRL", X); g = LI.grade(dex, a[1]); pull = ((LI.d - li[0] - li[1] @ a[1])[LI.ii] / sg)
        P(f"  {dex:.2f} dex: Li et al. alone, any profile of the class (5.41 M_b): chi2 {a[2]['L'] + LL:.1f}, p {g['p']:.2g}, ratio {g['ratio']:.3f} (then KRR {a[2]['K'] + LK:.1f}, RAW11 {a[2]['R'] + LR:.1f}); all three at once: largest excess {b[0]:+.1f} (KRR {b[2]['K']:+.1f}, RAW11 {b[2]['R']:+.1f}, Li {b[2]['L']:+.1f})")
        P("     (data - model)/error, Li et al., at " + " ".join(f"{x:.2f}" for x in r_) + " Mpc"); P("       joint profile:    " + " ".join(f"{x:+.1f}" for x in res)); P("       Li's own best:    " + " ".join(f"{x:+.1f}" for x in pull)); R[str(dex)] = dict(li_alone=a[2], li_alone_grade=g, all3=[b[0], b[2]], pull_joint=res.tolist(), pull_li=pull.tolist(), R=r_.tolist())
        o = {}
        for s in (3, 5.41, 8, 12, 16, 24, 32, 45, 60): v = solve(J, li, "KR", s, exact=True); o[s] = v[0]
        R[str(dex)]["exact"] = o; P("     whole amount s M_b inside r_ta for every mass (nothing held back): largest excess of the two stacks at s = " + ", ".join(f"{s:g}: {v:+.1f}" for s, v in o.items()))
json.dump(RES, open(os.path.join(HERE, "nwt29_posthoc.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "nwt29_posthoc.out"), "w").write("\n".join(OUT) + "\n")
