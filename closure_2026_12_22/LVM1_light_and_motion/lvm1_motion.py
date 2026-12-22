#!/usr/bin/env python3
"""LVM1 step 1 (FROZEN_CRITERIA.md, 91c33e47a7): the motion side. N that the companions' speeds give, 200 draws, from RBS1's own pairs and code. nice -n 10 python3 -W ignore -B lvm1_motion.py -> _external_data/lvm1/motion.npz (outside git), lvm1_motion.out"""
import os, sys, json; sys.dont_write_bytecode = True; HERE_ = os.path.dirname(os.path.abspath(__file__)); REPO_ = os.path.dirname(os.path.dirname(HERE_)); sys.path.insert(0, os.path.join(REPO_, "closure_2026_12_22", "RBS1_red_blue_satellite_speeds")); from rbs1_shape import *; X_ = os.path.join(REPO_, "_external_data", "lvm1"); LG = []
def Q(s): print(s, flush=True); LG.append(s)
NS_ = np.exp(np.linspace(np.log(.25), np.log(16), 13))
def one(a):
    """N on both footings for one draw: s, ring counts, single slope or measured profile, beta, factor on s^2"""
    s, n, R, lm, w, single, beta = a; npf = nprof(n, ED, single); il = np.clip(np.searchsorted(.5 * (LMs[1:] + LMs[:-1]), lm), 0, 3); o = []
    for f in ("canonical", "alt"):
        sl = []
        for x in NS_:
            v = np.zeros(len(R))
            for t in range(4): q = il == t; v[q] = np.interp(np.log(R[q]), np.log(SX), slos(a_law(x * 10 ** LMs[t], 0., A0[f]), npf, beta)) / Vh(LMs[t], "canonical")
            sl.append(np.sqrt(np.average(v ** 2, weights=w)))
        o.append(float(np.exp(np.interp(np.log(s), np.log(sl), np.log(NS_)))))
    return o
if __name__ == "__main__":
    c, p = load(), table(); pool = Pool(4); out = {}; nb = 200; Q("LVM1 motion side: star masses N that the companions' speeds need under the law (canonical / alt). kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    for smp, a in (("lone", {}), ("brightest", dict(lone=False))):
        S = sample(c, p, R=(30., 450.), **a); S["rg"] = ED; M = draws(S, nb, np.random.default_rng(11)); CW = np.array([cellw(S, m) for m in M]); nh = np.bincount(S["i"], minlength=len(S["ok"])); rk = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); has = nh > 0; h = p["h"]
        out[f"{smp}|host"] = h[has]; out[f"{smp}|red"] = S["red"][has]; out[f"{smp}|w"] = CW[0][has]; out[f"{smp}|lm"] = S["lm"][has]
        for q, sel in (("red", S["red"][S["i"]]), ("blue", ~S["red"][S["i"]])):
            i, R, dv, r = S["i"][sel], S["R"][sel], S["dv"][sel], rk[sel]; lm = S["lm"][i]; V = Vh(lm, "canonical"); k = R < 300; qm = float(np.average(10 ** S["dl"][sel], weights=CW[0][i] / nh[i]))
            for var, single, beta, tb, pw in ((("main", False, 0., False, False), ("one number slope", True, 0., False, False), ("beta -0.25", False, -.25, False, False), ("beta +0.25", False, .25, False, False), ("two-body force", False, 0., True, False), ("pairs weighted", False, 0., False, True)) if smp == "lone" else (("main", False, 0., False, False),)):
                w = CW[:, i] / (1 if pw else nh[i]); w = w * (len(i) / w.sum(1, keepdims=True)); s, _ = fit(dv[k] / V[k], V[k], 2000., w[:, k], np.clip(np.searchsorted(RG, R[k], side="right") - 1, 0, 3), 4); n = np.zeros((nb + 1, 10))
                for t in range(10): u = r == t; _, f = fit(dv[u] / V[u], V[u], 2000., w[:, u], np.zeros(u.sum(), int), 1); n[:, t] = w[:, u].sum(1) * (1 - f[:, 0])
                s = s / np.sqrt(twobody(qm)) if tb else s; N = np.array(pool.map(one, [(s[b], n[b], R[k], lm[k], w[0, k], single, beta) for b in range(nb + 1)], chunksize=5)); out[f"{smp}|{var}|{q}"] = N; g = lambda v: f"{v[0]:.2f} [{np.percentile(v[1:], 2.5):.2f}, {np.percentile(v[1:], 97.5):.2f}]"; Q(f"{smp}, {q}, {var}: N {g(N[:, 0])} / {g(N[:, 1])}")
    np.savez(os.path.join(X_, "motion.npz"), **out); open(os.path.join(HERE_, "lvm1_motion.out"), "w").write("\n".join(LG) + "\n")
