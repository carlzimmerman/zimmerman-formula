#!/usr/bin/env python3
"""TGC1 test A1: if gas denser than n_t feeds the law, all gas does before the redshift z_t at which the mean gas density was n_t. How late may that end? FROZEN_CRITERIA.md section 3.
    nice -n 10 python3 -W ignore -B tgc1_growth.py -> tgc1_growth.out, .json      (NP box solves side by side, default 5)
Solver, web and spectrum: OVL1's ovl1_growth.py, library part executed read-only. Range term n 2, xi 1000. Two fluids from z 1000, gas smooth at first; the law acts on gas (share 1 / 6.41, contrast lagging) before z_t and not after. Lines T4: total matter 2 per cent (k 0.05, 0.2; z 2, today), gas 5 per cent (k 3, z 3).
Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, math, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); OVL = os.path.join(HERE, "..", "OVL1_count_once"); sys.argv = [sys.argv[0]]; sys.dont_write_bytecode = True; sys.path.insert(0, OVL)
import numpy as np; from scipy.integrate import solve_ivp; import multiprocessing as mp
s = open(os.path.join(OVL, "ovl1_growth.py")).read(); G = {"__file__": os.path.join(OVL, "ovl1_growth.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P(f"OVL1 growth')], "ovl1_growth.py", "exec"), G)
Box, web, D, E2, CG, K0, A0, Om, fb, long_rms = (G[k] for k in ("Box", "web", "D", "E2", "CG", "K0", "A0", "Om", "fb", "long_rms")); OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
ZT = (100.0, 60.0, 40.0, 30.0, 25.0, 20.0, 15.0, 12.0, 10.0, 8.0, 7.0, 6.0, 5.0, 4.2, 3.0, 2.0, 1.0, 0.5, 0.0); BX = {"long": (32, 260.0, (0.05, 0.2)), "short": (32, 16.0, (1.0, 3.0))}
def two(T=None, zt=None):
    """(gas, d gas, cold, d cold) from z 1000 against ln a; T(ln a) -> pulls on gas and cold over Newton's, used before z_t"""
    def rhs(t, y):
        a = math.exp(t); o = Om / a ** 3 / E2(a); tot = fb * y[0] + (1 - fb) * y[2]; fr = 2 - 1.5 * o; b, c = T(t) if T and 1 / a - 1 > zt else (1.0, 1.0); return [y[1], 1.5 * o * b * tot - fr * y[1], y[3], 1.5 * o * c * tot - fr * y[3]]
    return solve_ivp(rhs, (math.log(1 / 1001), 0), [0, 0, 1, 1], rtol=1e-9, atol=1e-12, max_step=0.02, dense_output=True).sol
STD = two()
def job(q):
    f, bn, z = q; n, L, ks = BX[bn]; bx = Box(n, L); a = 1 / (1 + z); w = web(bx, 11) * D(a) * CG / A0[f] / a ** 2; y = STD(math.log(a)); r = y[0] / y[2]; v = np.random.default_rng(12).normal(size=3); v *= long_rms(2 * math.pi / L) / A0[f] / np.linalg.norm(v)
    Yh, Eh, o = bx.solve(w, fb * r / (fb * r + 1 - fb) * w, 1000.0 * K0 ** 2 * E2(a) * a * a, ext=v * D(a) / a ** 2 if bn == "short" else (0, 0, 0), maxit=1500, ks=ks); return q, {k: bx.T(Yh, Eh, w, k) for k in ks}, o
if __name__ == "__main__":
    P("TGC1 A1, growth if gas denser than n_t feeds the law. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); JOB = [(f, bn, z) for f in A0 for bn in BX for z in ZT]
    with mp.get_context("fork").Pool(int(os.environ.get("NP", "5"))) as p: ANS = p.map(job, JOB, chunksize=1)
    TAB = {}; GAS0 = Om * fb * 3 * (67.4e3 / 3.0856775814913673e22) ** 2 / (8 * math.pi * 6.6743e-11) / 1.67262192e-27 * 1e-6
    for (f, bn, z), t, o in ANS:
        for k, v in t.items(): TAB[f, k, z] = v
        if bn == "long" or z in (30.0, 10.0, 5.0, 3.0): P(f"[{f}] {bn:5s} z {z:5.1f}: pull on gas over Newton's " + ", ".join(f"k {k} {v[0]:.3f}" for k, v in t.items()) + f"; law open in {100 * o['law']:.0f} per cent of space; rms cold pull {o['y']:.3f} a0; {o['it']} steps, change {o['res']:.0e}")
    ln = [math.log(1 / (1 + z)) for z in ZT]; R = {}
    def run(f, k, zt): return two(lambda t: (np.interp(t, ln, [TAB[f, k, z][0] for z in ZT]), np.interp(t, ln, [TAB[f, k, z][1] for z in ZT])), zt)
    pc = lambda y, z, i=None: 100 * (float((fb * y(-math.log(1 + z))[0] + (1 - fb) * y(-math.log(1 + z))[2]) / (fb * STD(-math.log(1 + z))[0] + (1 - fb) * STD(-math.log(1 + z))[2]) if i is None else y(-math.log(1 + z))[i] / STD(-math.log(1 + z))[i]) - 1)
    n1 = {}
    for f in A0:
        n1[f] = None
        for zt in (30, 20, 15, 10, 7, 5, 0):
            y = {k: run(f, k, zt) for k in (0.05, 0.2, 3.0)}; tot = max(abs(pc(y[k], z)) for k in (0.05, 0.2) for z in (2, 0)); gas = pc(y[3.0], 3, 0); ok = tot < 2 and abs(gas) < 5; R[f"{f}|{zt}"] = dict(total=tot, gas=gas, ok=ok, n=GAS0 * (1 + zt) ** 3)
            P(f"[{f}] law on for all gas until z {zt:2d} (n_t {GAS0 * (1 + zt) ** 3:.1e} per cm^3): total matter at most {tot:.3f} per cent (line 2), gas k 3 z 3 {gas:+.2f} (line 5): {'meets' if ok else 'FAILS'}")
            if ok and zt: n1[f] = GAS0 * (1 + zt) ** 3
        P(f"[{f}] n1 = {n1[f] and round(n1[f], 6)} per cm^3")
    check("K3", all(abs(pc(two(lambda t: (1.0, 1.0), 0), z, 0)) < 0.1 for z in (3, 0)) and all(R[f"{f}|0"]["gas"] > 5 for f in A0), "law off: standard growth; law on throughout: gas at k 3, z 3 " + ", ".join(f"{f} {R[f'{f}|0']['gas']:+.0f} per cent" for f in A0))
    P(f"\nchecks failed: {BAD}"); json.dump(dict(n1=n1, runs=R, table={f"{f}|{k}|{z}": v for (f, k, z), v in TAB.items()}, gas0=GAS0), open(os.path.join(HERE, "tgc1_growth.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "tgc1_growth.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
