#!/usr/bin/env python3
"""ENV1 section 8: the lens rows of NWT31R and BRC4 with the simulated surroundings multiplied by the measured A (A_in inside 1 Mpc, A_out for what lies beyond). Their programs are imported read only; only the surroundings they look up are replaced in memory. Runs only after env1_real.out is written. With ENV1_FIRST=1 it takes the first run's A (env1_lens_first.out), else ADDENDUM_A1's (env1_lens_A1.out).
nice -n 10 python3 -W ignore -B env1_lens.py nwt I | brc I (I = 0..3: measured, minus one error, plus one error, as simulated) | report. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. KRR rows carry A only as an assumption."""
import os, sys, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); FIRST = bool(os.environ.get("ENV1_FIRST")); CA = os.path.join(HERE, "cache" if FIRST else "cache_A1"); R31 = os.path.join(UP, "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT31R_blind_review"); mode, k = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 0; sys.argv = sys.argv[:1]
M = json.load(open(os.path.join(HERE, "env1_real.json" if FIRST else "env1_real_A1.json")))["MAIN"]; SETS = [(M["in"]["A"] + s * M["in"]["e"], M["out"]["A"] + s * M["out"]["e"]) for s in (0, -1, 1)] + [(1., 1.)]; NAMES = ("measured A", "A less one error", "A plus one error", "as simulated"); FT = ("canonical", "alt")
def scale(m, r, A): """enclosed excess mass m at radii r (Mpc): A_in inside 1 Mpc, A_out for what is added beyond"""; m1 = np.interp(0., np.log(r), m); return np.where(r <= 1, A[0] * m, A[0] * m1 + A[1] * (m - m1))
def patch(L, A):
    e3, rp = L.env3, L.RP; grid = np.geomspace(1e-3, 1e2, 4000); L.env3 = lambda sel, lg, r: np.interp(np.log(np.maximum(r, 1e-9) / 1e3), np.log(grid), scale(e3(sel, lg, grid * 1e3), grid, A)) if A != (1., 1.) else e3(sel, lg, r)
    def env2(sel, wt):                                                             # NWT31R's env2 with the scaled mass; checked against theirs at A = 1
        o = np.zeros(len(L.RC)); W = 0.
        for b in range(L.NBN):
            if wt[b] <= 0: continue
            n = sum(E[f"nh_{sel}_{b}"][h] for E in L.EN for h in (0, 1)); m = sum(E[f"M2h_{sel}_{b}"][h] - E[f"nh_{sel}_{b}"][h] * E["sb"] * np.pi * L.RC ** 2 + L.KAP * (E[f"M2l_{sel}_{b}"][h] - E[f"nh_{sel}_{b}"][h] * E["sbl"] * np.pi * L.RC ** 2) for E in L.EN for h in (0, 1))
            if n > 30: o += wt[b] * m / n; W += wt[b]
        o = scale(o / W, rp, A); return (o / (np.pi * rp ** 2) - np.gradient(o, np.log(rp)) / (2 * np.pi * rp ** 2)) / 1e12
    if A == (1., 1.): assert np.allclose(env2("li", L.WLI), L.env2("li", L.WLI))
    L.SLI["mock"] = L.lin(env2("li", L.WLI), L.L.R); L.SKI["mock"] = np.concatenate([L.lin(env2("kids", w), L.RK) for w in L.WKI])
def nwt(i):
    sys.path.insert(0, R31); import step3lib as L; patch(L, SETS[i]); o = {}
    for p, (arm, f) in enumerate((("max", "canonical"), ("max", "alt"), ("bc", "canonical"))):
        for sc in (False, True):
            J = json.load(open(os.path.join(R31, "cache", f"step3_{p}{'s' if sc else ''}.json")))
            for env in ("mock", "mock3"):
                for T in J[f"soft|{env}"]:
                    s, cf, d, K0, L0, xc, gr = T
                    if d <= .066 and abs(xc) <= .05 and abs(gr) <= .107:
                        K, l = L.krr(arm, f, "soft", env, s, cf, scat=sc), L.li(arm, f, "soft", env, s, cf, scat=sc, z=.19)
                        if i == 3: assert abs(K / K0 - 1) < 1e-6 and abs(l / L0 - 1) < 1e-6, (K, K0, l, L0)
                        o.setdefault(f"{arm}|{f}|{env}|{int(sc)}", []).append((s, cf, d, K, l))
    json.dump(o, open(os.path.join(CA, f"lens_nwt_{i}.json"), "w")); print("nwt", i, "done")
def brc(i):
    sys.path.insert(0, os.path.join(UP, "BRC_balls_round_centres", "BRC4_lenses_hot")); import brc4_grade as B; patch(B.L, SETS[i]); o = {}
    for sc in (False, True):
        for f in FT:
            for n, w in (("no law", None), ("sigma 0.02", B.Opt(sig=.02, t1=False)), ("sigma 0.03", B.Opt(sig=.03, t1=False)), ("sigma 0.05", B.Opt(t1=False))):
                t = B.table(f, w, edge="soft", scat=sc); o[f"{n}|{f}|{int(sc)}"] = (B.krr(t, f, t_lens=B.table(f, w, edge="soft", env="kids3", scat=sc)), B.li(B.table(f, w, edge="soft", env="li3", scat=sc)))
    if i == 3:
        J = json.load(open(os.path.join(UP, "BRC_balls_round_centres", "BRC4_lenses_hot", "brc4_surround.json")))
        for key, v in o.items():
            n, f, sc = key.split("|")
            if sc == "0": assert np.allclose(v, J[f"{f}|{n}|1.0"], rtol=1e-6), (key, v, J[f"{f}|{n}|1.0"])
    json.dump(o, open(os.path.join(CA, f"lens_brc_{i}.json"), "w")); print("brc", i, "done")
def report():
    out = []; P = lambda t="": (print(t), out.append(t)); N, B = ([json.load(open(os.path.join(CA, f"lens_{x}_{i}.json"))) for i in range(4)] for x in ("nwt", "brc")); ok = lambda v: " ok" if v <= 30.58 else "   "
    P("ENV1 section 8. Surroundings times the measured company. Lines: Li et al. 30.58, KRR 73.68. The KRR lenses follow another rule; their rows carry A only as an assumption. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); P("sets: " + "; ".join(f"{n}: A_in {a[0]:.3f}, A_out {a[1]:.3f}" for n, a in zip(NAMES, SETS)))
    P("\nNWT31R, soft edge, best among the settings that pass discs, X-COP and groups: KRR | Li et al. (settings that pass Li)")
    def word(A, Bn):                                                              # NWT31's frozen lines, as in step3_report.py
        A, Bn = np.array(A), np.array(Bn); a_ = A[A[:, 4] <= 30.58]; b_ = Bn[Bn[:, 4] <= 30.58]
        if not len(a_): return "law arm passes no setting"
        a = a_[a_[:, 3].argmin()]; b = b_ if len(b_) else Bn; b = b[b[:, 3].argmin()]
        return "LAW NOT NEEDED" if len(b_) and ((b_[:, 3] < a[3] + 9) & (b_[:, 2] < 1.1 * a[2])).any() else "LAW NEEDED" if not len(b_) and (b[3] >= a[3] + 9 or b[2] >= 1.1 * a[2]) else "UNDECIDED"
    for env, en in (("mock", "surroundings on top"), ("mock3", "surroundings inside the rule, as round mass")):
        for sc in (0, 1):
            P(f"  {en}, {'with' if sc else 'no'} scatter in lump mass")
            for i in (3, 0, 1, 2):
                n = N[i][f"bc|canonical|{env}|{sc}"]; b = lambda T: f"{min(x[3] for x in T):5.0f} | {min(x[4] for x in T):5.1f}{ok(min(x[4] for x in T))} ({sum(x[4] <= 30.58 for x in T)} of {len(T)})"; P(f"    {NAMES[i]:17s} no law {b(n)}" + "".join(f"   larger of law and lump, {f} {b(N[i][f'max|{f}|{env}|{sc}'])} {word(N[i][f'max|{f}|{env}|{sc}'], n)}" for f in FT))
    P("\nBRC4, soft edge, surroundings inside the balls, T2 alone: KRR | Li et al.")
    for f in FT:
        for sc in (0, 1):
            P(f"  [{f}] {'with' if sc else 'no'} scatter in lump mass")
            for i in (3, 0, 1, 2): P(f"    {NAMES[i]:17s} " + "   ".join(f"{n} {B[i][f'{n}|{f}|{sc}'][0]:6.1f} | {B[i][f'{n}|{f}|{sc}'][1]:5.1f}{ok(B[i][f'{n}|{f}|{sc}'][1])}" for n in ("no law", "sigma 0.02", "sigma 0.03", "sigma 0.05")))
    open(os.path.join(HERE, "env1_lens_first.out" if FIRST else "env1_lens_A1.out"), "w").write("\n".join(out) + "\n")
{"nwt": lambda: nwt(k), "brc": lambda: brc(k), "report": report}[mode]()
