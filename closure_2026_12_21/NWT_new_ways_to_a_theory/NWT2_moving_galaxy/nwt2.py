#!/usr/bin/env python3
"""NWT2: does form B's law survive for a galaxy that moves through its surroundings? Rules in CANDIDATES.md (f2dfe2d6ff).
python3 -B nwt2.py [--mutate]   -> nwt2.out/.json or nwt2_MUTATE.out/.json.  kappa = 1/2, 5.41 FITTED. Footings never pooled."""
import json, math, sys, warnings
import numpy as np
from multiprocessing import Pool
from scipy.integrate import solve_ivp
import nwt2_flow as F
warnings.filterwarnings("ignore", message=".*encountered in matmul")            # spurious Accelerate flags; results are checked finite
MUT = "--mutate" in sys.argv; TAG = "nwt2_MUTATE" if MUT else "nwt2"
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
SP = json.load(open("nwt2_speeds.json")); MS = (9.5, 10.75, 11.3); FT = ("canonical", "alt")
GRID = [0, 50, 100, 150, 230, 300, 450, 600]
def sp(lm, key, i): return round(SP["rows"][str(lm)][key][i], 1)
LOC = {m: (sp(m, "S-LOC n=2", 1), sp(m, "S-LOC n=2", 2), sp(m, "S-LOC n=3", 2)) for m in MS}
CMB = {m: (sp(m, "S-CMB", 1), sp(m, "S-CMB", 2)) for m in MS}
def prof(m):
    d = SP["rows"][str(m)]; q = np.array(d["profile_q_over_RL"]); p = np.array(d["profile"])/d["S-LOC n=2"][0]
    return q, np.where(q < .8, -p, p)
def job(j):
    k, a, kw = j
    return (F.held_run(*a, **kw) if k == "H" else F.assembly(a[0], a[1], prof(a[0]), **kw))
def ka3():
    """a cold stream past a point mass, far outside R_A, against KFR1 L4"""
    GM, w = 0.5, 1.0; worst = {}                                             # units R_A = 2GM/w^2 = 1
    for b in (20., 60., 200.):
        worst[b] = 0.
        s = solve_ivp(lambda t, y: [y[2], y[3], -GM*y[0]/np.hypot(*y[:2])**3, -GM*y[1]/np.hypot(*y[:2])**3], (0, 4e6+3*b), [b, -4e6, 0, w], rtol=1e-11, atol=1e-13, dense_output=True)
        for zt in (-b, 0., b, 2*b):
            y = s.sol(4e6+zt); r = np.hypot(y[0], y[1]); pr = np.array([-(GM/(w*y[0]))*(1+y[1]/r), GM/(w*r)])
            worst[b] = max(worst[b], float(np.abs(np.array([y[2], y[3]-w])/pr-1).max()))
    return worst
def main():
    jobs = {}
    for f in FT:
        for m in MS:
            V = sorted(set(GRID) | set(LOC[m]) | set(CMB[m]))
            for w in V: jobs["H", f, m, w, 10] = ("H", (m, f, w, 10), {})
            for w in V[1:]: jobs["HW", f, m, w, 10] = ("H", (m, f, w, 10, "wind"), {})
            for d in (0, 100):
                for w in (0, LOC[m][1], 600): jobs["H", f, m, w, d] = ("H", (m, f, w, d), {})
            jobs["STAT", f, m] = ("H", (m, f, 0, -1), dict(mode="law" if MUT else "dust"))
            jobs["STAT2", f, m] = ("H", (m, f, 0, -1), dict(mode="law" if MUT else "dust", fine=2))
        jobs["CONV", f, 10.75] = ("H", (10.75, f, LOC[10.75][1], 10), dict(nr=600, nmu=32, NR=300, fine=2))
        jobs["CONV", f, 11.3] = ("H", (11.3, f, 600, 10), dict(nr=600, nmu=32, NR=300, fine=2))
    for m in (() if MUT else MS):
        for w in (0, LOC[m][0], LOC[m][1], 230, CMB[m][0]):
            for rc in (1.0, 0.4, 1e-6): jobs["D", m, w, rc] = ("D", (m, w), dict(rcf=rc))
        jobs["DU", m, LOC[m][1]] = ("D", (m, LOC[m][1]), dict(profile="DU"))
    keys = list(jobs)
    with Pool(3) as p: R = dict(zip(keys, p.map(job, [jobs[k] for k in keys], chunksize=1)))
    res = dict(lane="NWT2", mutate=MUT, words={}, runs={"|".join(map(str, k)): v for k, v in R.items()})
    P(f"NWT2{' MUTATE (S-CMB speeds, wind start, KA1 with the held force)' if MUT else ''}: {len(keys)} runs")
    P("\n1. Bernoulli and linear readings (footing-free): capture radius 2GM/w^2 in kpc, baryons alone / with the galaxy's own share (6.41 M_b)")
    for m in MS:
        for nm, w in (("S-LOC median", LOC[m][0]), ("S-LOC p84", LOC[m][1]), ("S-LOC n=3 p84", LOC[m][2]), ("S-CMB median", CMB[m][0]), ("S-CMB p84", CMB[m][1])):
            ra = 2*F.G*10**m/w**2; P(f"  log M_b {m:5} {nm:14s} {w:6.1f} km/s: {ra:9.1f} / {6.41*ra:9.1f}   (R_3 {F.R3[m]})")
    k3 = ka3(); P("  KA3 cold stream past a point mass against KFR1 L4, worst relative difference at impact 20 / 60 / 200 R_A: " + " / ".join(f"{x:.4f}" for x in k3.values()) + f" -> {'PASS' if max(k3[60.], k3[200.]) <= .05 and k3[200.] < k3[60.] < k3[20.] else 'FAIL'} (graded at 60 and 200, DEPARTURES D2)")
    ratio = {}
    for f in FT:                                                              # holding force left at mu_K = 1e9 per Mpc: Xi = -K rho/mu_K^2
        Mb, a, a0 = 10**10.75, .695*F.RD[10.75], F.A0[f]; r = np.geomspace(9, 11, 401); rho = np.gradient(F.Mph(r, Mb, a, a0), r)/(4*math.pi*r*r)
        gx = np.gradient(4*math.pi*F.G*rho/1e6**2, r)[200]; ratio[f] = abs(float(gx/F.law_g(F.gN(r[200], Mb, a), a0)))
    P("  Holding force the action has left at mu_K = 1e9 per Mpc over the galaxy's pull, 10 kpc, log M_b 10.75: " + " / ".join(f"{x:.1e}" for x in ratio.values()))
    P("\n2. KA1: the law's halo at rest around a galaxy at rest, " + ("held force (MUTATE)" if MUT else "ADOPTED stiffness (no holding force)") + ": extra pull / law at 10, 30, 100 kpc after 10 Gyr")
    ka1 = {}
    for f in FT:
        ok = True
        for m in MS:
            a, b = R["STAT", f, m], R["STAT2", f, m]; ok &= max(abs(x-1) for x in b["b_halo"]) <= .1
            P(f"  {f:9s} {m:5}: " + " ".join(f"{x:.3f}" for x in a["b_halo"]) + "  | step/2 " + " ".join(f"{x:.3f}" for x in b["b_halo"]) + f" | first off by 10 % at {b['t_off10']} Gyr")
        ka1[f] = ok; P(f"  {f}: KA1 {'PASS' if ok else 'FAIL'}")
    P("\n3. Model H (the law held; what rule 6 asserts). b = extra pull inside r over the static law; halo's own charge / all charge; d = 10")
    ka2 = {}; bt = {}
    for f in FT:
        ka2[f] = all(abs(x-1) <= .05 for m in MS for x in R["H", f, m, 0, 0]["b_halo"])
        P(f"  {f}: KA2 (w = 0, d = 0, own halo within 5 %): {'PASS' if ka2[f] else 'FAIL'}  " + "; ".join(" ".join(f"{x:.3f}" for x in R["H", f, m, 0, 0]["b_halo"]) for m in MS))
        for st in ("H", "HW"):
            P(f"  {f}, start: " + ("halo moves with the galaxy" if st == "H" else "wind already blowing through the halo (XFI1's start)"))
            for m in MS:
                for k in sorted(k for k in R if k[0] == st and k[1] == f and k[2] == m and k[4] == 10):
                    r = R[k]; P(f"    {m:5} w {k[3]:6}: " + " ".join(f"{x:.3f}" for x in r["b_halo"]) + "  / " + " ".join(f"{x:.3f}" for x in r["b_total"]) + f"   halo kept {r['kept']:.3f}, offset {r['offset']:+.2f} kpc")
        for d in (0, 100): P(f"    clock density 1 + {d}: " + "; ".join(f"{m} w {w}: " + " ".join(f"{x:.2f}" for x in R["H", f, m, w, d]["b_halo"]) for m in MS for w in (0, LOC[m][1], 600)))
        for m, w in ((10.75, LOC[10.75][1]), (11.3, 600)):
            c = R["CONV", f, m]; o = R["H", f, m, w, 10]; P(f"    finer grid, elements, step ({m}, {w}): " + " ".join(f"{x:.3f}" for x in c["b_halo"]) + " against " + " ".join(f"{x:.3f}" for x in o["b_halo"]))
    P("\n  Sticky estimate: ram pressure rho w^2 of the clock at d = 10 over the halo's restoring pull Sigma g_N at R_3 (kept if << 1)")
    for f in FT:
        for m in MS:
            Mb = 10**m; a = .695*F.RD[m]; r = F.R3[m]; res_ = F.Mph(r, Mb, a, F.A0[f])/(4*math.pi*r*r)*F.gN(r, Mb, a)
            P(f"    {f:9s} {m:5}: " + ", ".join(f"{w:.0f} km/s {11*F.QBG*w*w/res_:.3f}" for w in (LOC[m][1], CMB[m][0], CMB[m][1])))
    P("\n4. Model D-form (adopted stiffness, assembly from z = 30): charge inside 10, 30, 100 kpc, R_3 over the w = 0 run; three choices of the multipole cut")
    dform = {}
    for m in (() if MUT else MS):
        spread = []
        for w in (0, LOC[m][0], LOC[m][1], 230, CMB[m][0]):
            row = []
            for rc in (1.0, 0.4, 1e-6):
                r, z = R["D", m, w, rc], R["D", m, 0, rc]; row.append([r[k]/z[k] for k in ("M10", "M30", "M100", "M_R3")])
            dform[m, w] = row; P(f"  {m:5} w {w:6}: " + " | ".join(" ".join(f"{x:.2f}" for x in q) for q in row))
            if w in LOC[m][:2]: spread += [max(q[i] for q in row)/min(q[i] for q in row) for i in range(3)]
        r = R["DU", m, LOC[m][1]]; P(f"  {m:5} uniform drift {LOC[m][1]}: " + " ".join(f"{r[k]/R['D', m, 0, 1.0][k]:.3f}" for k in ("M10", "M30", "M100", "M_R3")))
        z0 = [R["D", m, 0, rc]["M_R3"]/(F.X*10**m) for rc in (1.0, .4, 1e-6)]; P(f"        w = 0, charge inside R_3 over the share 5.41 M_b: " + " ".join(f"{x:.2f}" for x in z0) + f"; largest spread between cuts at S-LOC speeds {max(spread):.2f} x")
        dform["spread", m] = max(spread)
    dconv = (not MUT) and max(dform["spread", m] for m in MS) <= 1.1
    P("  not run in MUTATE" if MUT else f"  D-form agreement between cuts within 10 %: {'PASS' if dconv else 'FAIL, so it cannot support a KEPT or LOST word'}")
    P("\n5. Words")
    st = "HW" if MUT else "H"; SPD = CMB if MUT else LOC
    def hword(f, S, st):
        b = lambda m, w: [x/y for x, y in zip(R[st, f, m, w, 10]["b_total"], R["H", f, m, 0, 10]["b_total"])]
        if all(all(x >= .9 for x in b(m, S[m][1])) for m in MS): return "LAW KEPT"
        if all(b(m, S[m][0])[1] < .5 for m in MS): return "LAW LOST"
        return "PARTLY"
    for f in FT:
        hl, hc = hword(f, LOC, "H"), hword(f, CMB, "H"); wl, wc = hword(f, LOC, "HW"), hword(f, CMB, "HW")
        rule = hword(f, SPD, st) if MUT else (hl if dconv else "NOT EARNED (D-form not converged)")
        word = rule if ka1[f] else "NOT EVALUABLE"
        res["words"][f] = dict(lane=word, KA1=ka1[f], KA2=ka2[f], rule=rule, H_local=hl, H_cmb=hc, HW_local=wl, HW_cmb=wc)
        P(f"  {f}: LANE WORD {word}. Rule word {rule}. Held halo alone: moves with the galaxy, S-LOC {hl}, S-CMB {hc}; wind through it from the start, S-LOC {wl}, S-CMB {wc}")
    res["KA3"] = k3; res["dform_converged"] = dconv
    changed = any(res["words"][f]["lane"] != "NOT EVALUABLE" for f in FT)
    if MUT: P(f"  MUTATE {'bites: the word changes' if changed else 'DOES NOT BITE'}")
    json.dump(res, open(TAG+".json", "w"), indent=0, default=float); open(TAG+".out", "w").write("\n".join(OUT)+"\n")
    return 1 if MUT else 0
if __name__ == "__main__": sys.exit(main())
