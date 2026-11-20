#!/usr/bin/env python3
"""NFS1 tasks 1-2: solver checks and controlled configurations (criteria FROZEN_CRITERIA.md + AMENDMENT_A1.md).
Run from this folder:  OMP_NUM_THREADS=4 python3 nfs1_run.py   -> parts/*.json, nfs1_run.out, nfs1_run.json
Each finished solve set is checkpointed in parts/; a rerun skips it. SIGTERM exits cleanly between solves.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Footings never pooled."""
import os, sys, json, time, math, signal, hashlib
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import nfs1_core as C

PARTS = os.path.join(HERE, "parts"); os.makedirs(PARTS, exist_ok=True)
OUT = []; T0 = time.time(); STOP = [False]
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def on_term(sig, frm):
    STOP[0] = True; P("SIGTERM received: will exit after the current solve")
signal.signal(signal.SIGTERM, on_term)
def check_stop():
    if STOP[0]:
        open(os.path.join(HERE, "nfs1_run.out"), "a").write("\n".join(OUT) + "\nSTOPPED (SIGTERM)\n"); sys.exit(0)
for f in ("FROZEN_CRITERIA.md", "AMENDMENT_A1.md", "AMENDMENT_A2.md"):
    P(f"{f} sha256 " + hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest())

FOOT = ("canonical", "alt"); ML = 8e10
UDIR = np.array([1.0, 2.0, 3.0]) / math.sqrt(14.0)
TOL = float(os.environ.get("NFS1_TOL", "1e-4"))

def rgrid(box): return np.exp(np.linspace(math.log(2 * box.h), math.log(0.42 * box.L), 400))
def Rgrid(box):
    lo = max(0.030, 3 * box.h); return np.exp(np.linspace(math.log(lo), math.log(3.0), 24))

def flux_of(box, sol, phase_pos=None, phase_w=None):
    S = box.shell_sums(sol["rho_eff_k"], phase_pos, phase_w); return box.flux_mass(S, rgrid(box))

def law_ds_point(R, M, a0):
    r = np.exp(np.linspace(math.log(R[0] / 3), math.log(3000.0), 3000))
    return C.delta_sigma(r, C.law_Mdyn(r, M, a0), R, frac_lo=0.9)

def config_positions(name):
    if name.startswith("C1_d"):
        d = float(name[4:]); return [tuple(d * UDIR)], [ML]
    if name.startswith("C2_N"):
        Nn, seed = name[4:].split("_s"); Nn = int(Nn); seed = int(seed)
        rg = np.random.default_rng(seed)
        u = rg.normal(size=(Nn, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        r = (1.0 + rg.random(Nn) * (27.0 - 1.0)) ** (1 / 3)                 # uniform in volume, 1-3 Mpc
        lm = 9.5 + 1.7 * rg.random(Nn)
        return [tuple(x) for x in u * r[:, None]], list(10 ** lm)
    raise ValueError(name)

def run_config(name, foot, L, N, mu_kind="law", tag="main"):
    key = f"{name}_{foot}_{tag}_{mu_kind}_L{L:g}_N{N}" + ("" if TOL == 1e-4 else f"_tol{TOL:g}")
    fn = os.path.join(PARTS, key + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    check_stop(); t = time.time()
    a0 = C.a0_mpc(foot); box = C.Box(L, N, a0, mu_kind); r = rgrid(box); R = Rgrid(box)
    pos, mass = config_positions(name)
    lone = box.solve([(0.0, 0.0, 0.0)], [ML], tol=TOL); Ml = flux_of(box, lone); del lone
    sol = box.solve([(0.0, 0.0, 0.0)] + pos, [ML] + mass, tol=TOL); Ms = flux_of(box, sol); it, res = sol["it"], sol["res"]; del sol
    Ma = np.zeros_like(r); its = []
    for p, m in zip(pos, mass):
        sj = box.solve([p], [m], tol=TOL); Ma += flux_of(box, sj); its.append((sj["it"], sj["res"])); del sj
    dists = [float(np.linalg.norm(p)) for p in pos]
    if mu_kind == "newton":
        Mbt = ML * C.gauss_frac_inside(r, 0, box.sigma); Mbl = Mbt.copy()
        for d, m in zip(dists, mass): Mbt = Mbt + m * C.gauss_frac_inside(r, d, box.sigma)
    else:
        Mbt, Mbl = C.bracket_b_M(r, ML, dists, mass, a0 if mu_kind == "law" else a0 / 2, box.sigma)
    ds = lambda M: C.delta_sigma(r, M, R)
    DSl = ds(Ml); sol_inc = ds(Ms) - DSl; a_inc = ds(Ma); b_inc = ds(Mbt) - ds(Mbl)
    lawR = law_ds_point(R, ML, a0)
    den = a_inc - b_inc
    s = np.where(np.abs(den) > 0.05 * (np.abs(a_inc) + np.abs(b_inc)), (sol_inc - b_inc) / np.where(den != 0, den, 1), np.nan)
    d = {k: float(np.mean(v / lawR)) for k, v in (("sol", sol_inc), ("a", a_inc), ("b", b_inc))}
    s_stack = (d["sol"] - d["b"]) / (d["a"] - d["b"]) if abs(d["a"] - d["b"]) > 1e-12 else float("nan")
    out = dict(key=key, name=name, foot=foot, L=L, N=N, h=box.h, mu=mu_kind, tol=TOL, R=R.tolist(),
               lone_grid_over_law=(DSl / lawR).tolist(), sol_inc=(sol_inc / lawR).tolist(), a_inc=(a_inc / lawR).tolist(),
               b_inc=(b_inc / lawR).tolist(), s=[None if not np.isfinite(x) else float(x) for x in s], d=d, s_stack=s_stack,
               it=it, res=res, its_alone=its, dists=dists, masses=list(map(float, mass)),
               r=r.tolist(), M_lone=Ml.tolist(), M_sol=Ms.tolist(), M_a=Ma.tolist(), M_bt=Mbt.tolist(), M_bl=Mbl.tolist(),
               wall=time.time() - t)
    json.dump(out, open(fn, "w"))
    return out

def sc_single(foot, L, N, mu_kind):
    key = f"SC1_{foot}_{mu_kind}_L{L:g}_N{N}"; fn = os.path.join(PARTS, key + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    check_stop(); t = time.time()
    a0 = C.a0_mpc(foot); box = C.Box(L, N, a0, mu_kind); r = rgrid(box); R = Rgrid(box)
    sol = box.solve([(0.0, 0.0, 0.0)], [ML], tol=TOL); M = flux_of(box, sol); it, res = sol["it"], sol["res"]; del sol
    Mex = C.law_Mdyn(r, ML * C.gauss_frac_inside(r, 0, box.sigma), a0)
    w = (r >= 3 * box.h) & (r <= L / 4)
    dev_M = float(np.max(np.abs(M[w] / Mex[w] - 1)))
    # exact projected law of the same Gaussian source (infinite halo)
    rr = np.exp(np.linspace(math.log(r[0]), math.log(3000.0), 4000))
    DSex = C.delta_sigma(rr, C.law_Mdyn(rr, ML * C.gauss_frac_inside(rr, 0, box.sigma), a0), R, frac_lo=0.9)
    DSg = C.delta_sigma(r, M, R)
    wR = R <= L / 8
    dev_D = float(np.max(np.abs(DSg[wR] / DSex[wR] - 1)))
    out = dict(key=key, dev_M=dev_M, dev_DS=dev_D, it=it, res=res, r_window=[3 * box.h, L / 4], R_window=[float(R[0]), L / 8],
               ratio_M=[(float(a), float(b)) for a, b in zip(r[w][::20], (M[w] / Mex[w])[::20])],
               ratio_DS=[(float(a), float(b)) for a, b in zip(R, DSg / DSex)], wall=time.time() - t)
    json.dump(out, open(fn, "w")); return out

def sc_pair(foot, L, N):
    key = f"SC2_{foot}_L{L:g}_N{N}"; fn = os.path.join(PARTS, key + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    check_stop(); t = time.time()
    a0 = C.a0_mpc(foot); box = C.Box(L, N, a0); r = rgrid(box)
    p = 0.1 * UDIR
    sol = box.solve([tuple(p), tuple(-p)], [ML, ML], tol=TOL); M = flux_of(box, sol); it, res = sol["it"], sol["res"]; del sol
    w = (r >= 0.8) & (r <= 1.6)
    halo = M[w] - 2 * ML; tot = C.law_Mdyn(r[w], 2 * ML, a0) - 2 * ML; lin = 2 * (C.law_Mdyn(r[w], ML, a0) - ML)
    out = dict(key=key, dev_total=float(np.max(np.abs(halo / tot - 1))), dev_linear_min=float(np.min(np.abs(halo / lin - 1))),
               halo_over_total=[float(x) for x in (halo / tot)[::10]], halo_over_linear=[float(x) for x in (halo / lin)[::10]],
               it=it, res=res, wall=time.time() - t)
    json.dump(out, open(fn, "w")); return out

if __name__ == "__main__":
    RES = {}
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    if stage in ("all", "checks"):
        t = time.time(); P("\n== SOLVER CHECKS (main grid L 8, N 256)")
        for f in FOOT:
            o = sc_single(f, 8.0, 256, "law"); ok = o["dev_M"] < 0.03 and o["dev_DS"] < 0.05
            P(f"  SC1 {f}: max|M/M_law - 1| {o['dev_M']:.4f} (r {o['r_window'][0]:.3f}-{o['r_window'][1]:.1f} Mpc), "
              f"max|DS/DS_law - 1| {o['dev_DS']:.4f} (R to {o['R_window'][1]:.1f})  it {o['it']} res {o['res']:.1e}  -> {'PASS' if ok else 'FAIL'}")
            P("     M ratio samples (r, ratio): " + " ".join(f"({a:.2f},{b:.3f})" for a, b in o["ratio_M"]))
            P("     DS ratio (R, ratio): " + " ".join(f"({a:.3f},{b:.3f})" for a, b in o["ratio_DS"][::3]))
            RES[f"SC1_{f}"] = dict(o, passed=ok)
            o = sc_single(f, 8.0, 256, "wrong"); fail = not (o["dev_M"] < 0.03 and o["dev_DS"] < 0.05)
            P(f"  SC4 {f} wrong mu 2x/(1+2x): dev_M {o['dev_M']:.4f}, dev_DS {o['dev_DS']:.4f} -> {'FAILS SC1 as required' if fail else 'PASSES SC1 (arm FAILS)'}")
            RES[f"SC4_{f}"] = dict(o, arm_ok=fail)
            o = sc_pair(f, 8.0, 256); ok = o["dev_total"] < 0.05 and o["dev_linear_min"] > 0.05
            P(f"  SC2 {f}: pair 0.2 Mpc, r 0.8-1.6: max|halo/total-law - 1| {o['dev_total']:.4f}; min|halo/linear - 1| {o['dev_linear_min']:.4f} -> {'PASS' if ok else 'FAIL'}")
            P("     halo/total " + " ".join(f"{x:.3f}" for x in o["halo_over_total"]) + " | halo/linear " + " ".join(f"{x:.3f}" for x in o["halo_over_linear"]))
            RES[f"SC2_{f}"] = dict(o, passed=ok)
        for nm in ("C1_d1", "C2_N10_s11"):
            o = run_config(nm, "canonical", 8.0, 256, "newton", "SC3")
            si, ai, bi = (np.array(o[k]) for k in ("sol_inc", "a_inc", "b_inc")); am = np.max(np.abs(ai))
            e1 = float(np.max(np.abs(si - ai)) / am); e2 = float(np.max(np.abs(ai - bi)) / am)
            P(f"  SC3 (A2) Newton {nm}: (i) max|sol-a|/max|a| {e1:.2e} -> {'PASS' if e1 <= 1e-3 else 'FAIL'}; "
              f"(ii) max|a-b|/max|a| {e2:.2e} -> {'PASS' if e2 <= 3e-2 else 'FAIL'}   (d_a {o['d']['a']:+.4f}, d_b {o['d']['b']:+.4f})")
            RES[f"SC3_{nm}"] = dict(e1=e1, e2=e2, passed_i=e1 <= 1e-3, passed_ii=e2 <= 3e-2, d=o["d"])
        P(f"  [stage checks wall {time.time() - t:.0f} s]")
    if stage in ("all", "task2"):
        t = time.time(); P("\n== TASK 2 (main grid L 8, N 256), increments / isolated law DeltaSigma")
        names = ["C1_d0.2", "C1_d0.5", "C1_d1", "C1_d2"] + [f"C2_N3_s{s}" for s in (1, 2, 3)] + [f"C2_N10_s{s}" for s in (11, 12, 13)]
        for f in FOOT:
            P(f"  -- {f}")
            ss = []
            for nm in names:
                o = run_config(nm, f, 8.0, 256)
                ss.append(o["s_stack"])
                P(f"  {nm:11s} d_sol {o['d']['sol']:+.4f} d_a {o['d']['a']:+.4f} d_b {o['d']['b']:+.4f}  s_stack {o['s_stack']:+.3f}  "
                  f"(it {o['it']}, res {o['res']:.1e}, {o['wall']:.0f} s)")
                P("      R    " + " ".join(f"{x:6.3f}" for x in o["R"][::3]))
                P("      sol  " + " ".join(f"{x:+6.3f}" for x in o["sol_inc"][::3]))
                P("      a    " + " ".join(f"{x:+6.3f}" for x in o["a_inc"][::3]))
                P("      b    " + " ".join(f"{x:+6.3f}" for x in o["b_inc"][::3]))
                P("      s(R) " + " ".join("   -- " if x is None else f"{x:+6.2f}" for x in o["s"][::3]))
                RES[f"T2_{nm}_{f}"] = dict(d=o["d"], s_stack=o["s_stack"], s=o["s"], R=o["R"])
            sm = float(np.mean(ss))
            P(f"  {f}: mean s_stack over the 10 configurations {sm:+.3f}  (C1 {np.mean(ss[:4]):+.3f}, C2 {np.mean(ss[4:]):+.3f})")
            RES[f"T2_mean_{f}"] = dict(all=sm, C1=float(np.mean(ss[:4])), C2=float(np.mean(ss[4:])))
        P(f"  [stage task2 wall {time.time() - t:.0f} s]")
    if stage in ("all", "tests"):
        t = time.time(); P("\n== BOX AND RESOLUTION TESTS")
        for f in FOOT:
            for nm in ("C1_d1", "C2_N10_s11"):
                m = run_config(nm, f, 8.0, 256); rlo = run_config(nm, f, 8.0, 128, tag="res"); bx = run_config(nm, f, 16.0, 256, tag="box")
                P(f"  {f} {nm}: s_stack main {m['s_stack']:+.3f} | N128 {rlo['s_stack']:+.3f} | L16 {bx['s_stack']:+.3f}   "
                  f"d_sol {m['d']['sol']:+.4f} / {rlo['d']['sol']:+.4f} / {bx['d']['sol']:+.4f}; d_a {m['d']['a']:+.4f} / {rlo['d']['a']:+.4f} / {bx['d']['a']:+.4f}")
                RES[f"TEST_{f}_{nm}"] = dict(main=m["s_stack"], res=rlo["s_stack"], box=bx["s_stack"],
                                             dsol=[m['d']['sol'], rlo['d']['sol'], bx['d']['sol']], da=[m['d']['a'], rlo['d']['a'], bx['d']['a']],
                                             db=[m['d']['b'], rlo['d']['b'], bx['d']['b']])
        P(f"  [stage tests wall {time.time() - t:.0f} s]")
    P(f"\ntotal wall {time.time() - T0:.0f} s")
    tagf = stage
    open(os.path.join(HERE, f"nfs1_run_{tagf}.out"), "w").write("\n".join(OUT) + "\n")
    json.dump(RES, open(os.path.join(HERE, f"nfs1_run_{tagf}.json"), "w"), indent=1)
