#!/usr/bin/env python3
"""CLA3 grader (FROZEN_CRITERIA.md sections 1-4): known answers KA1-KA3 (setup), KA4 (dwarf slope rule 1.4), KA6 (coverage);
own-mass D_k / f_k per H run; local fit at the exact dwarf mass with bootstrap; the 9.4 softening ladder and the resolved D
with its one-sided 95 % bound; words per footing; scatter word; MUTATE twins; reported-only variants (offset gate,
plain median, pooled with CLA2, fixed-y ladder).  nice -n 19 python3 -B cla3_grade.py -> cla3_grade.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "runs"); CLA2 = os.path.join(HERE, "..", "CLA2_clumpy_assembly_clean"); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
S = json.load(open(os.path.join(HERE, "cla3_setup.json"))); C = S["cosmo"]
FB, XS = S["FB_ref"], S["XS"]; rho_m0 = C["Om"] * C["rhoc0"]; h = C["h"]
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
DRAWS = json.load(open(os.path.join(HERE, "draws.json")))
FOOTS = ("canonical", "alt"); TS = (9.4, 9.0); ZS = (0.0, 0.3); KS = (2, 3); LO = 0.794; WIN = 0.35
QMIN = {9.4: 8, 9.0: 6}; RUNGS = [(44, 1.0), (50, 0.666667), (58, 0.444444)]
GRID = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5); SIG_LAW = 0.054; Z95 = 1.645
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
RES = dict(lane="CLA3", criteria_sha256=SHA, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
P(f"CLA3 grader; criteria sha256 {SHA}")

def loadf(f):
    if not os.path.exists(f): return None
    z = np.load(f, allow_pickle=True); return z["meta"].item(), z["snaps"].item()
def load(kind, T, s, Ng, e): return loadf(os.path.join(RUNS, f"cla3_{kind}_T{T:g}_s{s}_N{Ng}_e{e:g}.npz"))

def rowval(ft, z, k, lMb):
    rr = [RRG[f"{ft}|z{z}|k{k}|{g}"] for g in GRID]
    Rk = 10 ** float(np.interp(lMb, GRID, [math.log10(r["R_k_kpc"]) for r in rr]))
    dem = float(np.interp(lMb, GRID, [r["demand"] for r in rr])); Dref = float(np.interp(lMb, GRID, [r["s_k"] for r in rr]))
    return Rk, dem, Dref

def analyse(run, z):
    meta, sn = run; s = sn[f"z{z}"]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]
    Mp = np.cumsum(m[o]); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S["rho_ta"][str(z)])[0].max(); rta = rs[i]; Mta = M[i]; Cta = Mp[i]
    lMb = math.log10((1 - FB) * Mta / XS)
    a = s["a"]; ok = dens >= 200 * rho_m0 * a ** -3; ok[:50] = False
    i2 = np.where(ok)[0].max() if ok.any() else 60
    A = dict(r=r, rta=rta, Mta=Mta, Cta=Cta, lMb=lMb, Nta=int(i + 1), r200=rs[i2], M200=M[i2], eps=s["eps"], rs=rs, Mp=Mp,
             Mbt=s["Mbt"], m=m, nperi=s["nperi"], cells={})
    for ft in FOOTS:
        for k in KS:
            Rk, dem, Dref = rowval(ft, z, k, lMb); y = Rk / rta; ins = r < Rk; nin = int(ins.sum())
            F = float(m[ins].sum() / Cta)
            fk = float(m[ins & (s["nperi"] >= k)].sum() / m[ins].sum()) if nin else float("nan")
            A["cells"][(ft, k)] = dict(y=y, Rk=Rk, demand=dem, F=F, D=XS * F / dem, f=fk, D_ref=Dref, logg=math.log10(1 + XS * F),
                                       nin=nin, poissonF=math.sqrt(max(1 / max(nin, 1) - 1 / (i + 1), 0)))
    return A

def nfw_check(A):
    """CLA3 1.4: rms and c as CLA2; slope over [max(0.08 r200, 4 eps), 0.15 r200] vs the NFW slope of the run's own c."""
    mn = lambda y: np.log(1 + y) - y / (1 + y)
    rr = np.geomspace(4 * A["eps"], A["r200"], 30); Mr = np.interp(rr, A["rs"], A["Mp"]) + A["Mbt"]
    def res(c): return np.log10(A["M200"] * mn(c * rr / A["r200"]) / mn(c)) - np.log10(Mr)
    o = minimize_scalar(lambda lc: np.sum(res(10 ** lc) ** 2), bounds=(0, 1.8), method="bounded"); c = 10 ** o.x
    cd = 10.14 * (A["M200"] * h / 2e12) ** -0.081
    lo = max(0.08 * A["r200"], 4 * A["eps"]); hi = 0.15 * A["r200"]
    sl = ex = float("nan")
    if hi > lo * 1.05:
        edges = np.geomspace(lo, hi, 6); cnt = np.histogram(A["r"], edges, weights=A["m"])[0]
        vol = 4 * math.pi / 3 * np.diff(edges ** 3); rho = cnt / vol; rc = np.sqrt(edges[1:] * edges[:-1]); g = cnt > 0
        if g.sum() >= 3:
            sl = float(np.polyfit(np.log(rc[g]), np.log(rho[g]), 1)[0])
            x = c * edges / A["r200"]; mshell = np.diff(mn(x))            # NFW mass in the same bins (shape only)
            ex = float(np.polyfit(np.log(rc[g]), np.log(mshell[g] / vol[g]), 1)[0])
    return dict(c=float(c), c_duffy=float(cd), rms=float(np.sqrt(np.mean(res(c) ** 2))), slope=sl, slope_nfw=ex,
                dgamma=sl - ex, win=[float(lo), float(hi)], r200=float(A["r200"]), eps=float(A["eps"]))

def fit(x, y, T, nboot=4000, seed=20261122):
    x = np.asarray(x) - T; y = np.asarray(y); b, c = np.polyfit(x, y, 1)
    rng = np.random.default_rng(seed); ints = []
    for _ in range(nboot):
        i = rng.integers(0, len(x), len(x))
        if np.ptp(x[i]) < 1e-6: continue
        ints.append(np.polyfit(x[i], y[i], 1)[1])
    ints = np.array(ints); res = y - (b * x + c)
    return dict(slope=float(b), icpt=float(c), sig_fit=float((np.percentile(ints, 84) - np.percentile(ints, 16)) / 2),
                res_sig=float((np.percentile(res, 84) - np.percentile(res, 16)) / 2), res_rms=float(np.std(res, ddof=2)) if len(x) > 2 else float("nan"))

# ---------------- known answers from the setup
ka = dict(S["known_answers"])
P(f"KA1 (bookkeeping) {'PASS' if ka['KA1'] else 'FAIL'}; KA2 (collapse ODE) {'PASS' if ka['KA2'] else 'FAIL'}; KA3 (sigma8 {C['sigma8']:.4f}) {'PASS' if ka['KA3'] else 'FAIL'}")

# ---------------- draws
P("\ndraws (offset-corrected input mass T - 0.176; CLA2 pre-screen; one production run per passing draw):")
RUNSET = {}
for T in TS:
    D = {k: v for k, v in DRAWS.get(f"{T:g}", {}).items()}
    npre = sum(1 for v in D.values() if "pre_pass" in v); npp = sum(1 for v in D.values() if v.get("pre_pass"))
    prod = [(int(s), v) for s, v in D.items() if "logMb" in v]; prod.sort()
    P(f"  T {T}: {npre} draws pre-screened, {npp} passed; {len(prod)} production runs")
    for s, v in prod:
        P(f"    draw {s:>2}: logMb(z 0) {v['logMb']:.3f} N(<r_ta) {v['N_rta']} wall {v['wall']:.0f} s -> {'in window' if v['in_window'] else 'OUT of window'}"
          f"{' (gate 0.10)' if v.get('gate010') else ''}")
    RUNSET[T] = [s for s, v in prod if v["in_window"]]
    P(f"  T {T}: graded (in-window) runs {RUNSET[T]} ({len(RUNSET[T])}; minimum {QMIN[T]})")
RES["draws"] = DRAWS; RES["graded_runs"] = {str(k): v for k, v in RUNSET.items()}

H = {(T, s): load("H", T, s, 44, 1) for T in TS for s in RUNSET[T]}
AN = {(T, s, z): analyse(H[(T, s)], z) for (T, s) in H for z in ZS}
ka6 = True
for T in TS:
    x = np.array([AN[(T, s, 0.0)]["lMb"] for s in RUNSET[T]])
    nb, na = int((x < T).sum()), int((x > T).sum()); okT = len(x) >= QMIN[T] and nb >= 2 and na >= 2; ka6 &= okT
    P(f"KA6 T {T}: n {len(x)} (min {QMIN[T]}), below {nb}, above {na} -> {'PASS' if okT else 'FAIL'}")
ka["KA6"] = bool(ka6)

P("\ngraded H runs at their own mass (z: logMb, r_ta kpc, N, eps kpc; canonical D2 / D3, f2 / f3; alt D2 / D3):")
for (T, s, z), A in sorted(AN.items()):
    c2, c3 = A["cells"][("canonical", 2)], A["cells"][("canonical", 3)]; a2, a3 = A["cells"][("alt", 2)], A["cells"][("alt", 3)]
    P(f"  H T{T} s{s:<2} z {z}: logMb {A['lMb']:.3f} r_ta {A['rta']:.1f} N {A['Nta']} eps {A['eps']:.2f} | can D {c2['D']:.3f} / {c3['D']:.3f} "
      f"f {c2['f']:.3f} / {c3['f']:.3f} | alt D {a2['D']:.3f} / {a3['D']:.3f} | ref(can) {c2['D_ref']:.3f} / {c3['D_ref']:.3f}")
P("  out-of-window production runs (reported only, z 0):")
for T in TS:
    for s, v in sorted(DRAWS.get(f"{T:g}", {}).items(), key=lambda t: int(t[0]) if t[0].isdigit() else -1):
        if not s.isdigit() or "logMb" not in v or v["in_window"] or not np.isfinite(v["logMb"]) or v["N_rta"] < 200: continue
        A = analyse(load("H", T, int(s), 44, 1), 0.0); c2, c3 = A["cells"][("canonical", 2)], A["cells"][("canonical", 3)]
        P(f"    H T{T} s{s}: logMb {A['lMb']:.3f} N {A['Nta']} | can D {c2['D']:.3f} / {c3['D']:.3f}")

# S controls (CLA2's deterministic S runs, read)
SPR = {9.4: loadf(os.path.join(CLA2, "runs", "cla2_S_M9.4_s0_N44_e1.npz")), 9.0: loadf(os.path.join(CLA2, "runs", "cla2_S_M9_s0_N44_e1.npz"))}
ANS = {(T, z): analyse(SPR[T], z) for T in TS for z in ZS}
for (T, z), A in sorted(ANS.items()):
    c2, c3 = A["cells"][("canonical", 2)], A["cells"][("canonical", 3)]
    P(f"  S T{T} z {z} (CLA2 file): logMb {A['lMb']:.3f} N {A['Nta']} | can D {c2['D']:.3f} / {c3['D']:.3f} f {c2['f']:.3f} / {c3['f']:.3f}")

# ---------------- KA4
ok4 = True; RES["KA4"] = []
for T in TS:
    rows = [nfw_check(AN[(T, s, 0.0)]) for s in RUNSET[T]]
    if not rows: ok4 = False; continue
    for s, n in zip(RUNSET[T], rows):
        ok4 &= n["rms"] <= 0.05; RES["KA4"].append(dict(T=T, seed=s, **n))
        P(f"KA4 H T{T} s{s}: NFW c {n['c']:.2f} (Duffy {n['c_duffy']:.2f}) rms {n['rms']:.4f}{'' if n['rms'] <= 0.05 else ' (> 0.05)'} slope {n['slope']:.2f} "
          f"vs NFW(own c) {n['slope_nfw']:.2f}: dgamma {n['dgamma']:+.2f} (window {n['win'][0]:.1f}-{n['win'][1]:.1f} kpc, eps {n['eps']:.2f})")
    rc = np.median([n["c"] for n in rows]) / np.median([n["c_duffy"] for n in rows]); mdg = float(np.nanmedian([n["dgamma"] for n in rows]))
    msl = float(np.nanmedian([n["slope"] for n in rows]))
    okg = (1 / 1.6 <= rc <= 1.6) and abs(mdg) <= 0.30; ok4 &= okg
    P(f"KA4 T {T}: median c / Duffy {rc:.3f}, median dgamma {mdg:+.2f} (median slope {msl:.2f}; CLA2's absolute window [-2.3, -1.3] reported: "
      f"{'in' if -2.3 <= msl <= -1.3 else 'out'}) -> {'PASS' if okg else 'FAIL'}")
ka["KA4"] = bool(ok4)
KA_OK = all(ka.values()); RES["known_answers"] = ka
P(f"known answers: {ka} -> {'ALL PASS' if KA_OK else 'FAILURE -> lane NO VERDICT'}")

# ---------------- local fits at the exact dwarf mass
FITS = {}
P("\nlocal fits of log10 D_k vs log M_b(run, z) - T over the window (rung 0); D_fit at T; bootstrap sigma; residual scatter:")
for ft in FOOTS:
    for T in TS:
        for z in ZS:
            for k in KS:
                As = [AN[(T, s, z)] for s in RUNSET[T]]
                if len(As) < 3: continue
                x = [A["lMb"] for A in As]; y = [math.log10(A["cells"][(ft, k)]["D"]) for A in As]
                fr = fit(x, y, T); ff = np.polyfit(np.array(x) - T, [A["cells"][(ft, k)]["f"] for A in As], 1)
                lg = fit(x, [A["cells"][(ft, k)]["logg"] for A in As], T, nboot=10)
                Dm = float(np.median([A["cells"][(ft, k)]["D"] for A in As]))
                g = [A["cells"][(ft, k)]["D"] for A in As if abs(A["lMb"] - T) <= 0.10] if z == 0.0 else \
                    [AN[(T, s, z)]["cells"][(ft, k)]["D"] for s in RUNSET[T] if abs(AN[(T, s, 0.0)]["lMb"] - T) <= 0.10]
                FITS[(ft, T, z, k)] = dict(n=len(As), D_fit=10 ** fr["icpt"], **fr, f_fit=float(ff[1]), D_median_window=Dm,
                                           D_median_gate010=float(np.median(g)) if g else float("nan"), n_gate010=len(g),
                                           logg_res_sig=lg["res_sig"], x_range=[min(x), max(x)])
                v = FITS[(ft, T, z, k)]
                P(f"  [{ft}] T {T} z {z} k {k}: n {v['n']} (own logMb {min(x):.2f}-{max(x):.2f}); slope {v['slope']:+.2f}; D_fit {v['D_fit']:.3f} "
                  f"(sigma_fit {v['sig_fit']:.3f} dex); f_fit {v['f_fit']:.3f}; residual sigma {v['res_sig']:.3f} dex (rms {v['res_rms']:.3f}); "
                  f"[reported] window median {Dm:.3f}, gate-0.10 median {v['D_median_gate010']:.3f} (n {len(g)})")

# ---------------- ladder at 9.4
P("\nsoftening ladder at T 9.4 (rung 0 eps_c N_g 44; rung 1 eps_c/1.5 N_g 50; rung 2 eps_c/2.25 N_g 58), each rung at its own mass:")
LS = DRAWS.get("ladder_seeds", [])
LAD = {}; ladder_n = 0
lr = {}
for s in LS:
    runs = [load("H", 9.4, s, Ng, e) for Ng, e in RUNGS]
    if any(r is None for r in runs): P(f"  seed {s}: ladder incomplete"); continue
    ladder_n += 1
    for z in ZS:
        As = [analyse(r, z) for r in runs]
        P(f"  seed {s} z {z}: rung logMb " + " / ".join(f"{A['lMb']:.3f}" for A in As) + "; N(<r_ta) " + " / ".join(str(A["Nta"]) for A in As))
        for ft in FOOTS:
            for k in KS:
                Ds = [A["cells"][(ft, k)]["D"] for A in As]; fs = [A["cells"][(ft, k)]["f"] for A in As]
                # fixed-y (CLA2's measure): F of the variant at the rung-0 y_k
                y0 = As[0]["cells"][(ft, k)]["y"]
                Ffix = [float(A["m"][A["r"] < y0 * A["rta"]].sum() / A["Cta"]) for A in As]
                lr.setdefault((ft, z, k), []).append(dict(seed=s, D=Ds, f=fs, l1=math.log10(Ds[1] / Ds[0]), l2=math.log10(Ds[2] / Ds[0]),
                                                          fix1=Ffix[1] / Ffix[0] - 1, fix2=Ffix[2] / Ffix[0] - 1,
                                                          poisson2=As[2]["cells"][(ft, k)]["poissonF"]))
                if ft == "canonical":
                    P(f"    k {k}: D {Ds[0]:.3f} / {Ds[1]:.3f} / {Ds[2]:.3f}; f {fs[0]:.3f} / {fs[1]:.3f} / {fs[2]:.3f}; fixed-y F ratio "
                      f"{100 * (Ffix[1] / Ffix[0] - 1):+.1f} % / {100 * (Ffix[2] / Ffix[0] - 1):+.1f} %; Poisson sigma_F/F at rung 2 {100 * As[2]['cells'][(ft, k)]['poissonF']:.1f} %")
LADDER_OK = ladder_n >= 3
for (ft, z, k), L in sorted(lr.items()):
    L1 = float(np.mean([x["l1"] for x in L])); L2 = float(np.mean([x["l2"] for x in L])); s1, s2 = L1, L2 - L1
    st1, st2 = 10 ** s1 - 1, 10 ** s2 - 1
    sig_lad = float(np.std([x["l2"] for x in L], ddof=1) / math.sqrt(len(L))) if len(L) > 1 else float("nan")
    same = np.sign(s1) == np.sign(s2) and s1 != 0
    if abs(st2) > 0.10: rule, Cc, ssys, p = "NOT RESOLVED", float("nan"), float("nan"), float("nan")
    elif same and abs(st2) <= 0.05: rule, Cc, ssys, p = "finest rung", L2, abs(s2), float("nan")
    else:
        p = min(max(math.log(abs(s1) / abs(s2)) / math.log(1.5), 0.5), 3.0) if (same and abs(s2) < abs(s1) and s2 != 0) else 1.0
        Cc = L2 + s2 / (1.5 ** p - 1); ssys = abs(Cc - L2); rule = f"Richardson p {p:.2f}"
    LAD[(ft, z, k)] = dict(n=len(L), L1=L1, L2=L2, step1=st1, step2=st2, rule=rule, C=Cc, sig_sys=ssys, sig_lad=sig_lad, p=p,
                           per_seed=L, fixed_y_mean=[float(np.mean([x["fix1"] for x in L])), float(np.mean([x["fix2"] for x in L]))])
    P(f"  [{ft}] z {z} k {k} (n {len(L)}): step 0->1 {100 * st1:+.1f} %, step 1->2 {100 * st2:+.1f} % (per seed rung2/rung0 "
      + ", ".join(f"s{x['seed']} {100 * (10 ** x['l2'] - 1):+.1f} %" for x in L) + f"); rule {rule}; C {100 * (10 ** Cc - 1) if np.isfinite(Cc) else float('nan'):+.1f} %; "
      f"sigma_lad {sig_lad:.3f} dex, sigma_sys {ssys:.3f} dex; [reported] fixed-y mean {100 * LAD[(ft, z, k)]['fixed_y_mean'][0]:+.1f} / {100 * LAD[(ft, z, k)]['fixed_y_mean'][1]:+.1f} %")
    if rule == "NOT RESOLVED": LADDER_OK = False
if not lr: LADDER_OK = False
P(f"ladder: {ladder_n} complete seeds; {'RESOLVED' if LADDER_OK else 'NOT RESOLVED'}")

# ---------------- resolved D, words
def resolved(ft, T, z, k, mult=1.0, src="H"):
    Lc = LAD.get((ft, z, k))
    if Lc is None or not np.isfinite(Lc["C"]): return None
    if src == "H":
        v = FITS.get((ft, T, z, k))
        if v is None: return None
        base = v["D_fit"]; sf = v["sig_fit"]
    else:
        base = ANS[(T, z)]["cells"][(ft, k)]["D"]; sf = 0.0
    lD = math.log10(mult * base) + Lc["C"]; st = math.sqrt(sf ** 2 + Lc["sig_lad"] ** 2 + Lc["sig_sys"] ** 2)
    return dict(D_res=10 ** lD, D_up=10 ** (lD + Z95 * st), D_lo=10 ** (lD - Z95 * st), sig_tot=st, base=mult * base)
def word(ft, mult=1.0, src="H"):
    cells = {(T, z, k): resolved(ft, T, z, k, mult, src) for T in TS for z in ZS for k in KS}
    if any(v is None for v in cells.values()): return "NOT RESOLVED (no resolved value)", cells
    if all(v["D_res"] >= LO for v in cells.values()):
        lowf = [c for c in cells if src == "H" and FITS[(ft,) + c]["f_fit"] < LO]
        return ("DWARFS DELIVERED (AMOUNT), TOO LITTLE CROSSED" if lowf else "DWARFS DELIVERED"), cells
    short = [c for c, v in cells.items() if v["D_up"] < LO]
    if short: return "DWARFS SHORT (" + ", ".join(f"{c[0]}/z{c[1]}/k{c[2]}" for c in short) + ")", cells
    return "DWARFS BORDERLINE (NOT DECIDED)", cells

RES["fits"] = {"|".join(map(str, k)): v for k, v in FITS.items()}; RES["ladder"] = {"|".join(map(str, k)): v for k, v in LAD.items()}
RES["words"] = {}; RES["mutate"] = {}; RES["resolved"] = {}; RES["scatter"] = {}; LW = {}
for ft in FOOTS:
    w, cells = word(ft)
    P(f"\n=== [{ft}] resolved dwarf cells: D_fit (rung 0) x 10^C = D_res [one-sided 95 %: D_lo, D_up]; S own mass; f_fit ===")
    for (T, z, k), v in cells.items():
        fv = FITS.get((ft, T, z, k)); sv = ANS[(T, z)]["cells"][(ft, k)]
        if fv is None: P(f"  T {T} z {z} k {k}: no fit (too few graded runs)"); continue
        if v is None: P(f"  T {T} z {z} k {k}: D_fit {fv['D_fit']:.3f}; not resolved"); continue
        P(f"  T {T} z {z} k {k}: D_fit {fv['D_fit']:.3f} -> D_res {v['D_res']:.3f} [{v['D_lo']:.3f}, {v['D_up']:.3f}] (sigma_tot {v['sig_tot']:.3f} dex) | "
          f"window median {fv['D_median_window']:.3f} | S {sv['D']:.3f} (own logMb {ANS[(T, z)]['lMb']:.3f}) | f_fit {fv['f_fit']:.3f} (S {sv['f']:.3f})")
        RES["resolved"][f"{ft}|{T}|z{z}|k{k}"] = v
    RES["words"][ft] = w
    m1, _ = word(ft, mult=2.5); m2, _ = word(ft, src="S")
    appl = "MU2" if w.startswith("DWARFS DELIVERED") else "MU1"; mw = m2 if appl == "MU2" else m1
    bites = mw.split(" (")[0] != w.split(" (")[0]
    RES["mutate"][ft] = dict(MU1_supply_x2p5=m1, MU2_S_for_H=m2, applicable=appl, bites=bool(bites))
    P(f"[{ft}] amount word: {w}")
    P(f"[MUTATE] [{ft}] MU1 (supply x 2.5) {m1}; MU2 (S for H) {m2}; applicable {appl} -> {'BITES' if bites else 'DOES NOT BITE'}")
    # scatter
    meas = all(len(RUNSET[T]) >= QMIN[T] for T in TS)
    gr = []
    for T in TS:
        for z in ZS:
            for k in KS:
                v = FITS.get((ft, T, z, k))
                if v is None: continue
                RES["scatter"][f"{ft}|{T}|z{z}|k{k}"] = dict(n=v["n"], sigma=v["res_sig"], rms=v["res_rms"], logg_sigma=v["logg_res_sig"])
                if z == 0.0: gr.append(v["res_sig"])
                P(f"[{ft}] scatter T {T} z {z} k {k} (n {v['n']}): residual sigma(16-84) {v['res_sig']:.3f} dex, rms {v['res_rms']:.3f}; implied log g sigma {v['logg_res_sig']:.3f}"
                  f"{'' if z == 0.0 else ' (reported)'}")
    sw = "NOT MEASURED" if not meas or len(gr) < 4 else ("SCATTER WITHIN THE LAW'S TIGHTNESS" if max(gr) <= SIG_LAW else f"SCATTER TOO LARGE ({max(gr):.3f} dex vs 0.054)")
    RES[f"scatter_word_{ft}"] = sw; P(f"[{ft}] scatter word: {sw}")
    if not KA_OK or not bites: LW[ft] = "NO VERDICT"
    elif not LADDER_OK: LW[ft] = "NOT RESOLVED"
    else: LW[ft] = w

# ---------------- reported only: pooled fit at 9.4 with CLA2's 16 runs
try:
    D2 = json.load(open(os.path.join(CLA2, "draws.json")))["9.4"]; extra = []
    for s, v in sorted(D2.items(), key=lambda t: int(t[0])):
        its = v.get("prod_iters", [])
        if not its: continue
        it = next((i for i in its if i["pass"]), its[0])
        if it["N_rta"] < 1000: continue
        f = os.path.join(CLA2, "runs", f"cla2_H_M9.4_s{s}_N44_e1" + (f"_l{it['lam']:+.3f}" if it["lam"] != 0 else "") + ".npz")
        extra.append(loadf(f))
    for z in ZS:
        Ae = [analyse(r, z) for r in extra]; Ae = [A for A in Ae if abs(A["lMb"] - 9.4) <= WIN + 0.05] if z == 0.3 else [A for A in Ae if abs(A["lMb"] - 9.4) <= WIN]
        for ft in FOOTS:
            for k in KS:
                As = Ae + [AN[(9.4, s, z)] for s in RUNSET[9.4]]
                fr = fit([A["lMb"] for A in As], [math.log10(A["cells"][(ft, k)]["D"]) for A in As], 9.4)
                RES.setdefault("pooled_cla2_cla3_9.4", {})[f"{ft}|z{z}|k{k}"] = dict(n=len(As), D_fit=10 ** fr["icpt"], **fr)
                P(f"[reported] pooled CLA2 + CLA3 at 9.4 [{ft}] z {z} k {k}: n {len(As)}, slope {fr['slope']:+.2f}, D_fit (rung 0) {10 ** fr['icpt']:.3f}, residual sigma {fr['res_sig']:.3f}")
except Exception as e:
    P(f"[reported] pooled fit not computed: {e}")

RES["lane_word"] = LW; RES["ladder_resolved"] = bool(LADDER_OK)
P(f"\nLANE WORDS: {LW} (amount words {RES['words']}; known answers {'pass' if KA_OK else 'FAIL'}; "
  f"MUTATE {[RES['mutate'][f]['bites'] for f in FOOTS]}; ladder {'resolved' if LADDER_OK else 'NOT RESOLVED'}); scatter words: "
  f"canonical {RES['scatter_word_canonical']}, alt {RES['scatter_word_alt']}")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "cla3_grade.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "cla3_grade.out"), "w").write("\n".join(OUT) + "\n")
