#!/usr/bin/env python3
"""CLA2 grader (FROZEN_CRITERIA.md sections 1-4): known answers KA1-KA4, KA6; own-mass D_k / f_k per gate-passing H run;
cells (median per mass), S control, words per footing, scatter word, convergence at the dwarf mass, MUTATE, replica
finding, failed-gate table.  nice -n 19 python3 -B cla2_grade.py [MUTATE] -> cla2_grade.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "runs"); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
S = json.load(open(os.path.join(HERE, "cla2_setup.json"))); C = S["cosmo"]
FB, XS = S["FB_ref"], S["XS"]; rho_m0 = C["Om"] * C["rhoc0"]; h = C["h"]
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
DRAWS = json.load(open(os.path.join(HERE, "draws.json")))
FOOTS = ("canonical", "alt"); MASSES = (9.0, 9.4, 10.45, 10.9); ZS = (0.0, 0.3); KS = (2, 3); LO, HI = 0.794, 1.26
GRID = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5); SIG_LAW = 0.054
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
RES = dict(lane="CLA2", criteria_sha256=SHA, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
P(f"CLA2 grader; criteria sha256 {SHA}")

def LAM(lM, s): return float(DRAWS.get(f"{lM:g}", {}).get(str(s), {}).get("lam", 0.0))
def load(kind, lM, seed, Ng, e, lam=0.0):
    f = os.path.join(RUNS, f"cla2_{kind}_M{lM:g}_s{seed}_N{Ng}_e{e:g}" + (f"_l{lam:+.3f}" if lam != 0 else "") + ".npz")
    if not os.path.exists(f): return None
    z = np.load(f, allow_pickle=True); return z["meta"].item(), z["snaps"].item()

def rowval(ft, z, k, lMb):
    rr = [RRG[f"{ft}|z{z}|k{k}|{g}"] for g in GRID]
    Rk = 10 ** float(np.interp(lMb, GRID, [math.log10(r["R_k_kpc"]) for r in rr]))
    dem = float(np.interp(lMb, GRID, [r["demand"] for r in rr])); Dref = float(np.interp(lMb, GRID, [r["s_k"] for r in rr]))
    return Rk, dem, Dref

def analyse(run, z, rho_key="rho_ta"):
    meta, sn = run; s = sn[f"z{z}"]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]; ms = m[o]
    Mp = np.cumsum(ms); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S[rho_key][str(z)])[0].max(); rta = rs[i]; Mta = M[i]; Cta = Mp[i]
    lMb = math.log10((1 - FB) * Mta / XS)
    a = s["a"]; ok = dens >= 200 * rho_m0 * a ** -3; ok[:50] = False
    i2 = np.where(ok)[0].max() if ok.any() else 60
    A = dict(r=r, rta=rta, Mta=Mta, Cta=Cta, lMb=lMb, Nta=int(i + 1), r200=rs[i2], M200=M[i2], eps=s["eps"], rs=rs, Mp=Mp, Mbt=s["Mbt"], m=m, nperi=s["nperi"])
    A["cells"] = {}
    for ft in FOOTS:
        for k in KS:
            Rk, dem, Dref = rowval(ft, z, k, lMb); y = Rk / rta; ins = r < Rk
            F = float(m[ins].sum() / Cta)
            fk = float(m[ins & (s["nperi"] >= k)].sum() / m[ins].sum()) if ins.any() else float("nan")
            f5 = float(m[ins & (s["nperi"] >= 5)].sum() / m[ins].sum()) if ins.any() else float("nan")
            A["cells"][(ft, k)] = dict(y=y, Rk=Rk, demand=dem, F=F, D=XS * F / dem, f=fk, f5=f5, D_ref=Dref, logg=math.log10(1 + XS * F))
    return A

def nfw_check(A):
    mn = lambda y: np.log(1 + y) - y / (1 + y)
    rr = np.geomspace(4 * A["eps"], A["r200"], 30); Mr = np.interp(rr, A["rs"], A["Mp"]) + A["Mbt"]
    def res(c): return np.log10(A["M200"] * mn(c * rr / A["r200"]) / mn(c)) - np.log10(Mr)
    o = minimize_scalar(lambda lc: np.sum(res(10 ** lc) ** 2), bounds=(0, 1.8), method="bounded"); c = 10 ** o.x
    cd = 10.14 * (A["M200"] * h / 2e12) ** -0.081
    edges = np.geomspace(0.08 * A["r200"], 0.15 * A["r200"], 6); cnt = np.histogram(A["r"], edges, weights=A["m"])[0]
    rho = cnt / (4 * math.pi / 3 * np.diff(edges ** 3)); rc = np.sqrt(edges[1:] * edges[:-1]); g = cnt > 0
    sl = float(np.polyfit(np.log(rc[g]), np.log(rho[g]), 1)[0]) if g.sum() >= 3 else float("nan")
    return dict(c=float(c), c_duffy=float(cd), rms=float(np.sqrt(np.mean(res(c) ** 2))), slope=sl)

# ---------------- known answers from the setup
ka = dict(S["known_answers"])
P(f"KA1 (bookkeeping) {'PASS' if ka['KA1'] else 'FAIL'}; KA2 (collapse ODE: EdS 5.5517, z 0 11.763, z 0.3 8.520) {'PASS' if ka['KA2'] else 'FAIL'}; "
  f"KA3 (sigma8 {C['sigma8']:.4f}) {'PASS' if ka['KA3'] else 'FAIL'}")
P(f"rho_ta used: z 0 {S['rho_ta']['0.0']:.2f}, z 0.3 {S['rho_ta']['0.3']:.2f} Msun/kpc^3 (ODE); reference {S['rho_ta_ref']['0.0']:.2f} / {S['rho_ta_ref']['0.3']:.2f}")

# ---------------- draws
P("\ndraws (every draw; A2 linear pre-screen, A4 production runs N_g 44 iterated on the constraint radius, gate 0.10 dex and N(<r_ta) >= 1000):")
PASSED = {}
for lM in MASSES:
    D = {k: v for k, v in DRAWS.get(f"{lM:g}", {}).items()}; PASSED[lM] = sorted(int(s) for s, v in D.items() if v.get("prod_pass"))
    npre = sum(1 for v in D.values() if "pre_pass" in v); npp = sum(1 for v in D.values() if v.get("pre_pass"))
    P(f"  {lM:5.2f}: {npre} draws pre-screened, {npp} passed the pre-screen")
    for s in sorted(D, key=int):
        v = D[s]
        if "prod_iters" not in v: continue
        P(f"  {lM:5.2f} draw {s:>2}: runs (lambda, logMb, N) " + ", ".join(f"({p['lam']:+.3f}, {p['logMb']:.3f}, {p['N_rta']})" for p in v["prod_iters"])
          + f" -> {'PASS' if v.get('prod_pass') else 'fail'}")
    P(f"  {lM:5.2f}: gate-passing production runs {PASSED[lM]} ({len(PASSED[lM])})")
RES["draws"] = DRAWS; RES["passed"] = {str(k): v for k, v in PASSED.items()}
ka["KA6"] = all(len(PASSED[m]) >= 1 for m in (9.0, 9.4, 10.45))
P(f"KA6 (mass gate: >= 1 passing run at 9.0, 9.4, 10.45) {'PASS' if ka['KA6'] else 'FAIL'}")

H = {(lM, s): load("H", lM, s, 44, 1, LAM(lM, s)) for lM in MASSES for s in PASSED[lM]}
AN = {(lM, s, z): analyse(H[(lM, s)], z) for (lM, s) in H for z in ZS}
SPR = {lM: load("S", lM, 0, 44, 1) for lM in MASSES}
ANS = {(lM, z): analyse(SPR[lM], z) for lM in MASSES if SPR[lM] is not None for z in ZS}
P("\ngraded H runs at their own mass (z: logMb, r_ta kpc, N(<r_ta), eps kpc; canonical D2 / D3, f2 / f3):")
for (lM, s, z), A in sorted(AN.items()):
    c2, c3 = A["cells"][("canonical", 2)], A["cells"][("canonical", 3)]; a2, a3 = A["cells"][("alt", 2)], A["cells"][("alt", 3)]
    P(f"  H {lM:5.2f} s{s:<2} z {z}: logMb {A['lMb']:.3f} r_ta {A['rta']:.1f} N {A['Nta']} eps {A['eps']:.2f} | can D {c2['D']:.3f} / {c3['D']:.3f} "
      f"f {c2['f']:.3f} / {c3['f']:.3f} | alt D {a2['D']:.3f} / {a3['D']:.3f} | ref D(can) {c2['D_ref']:.3f} / {c3['D_ref']:.3f}")
for (lM, z), A in sorted(ANS.items()):
    c2, c3 = A["cells"][("canonical", 2)], A["cells"][("canonical", 3)]
    P(f"  S {lM:5.2f}     z {z}: logMb {A['lMb']:.3f} r_ta {A['rta']:.1f} N {A['Nta']} | can D {c2['D']:.3f} / {c3['D']:.3f} f {c2['f']:.3f} / {c3['f']:.3f}")
# failed-gate production runs (reported, no word)
P("\nproduction runs that FAILED the gate (own mass, reported only):")
for lM in MASSES:
    for s, v in sorted(DRAWS.get(f"{lM:g}", {}).items(), key=lambda t: int(t[0])):
        for it in v.get("prod_iters", []):
            if it["pass"] or not np.isfinite(it["logMb"]) or it["N_rta"] < 200: continue
            run = load("H", lM, int(s), 44, 1, it["lam"]); A = analyse(run, 0.0); c2, c3 = A["cells"][("canonical", 2)], A["cells"][("canonical", 3)]
            P(f"  H {lM:5.2f} s{s} lambda {it['lam']:+.3f}: logMb {A['lMb']:.3f} N {A['Nta']} | can D {c2['D']:.3f} / {c3['D']:.3f} f {c2['f']:.3f} / {c3['f']:.3f}")

# ---------------- KA4
ok4 = True; RES["KA4"] = []
for lM in MASSES:
    rows = [nfw_check(AN[(lM, s, 0.0)]) for s in PASSED[lM]]
    if not rows: continue
    for s, n in zip(PASSED[lM], rows):
        ok4 &= n["rms"] <= 0.05; RES["KA4"].append(dict(mass=lM, seed=s, **n))
        P(f"KA4 H {lM} s{s}: NFW c {n['c']:.2f} (Duffy {n['c_duffy']:.2f}) rms {n['rms']:.4f} slope {n['slope']:.2f}")
    rc = np.median([n["c"] for n in rows]) / np.median([n["c_duffy"] for n in rows]); msl = float(np.nanmedian([n["slope"] for n in rows]))
    okg = (1 / 1.6 <= rc <= 1.6) and (-2.3 <= msl <= -1.3); ok4 &= okg
    P(f"KA4 mass {lM}: median c / Duffy {rc:.3f}, median slope {msl:.2f} -> {'PASS' if okg else 'FAIL'}")
ka["KA4"] = bool(ok4)
KA_OK = all(ka.values()); RES["known_answers"] = ka
P(f"known answers: {ka} -> {'ALL PASS' if KA_OK else 'FAILURE -> lane NO VERDICT'}")

# ---------------- convergence at the dwarf mass (first three passing 9.4 seeds)
P("\nconvergence at log M_b 9.4 (r_F = F(variant at base y) / F(base) - 1; base N_g 44 eps_c = d_44/40):")
CONV_OK = True; RES["convergence"] = {}
for lab, (Ng, e) in (("N x1.95 (N_g 55)", (55, 1)), ("eps / 1.5", (44, 0.666667))):
    rows = {}
    for s in PASSED[9.4][:3]:
        b = H[(9.4, s)]; v = load("H", 9.4, s, Ng, e, LAM(9.4, s))
        if v is None: continue
        for z in ZS:
            Ab = AN[(9.4, s, z)]
            meta, sn = v; sv = sn[f"z{z}"]; m = meta["mass"]; rv = np.sqrt(((sv["x"] - sv["c"]) ** 2).sum(1))
            o = np.argsort(rv); rs = rv[o]; Mp = np.cumsum(m[o]); Mv = Mp + sv["Mbt"]
            iv = np.where(Mv / (4 * math.pi / 3 * rs ** 3) >= S["rho_ta"][str(z)])[0].max(); Ctav = Mp[iv]; rtav = rs[iv]
            for k in KS:
                cb = Ab["cells"][("canonical", k)]; y = cb["y"]
                Fv = float(m[rv < y * rtav].sum() / Ctav); ins = rv < y * rtav
                fv = float(m[ins & (sv["nperi"] >= k)].sum() / m[ins].sum())
                rows.setdefault((z, k), []).append((s, Fv / cb["F"] - 1, fv - cb["f"]))
    if not rows:
        P(f"  {lab}: no runs -> FAIL"); CONV_OK = False; continue
    for (z, k), L in sorted(rows.items()):
        mr = float(np.mean([x[1] for x in L])); mf = float(np.mean([abs(x[2]) for x in L])); good = abs(mr) <= 0.10 and mf <= 0.10
        CONV_OK &= good
        P(f"  {lab} z {z} k {k}: per seed r_F " + ", ".join(f"s{x[0]} {100 * x[1]:+.1f} %" for x in L)
          + f"; mean {100 * mr:+.1f} %; mean |df_k| {mf:.3f} -> {'ok' if good else 'FAIL'}")
        RES["convergence"][f"{lab}|z{z}|k{k}"] = dict(per_seed=L, mean_rF=mr, mean_dfk=mf, ok=bool(good))
P(f"convergence: {'PASS' if CONV_OK else 'FAIL -> NOT RESOLVED'}")

# ---------------- cells and words
def cells(ft, src="H", mult=1.0, seeds_idx=None, fkey="f"):
    out = {}
    for lM in MASSES:
        for z in ZS:
            if src == "H":
                ss = PASSED[lM] if seeds_idx is None else PASSED[lM][seeds_idx:seeds_idx + 1]
                As = [AN[(lM, s, z)] for s in ss]
            else:
                As = [ANS[(lM, z)]] if (lM, z) in ANS else []
            if not As: continue
            for k in KS:
                cs = [A["cells"][(ft, k)] for A in As]
                out[(lM, z, k)] = dict(D=mult * float(np.median([c["D"] for c in cs])), f=float(np.median([c[fkey] for c in cs])),
                                       D_ref=float(np.median([c["D_ref"] for c in cs])), n=len(cs),
                                       lMb=float(np.median([A["lMb"] for A in As])))
    return out

def word(cl):
    below = [c for c, v in cl.items() if v["D"] < LO]; above = [c for c, v in cl.items() if v["D"] > HI]
    flow = [c for c, v in cl.items() if v["f"] < LO]
    if not below and not above and not flow: return "HIERARCHICAL ASSEMBLY DELIVERS"
    if below and all(c[0] <= 9.4 for c in below) and not above and not [c for c in flow if c[0] > 9.4]: return "DELIVERS EXCEPT DWARFS"
    if not below and above: return "OVERSUPPLIED"
    if not below and not above and flow: return "DELIVERS AMOUNT BUT TOO LITTLE CROSSED"
    return "STILL SHORT"

RES["cells"] = {}; RES["words"] = {}; RES["mutate"] = {}; RES["scatter"] = {}; RES["per_seed"] = {}
for ft in FOOTS:
    cH = cells(ft); cS = cells(ft, "S"); c5 = cells(ft, fkey="f5")
    P(f"\n=== [{ft}] cells (median over gate-passing H runs at own mass) | S control | reference D (RRG1 at the median mass) ===")
    for key, v in cH.items():
        s = cS.get(key, dict(D=float("nan"), f=float("nan")))
        P(f"  logMb {key[0]:5.2f} z {key[1]} k {key[2]} (n {v['n']}, median own logMb {v['lMb']:.3f}): D_H {v['D']:.3f} | D_S {s['D']:.3f} | ref {v['D_ref']:.3f} | "
          f"f_H {v['f']:.3f} | f_S {s['f']:.3f} | f5_H {c5[key]['f']:.3f}")
        RES["cells"][f"{ft}|{key[0]}|z{key[1]}|k{key[2]}"] = dict(H=v, S=s, f5_H=c5[key]["f"])
    w = word(cH); ws = word(cS); RES["words"][ft] = w
    Dv = [v["D"] for v in cH.values()]; fv = [v["f"] for v in cH.values()]
    P(f"[{ft}] H: D {min(Dv):.3f}-{max(Dv):.3f}, f_k {min(fv):.3f}-{max(fv):.3f}; cells < 0.794: {[k for k, v in cH.items() if v['D'] < LO]}; "
      f"> 1.26: {[k for k, v in cH.items() if v['D'] > HI]}")
    P(f"[{ft}] amount word (H): {w}; S control word: {ws}")
    nmax = max(len(PASSED[m]) for m in MASSES); pw = [word(cells(ft, seeds_idx=i)) for i in range(nmax)]
    P(f"[{ft}] per-seed words (i-th passing run of each mass that has one): {pw}"); RES["per_seed"][ft] = pw
    m1 = word(cells(ft, mult=2.5)); m2 = ws
    appl = "MU1" if w in ("STILL SHORT", "DELIVERS EXCEPT DWARFS") else "MU2"; mw = m1 if appl == "MU1" else m2
    RES["mutate"][ft] = dict(MU1_supply_x2p5=m1, MU2_S_for_H=m2, applicable=appl, bites=bool(mw != w))
    P(f"[MUTATE] [{ft}] main {w}; MU1 (supply x 2.5) {m1}; MU2 (S for H) {m2}; applicable {appl} -> {'BITES' if mw != w else 'DOES NOT BITE'}")
    # reference-rho_ta variant of z 0.3 (reported)
    vr = []
    for lM in MASSES:
        for s in PASSED[lM]:
            A = analyse(H[(lM, s)], 0.3, "rho_ta_ref"); vr.append((lM, A["cells"][(ft, 2)]["D"], A["cells"][(ft, 3)]["D"]))
    for lM in MASSES:
        L = [x for x in vr if x[0] == lM]
        if L: P(f"[{ft}] reported: z 0.3 with the reference interpolation rho_ta, mass {lM}: median D2 {np.median([x[1] for x in L]):.3f}, D3 {np.median([x[2] for x in L]):.3f}")
    # scatter
    sig = {}; meas = all(len(PASSED[m]) >= 5 for m in (9.4, 10.45))
    for lM in (9.4, 10.45, 9.0, 10.9):
        for z in ZS:
            for k in KS:
                L = np.array([math.log10(AN[(lM, s, z)]["cells"][(ft, k)]["D"]) for s in PASSED[lM]])
                lg = np.array([AN[(lM, s, z)]["cells"][(ft, k)]["logg"] for s in PASSED[lM]])
                if len(L) < 2: continue
                sg = float((np.percentile(L, 84) - np.percentile(L, 16)) / 2); rms = float(np.std(L, ddof=1))
                sgg = float((np.percentile(lg, 84) - np.percentile(lg, 16)) / 2)
                sig[(lM, z, k)] = sg
                RES["scatter"][f"{ft}|{lM}|z{z}|k{k}"] = dict(n=len(L), sigma_1684=sg, rms=rms, sigma_logg=sgg, D_min=float(10 ** L.min()), D_max=float(10 ** L.max()))
                P(f"[{ft}] scatter logMb {lM} z {z} k {k} (n {len(L)}): sigma(16-84) {sg:.3f} dex, rms {rms:.3f} dex, D {10 ** L.min():.3f}-{10 ** L.max():.3f}; "
                  f"implied log g sigma {sgg:.3f} dex{'' if (lM in (9.4, 10.45) and z == 0.0) else ' (reported)'}")
    gr = [sig[(m, 0.0, k)] for m in (9.4, 10.45) for k in KS if (m, 0.0, k) in sig]
    if not meas: sw = "NOT MEASURED"
    elif max(gr) <= SIG_LAW: sw = "SCATTER WITHIN THE LAW'S TIGHTNESS"
    else: sw = f"SCATTER TOO LARGE ({max(gr):.3f} dex vs 0.054)"
    RES[f"scatter_word_{ft}"] = sw; P(f"[{ft}] scatter word: {sw}")

# ---------------- replica finding (reported, no gate)
RTN = {(0.0, 2): 0.2656, (0.0, 3): 0.2443, (0.3, 2): 0.1822, (0.3, 3): 0.1882}
R = load("R", 10.45, 0, 40, 1); src = "CLA2 run"
if R is None:
    f = os.path.join(HERE, "..", "CLA1_clumpy_assembly_inner_halo", "runs", "cla1_R_M10.45_s0_N40_e1.npz")
    z_ = np.load(f, allow_pickle=True); R = (z_["meta"].item(), z_["snaps"].item()); src = "CLA1 run re-read"
meta, sn = R; Mb = 10 ** 10.45; m = meta["mass"]; RES["replica"] = dict(source=src)
for z in ZS:
    s = sn[f"z{z}"]; r0 = np.sqrt((s["x"] ** 2).sum(1))
    if z == 0.0: P(f"\nreplica ({src}): turned-around dust {m[s['turned']].sum() / Mb:.2f} M_b (RTN1 / CSD1 59.32)")
    for k in KS:
        row = RRG[f"canonical|z{z}|k{k}|10.45"]; Dk = float(m[r0 < row["R_k_kpc"]].sum() / Mb / row["demand"])
        RES["replica"][f"z{z}k{k}"] = dict(D=Dk, RTN1=RTN[(z, k)], ratio=Dk / RTN[(z, k)])
        P(f"replica z {z} k {k}: D {Dk:.4f} vs RTN1 {RTN[(z, k)]:.4f}: ratio {Dk / RTN[(z, k)]:.2f} (finding, not a gate)")

BITE = all(v["bites"] for v in RES["mutate"].values())
lw = {}
for ft in FOOTS:
    if not KA_OK or not BITE: lw[ft] = "NO VERDICT"
    elif not CONV_OK: lw[ft] = "NOT RESOLVED"
    else: lw[ft] = RES["words"][ft]
RES["lane_word"] = lw; RES["convergence_pass"] = bool(CONV_OK)
P(f"\nLANE WORDS: {lw} (amount words {RES['words']}; known answers {'pass' if KA_OK else 'FAIL'}; MUTATE {'bites' if BITE else 'does not bite'}; "
  f"convergence {'pass' if CONV_OK else 'FAIL'}); scatter words: canonical {RES['scatter_word_canonical']}, alt {RES['scatter_word_alt']}")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "cla2_grade.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "cla2_grade.out"), "w").write("\n".join(OUT) + "\n")
