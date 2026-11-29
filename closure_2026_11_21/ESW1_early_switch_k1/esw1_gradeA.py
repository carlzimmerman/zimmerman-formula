#!/usr/bin/env python3
"""ESW1 part A grader (FROZEN_CRITERIA.md sections 1 and 3): D_k / f_k at k = 1, 2, 3 per run at its own mass (CLA4's
analyse, copied; rows from esw1_rows.json); graded cells at log M_b 9.4 and 9.0 (z 0, 0.3) from the exact-kernel runs
(CLA4's runs/ read only + this lane's runs/); flagged CLA3 / CLA2 regrades (reported); the 10.45 check (CLA2's three
gate-passing runs); known answers KA-A1..A4; MUTATE MU-A1 / MU-A2; and, if esw1b_grade.json exists, the lane words.
  nice -n 19 python3 -I -B esw1_gradeA.py -> esw1_gradeA.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, hashlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.abspath(os.path.join(HERE, ".."))
CLA4 = os.path.join(CL, "CLA4_relaxation_or_physics"); CLA3 = os.path.join(CL, "CLA3_clumpy_dwarf_delivery"); CLA2 = os.path.join(CL, "CLA2_clumpy_assembly_clean")
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
P(f"ESW1 part A grader; criteria sha256 {SHA}")
ROWS = json.load(open(os.path.join(HERE, "esw1_rows.json")))
RR = ROWS["rows"]; KA1 = ROWS["KA_A1"]
FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (1, 2, 3); LO, HI = 0.794, 1.26; BETA = 0.58
GRID = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5)
def sha(f): return hashlib.sha256(open(f, "rb").read()).hexdigest()
def rowval(ft, z, k, lMb):
    rr = [RR[f"{ft}|z{z}|k{k}|{g}"] for g in GRID]
    Rk = 10 ** float(np.interp(lMb, GRID, [math.log10(r["R_k_kpc"]) for r in rr]))
    return Rk, float(np.interp(lMb, GRID, [r["demand"] for r in rr])), float(np.interp(lMb, GRID, [r["s_k"] for r in rr]))
def setup(d): return json.load(open(os.path.join(d, [f for f in os.listdir(d) if f.endswith("_setup.json")][0])))
def analyse(run, z, S):
    """CLA4's analyse (D_k, f_k at the run's own mass), k = 1, 2, 3; S = the run's own lane setup."""
    FB, XS = S["FB_ref"], S["XS"]
    meta, sn = run; s = sn[f"z{z}"]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]
    Mp = np.cumsum(m[o]); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S["rho_ta"][str(z)])[0].max(); rta = rs[i]; Cta = Mp[i]; Mta = M[i]
    lMb = math.log10((1 - FB) * Mta / XS)
    A = dict(lMb=lMb, rta=float(rta), Nta=int(i + 1), eps=float(s["eps"]), cells={})
    for ft in FOOTS:
        for k in KS:
            Rk, dem, sref = rowval(ft, z, k, lMb); ins = r < Rk
            F = float(m[ins].sum() / Cta); fk = float(m[ins & (s["nperi"] >= k)].sum() / m[ins].sum()) if ins.any() else float("nan")
            A["cells"][(ft, k)] = dict(Rk=Rk, F=F, D=XS * F / dem, f=fk, nin=int(ins.sum()), s_ref=sref)
    return A
def loadf(f):
    if not os.path.exists(f): return None
    z = np.load(f, allow_pickle=True); return z["meta"].item(), z["snaps"].item()
CFG = {"R0": (44, "1", 44, "c3"), "R2": (58, "0.444444", 58, "fix"), "N2b": (92, "0.444444", 58, "fix"), "E3": (66, "0.296296", 58, "fix")}
def tag(kind, T, s, cid):
    Ng, e, modes, mp = CFG[cid]; return f"cla4_{kind}_T{T:g}_s{s}_N{Ng}_e{float(e):g}_m{modes}" + ("_fix" if mp == "fix" else "") + ".npz"
S4 = setup(CLA4); S3 = setup(CLA3); S2 = setup(CLA2); SME = json.load(open(os.path.join(HERE, "cla4_setup.json")))
RES = dict(lane="ESW1", part="A", criteria_sha256=SHA, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

# ---------------- KA-A4: copies byte-identical
ka4 = {f: sha(os.path.join(HERE, f)) == sha(os.path.join(CLA4, f)) for f in ("cla4_setup.json", "cla4_nbody.py", "cla4_kernel.py")}
KA = dict(KA_A1=KA1["pass_"], KA_A4=all(ka4.values()))
P(f"KA-A1 rows (k 2, 3 vs RRG1): {'PASS' if KA1['pass_'] else 'FAIL'} (max rel {KA1['max_rel']:.1e}); KA-A4 copies byte-identical {ka4} -> {'PASS' if KA['KA_A4'] else 'FAIL'}")

# ---------------- graded set: exact kernel
SEEDS = {9.4: (0, 8, 16, 19, 21, 23), 9.0: (1, 3, 6, 8)}
AN = {}
for T, seeds in SEEDS.items():
    for s in seeds:
        for cid in CFG:
            f4 = os.path.join(CLA4, "runs", tag("H", T, s, cid)); fm = os.path.join(HERE, "runs", tag("H", T, s, cid))
            src = "CLA4" if os.path.exists(f4) else "ESW1" if os.path.exists(fm) else None
            if src is None: continue
            run = loadf(f4 if src == "CLA4" else fm)
            for z in ZS: AN[(T, s, cid, z)] = dict(analyse(run, z, S4), src=src)
for cid in ("R0", "R2"):
    run = loadf(os.path.join(CLA4, "runs", tag("S", 9.4, 0, cid)))
    if run is not None:
        for z in ZS: AN[("S", 0, cid, z)] = dict(analyse(run, z, S4), src="CLA4")
P("\nexact-kernel runs at their own mass: logMb, N(<r_ta), eps | canonical D_1 / D_2 / D_3, f_1 | alt D_1 / D_2 / D_3")
for key in sorted(AN, key=lambda t: (str(t[0]), t[1], list(CFG).index(t[2]), t[3])):
    A = AN[key]; c = [A["cells"][("canonical", k)] for k in KS]; a = [A["cells"][("alt", k)] for k in KS]
    P(f"  T {key[0]} s{key[1]:<2} {key[2]:<3} z {key[3]} [{A['src']}]: logMb {A['lMb']:.3f} N {A['Nta']} eps {A['eps']:.3f} | can {c[0]['D']:.3f} / {c[1]['D']:.3f} / {c[2]['D']:.3f} "
      f"f_1 {c[0]['f']:.3f} (R_1 {c[0]['Rk']:.1f} kpc) | alt {a[0]['D']:.3f} / {a[1]['D']:.3f} / {a[2]['D']:.3f}")
RES["runs"] = {"|".join(map(str, k)): dict(lMb=v["lMb"], Nta=v["Nta"], eps=v["eps"], src=v["src"], cells={f"{c[0]}|k{c[1]}": w for c, w in v["cells"].items()}) for k, v in AN.items()}

# ---------------- KA-A2: k = 2, 3 equal cla4_grade.json
G4 = json.load(open(os.path.join(CLA4, "cla4_grade.json")))["runs"]; d2 = 0.0; n2 = 0
for key, v in G4.items():
    p = key.split("|")
    if p[0] != "H" or float(p[4]) != 0.0: continue
    T, s, cid, z = float(p[1]), int(p[2]), p[3], float(p[5])
    if (T, s, cid, z) not in AN or AN[(T, s, cid, z)]["src"] != "CLA4": continue
    for ft in FOOTS:
        for k in (2, 3):
            d2 = max(d2, abs(AN[(T, s, cid, z)]["cells"][(ft, k)]["D"] / v["cells"][f"{ft}|k{k}"]["D"] - 1)); n2 += 1
KA["KA_A2"] = bool(n2 >= 4 * 26 and d2 <= 1e-9)
P(f"\nKA-A2 (k 2, 3 reproduce cla4_grade.json): {n2} values, max rel {d2:.1e} -> {'PASS' if KA['KA_A2'] else 'FAIL'}")
# ---------------- KA-A3: copied code re-run of CLA4 H 9.4 s0 R0
fr = os.path.join(HERE, "runs", "rerun_KA_A3", tag("H", 9.4, 0, "R0"))
if os.path.exists(fr):
    rr = loadf(fr); d3 = 0.0
    for z in ZS:
        Ar = analyse(rr, z, S4); Ao = AN[(9.4, 0, "R0", z)]
        for ft in FOOTS:
            for k in (1, 2, 3):
                dd = abs(math.log10(Ar["cells"][(ft, k)]["D"] / Ao["cells"][(ft, k)]["D"]))
                if k in (2, 3): d3 = max(d3, dd)
                P(f"KA-A3 z {z} [{ft}] k {k}: re-run D {Ar['cells'][(ft, k)]['D']:.5f} vs CLA4 {Ao['cells'][(ft, k)]['D']:.5f} ({dd:.4f} dex)")
    KA["KA_A3"] = bool(d3 <= 0.005); P(f"KA-A3 max |dlog D| (k 2, 3) {d3:.4f} dex -> {'PASS' if KA['KA_A3'] else 'FAIL'}")
else:
    KA["KA_A3"] = None; P("KA-A3: re-run not present (NOT RUN)")
RES["known_answers"] = KA

# ---------------- cells
def l1(key, ft): return math.log10(AN[key]["cells"][(ft, 1)]["D"])
def cell(ft, T, z, mult=1.0, Ssub=False):
    seeds = [s for s in SEEDS[T] if (T, s, "E3", z) in AN and (T, s, "R2", z) in AN]
    need = 6 if T == 9.4 else 4
    if len(seeds) < need: return dict(word="NOT RESOLVED (TOO FEW SEEDS)", seeds=seeds)
    if Ssub:
        dS = AN[("S", 0, "R2", z)]["cells"][(ft, 1)]["D"]; Dm = np.array([dS] * len(seeds)) * mult; lm = np.array([AN[("S", 0, "R2", z)]["lMb"]] * len(seeds)); st = 0.0
    else:
        Dm = np.array([AN[(T, s, "E3", z)]["cells"][(ft, 1)]["D"] for s in seeds]) * mult; lm = np.array([AN[(T, s, "E3", z)]["lMb"] for s in seeds])
        st = float(np.mean([l1((T, s, "E3", z), ft) - l1((T, s, "R2", z), ft) for s in seeds]))
    Dmed = float(np.median(Dm)); Dcor = float(np.median(Dm * 10 ** (-BETA * (lm - T))))
    if min(Dmed, Dcor) >= LO and max(Dmed, Dcor) <= HI and min(Dmed, Dcor) * 10 ** min(st, 0) >= LO: w = "DELIVERED"
    elif Dmed < LO and Dmed * 10 ** max(st, 0) < LO: w = "SHORT"
    elif Dmed > HI and Dcor > HI: w = "OVERSUPPLIED"
    else: w = "NOT RESOLVED"
    rep = {}
    for a, b in (("R0", "R2"), ("R2", "N2b")):
        ss = [s for s in SEEDS[T] if (T, s, a, z) in AN and (T, s, b, z) in AN]
        if ss: rep[f"{a}->{b}"] = dict(mean_dex=float(np.mean([l1((T, s, b, z), ft) - l1((T, s, a, z), ft) for s in ss])), n=len(ss))
    for cid in ("R0", "R2", "N2b"):
        ss = [s for s in SEEDS[T] if (T, s, cid, z) in AN]
        if ss: rep[f"median_{cid}"] = dict(D=float(np.median([AN[(T, s, cid, z)]["cells"][(ft, 1)]["D"] for s in ss])), n=len(ss))
    return dict(word=w, seeds=seeds, Dmed=Dmed, Dcor=Dcor, step_R2_E3=st, D_next_med=Dmed * 10 ** min(st, 0), D_per_seed=Dm.tolist(), lMb=lm.tolist(),
                f1_med=float(np.median([AN[(T, s, "E3", z)]["cells"][(ft, 1)]["f"] for s in seeds])) if not Ssub else None, reported=rep)
# ---------------- 10.45 check (CLA2 gate-passing, flagged: old kernel, rung 0)
AN2 = {}
for s in (10, 13, 17):
    run = loadf(os.path.join(CLA2, "runs", f"cla2_H_M10.45_s{s}_N44_e1.npz"))
    for z in ZS: AN2[(s, z)] = analyse(run, z, S2)
def normal(ft, mult=1.0):
    med = {z: float(np.median([AN2[(s, z)]["cells"][(ft, 1)]["D"] for s in (10, 13, 17)])) * mult for z in ZS}
    w = "NORMAL OVERSUPPLIED" if any(v > HI for v in med.values()) else "NORMAL IN BAND" if all(LO <= v <= HI for v in med.values()) else "NORMAL SHORT"
    return dict(word=w, median=med)
def aword(cells, nrm):
    ws = [c["word"] for c in cells.values()]
    if all(w == "DELIVERED" for w in ws) and nrm["word"] != "NORMAL OVERSUPPLIED": return "DWARFS DELIVERED"
    if any(w == "SHORT" for w in ws): return "DWARFS SHORT"
    if any(w == "OVERSUPPLIED" for w in ws) or nrm["word"] == "NORMAL OVERSUPPLIED": return "OVERSUPPLIED"
    return "NOT RESOLVED"
RES["cells"] = {}; RES["normal_10p45"] = {}; RES["A_word"] = {}; RES["mutate_A"] = {}
for ft in FOOTS:
    P(f"\n=== [{ft}] part A cells (k = 1; finest rung E3, previous R2) ===")
    cells = {f"{T}|z{z}": cell(ft, T, z) for T in (9.4, 9.0) for z in ZS}
    for key, c in cells.items():
        if "Dmed" in c:
            P(f"[{ft}] {key}: seeds {c['seeds']}; D_1(E3) median {c['Dmed']:.3f}, mass-corrected {c['Dcor']:.3f}; step R2 -> E3 {c['step_R2_E3']:+.4f} dex "
              f"({100 * (10 ** c['step_R2_E3'] - 1):+.1f} %); next-step median {c['D_next_med']:.3f}; f_1 {c['f1_med']:.3f} -> {c['word']}")
            P(f"[{ft}] {key}   per seed (own logMb): " + ", ".join(f"s{s} {d:.3f} ({m:.2f})" for s, d, m in zip(c["seeds"], c["D_per_seed"], c["lMb"])))
            P(f"[{ft}] {key}   reported: " + "; ".join(f"{k} {v['mean_dex']:+.4f} dex (n {v['n']})" if "mean_dex" in v else f"{k} {v['D']:.3f} (n {v['n']})" for k, v in c["reported"].items()))
        else: P(f"[{ft}] {key}: {c['word']} (seeds with E3 and R2: {c['seeds']})")
    nrm = normal(ft)
    P(f"[{ft}] 10.45 check (CLA2 draws 10, 13, 17; old kernel, rung 0): median D_1 z 0 {nrm['median'][0.0]:.3f}, z 0.3 {nrm['median'][0.3]:.3f} -> {nrm['word']}")
    for s in (10, 13, 17):
        P(f"[{ft}]   10.45 s{s}: " + "; ".join(f"z {z}: logMb {AN2[(s, z)]['lMb']:.3f} D_1 / D_2 / D_3 {AN2[(s, z)]['cells'][(ft, 1)]['D']:.3f} / {AN2[(s, z)]['cells'][(ft, 2)]['D']:.3f} / {AN2[(s, z)]['cells'][(ft, 3)]['D']:.3f}" for z in ZS))
    aw = aword(cells, nrm); P(f"[{ft}] A WORD: {aw}")
    # MUTATE
    m1 = aword({k: cell(ft, float(k.split('|')[0]), float(k.split('|')[1][1:]), mult=2.5) for k in cells}, normal(ft, 2.5))
    m2c = dict(cells); m2c.update({f"9.4|z{z}": cell(ft, 9.4, z, Ssub=True) for z in ZS}); m2 = aword(m2c, nrm)
    appl = "MU-A1" if aw in ("DWARFS SHORT", "NOT RESOLVED") else "MU-A2"; mw = m1 if appl == "MU-A1" else m2
    bites = mw != aw
    P(f"[{ft}] MUTATE MU-A1 (supply x 2.5): {m1}; MU-A2 (S for H at 9.4): {m2}; applicable {appl} -> {'BITES' if bites else 'DOES NOT BITE'}")
    RES["cells"][ft] = cells; RES["normal_10p45"][ft] = nrm; RES["A_word"][ft] = aw; RES["mutate_A"][ft] = dict(MU_A1=m1, MU_A2=m2, applicable=appl, bites=bool(bites))

# ---------------- flagged regrades (reported only)
P("\nflagged regrades (reported only, never graded): CLA3 runs (old torch kernel; rung-2 frequency-map defect) and CLA2 9.4 runs (old kernel)")
FL = {}
for f in sorted(os.listdir(os.path.join(CLA3, "runs"))):
    if not f.startswith("cla3_H_") or not f.endswith(".npz"): continue
    run = loadf(os.path.join(CLA3, "runs", f))
    for z in ZS:
        A = analyse(run, z, S3); FL[f"CLA3|{f}|{z}"] = {ft: [A["cells"][(ft, k)]["D"] for k in KS] + [A["lMb"]] for ft in FOOTS}
for s in (1, 5, 6, 7, 10, 11, 13, 15, 21, 22, 26, 27, 28, 29, 31, 34):
    f = os.path.join(CLA2, "runs", f"cla2_H_M9.4_s{s}_N44_e1.npz")
    if not os.path.exists(f): continue
    run = loadf(f)
    for z in ZS:
        A = analyse(run, z, S2); FL[f"CLA2|{os.path.basename(f)}|{z}"] = {ft: [A["cells"][(ft, k)]["D"] for k in KS] + [A["lMb"]] for ft in FOOTS}
for key, v in FL.items():
    P(f"  {key}: logMb {v['canonical'][3]:.3f} | can D_1 / D_2 / D_3 {v['canonical'][0]:.3f} / {v['canonical'][1]:.3f} / {v['canonical'][2]:.3f} | alt {v['alt'][0]:.3f} / {v['alt'][1]:.3f} / {v['alt'][2]:.3f}")
def flsum(lab, T, band=0.15, z=0.0):
    rows = [v for k, v in FL.items() if k.startswith(lab) and k.endswith(f"|{z}") and abs(v["canonical"][3] - T) <= band]
    return {ft: dict(n=len(rows), median_D1=float(np.median([r[ft][0] for r in rows])) if rows else None, median_D2=float(np.median([r[ft][1] for r in rows])) if rows else None) for ft in FOOTS}
FLS = {f"{lab} T{T} z{z}": flsum(lab + "|", T, z=z) for lab in ("CLA3", "CLA2") for T in (9.4, 9.0) for z in ZS}
for k, v in FLS.items(): P(f"  [flagged summary] {k} (|logMb - T| <= 0.15): " + "; ".join(f"{ft} n {w['n']} med D_1 {w['median_D1']:.3f} D_2 {w['median_D2']:.3f}" if w['n'] else f"{ft} n 0" for ft, w in v.items()))
RES["flagged"] = FL; RES["flagged_summary"] = FLS

# ---------------- lane words (if part B is graded)
KA_OK = all(v is True for v in KA.values())
BG = os.path.join(HERE, "esw1b_grade.json")
RES["lane_words"] = {}
if os.path.exists(BG):
    B = json.load(open(BG))["footings"]
    for ft in FOOTS:
        lab = B[ft]["labels"]["H1"]["label"]; bmu = B[ft]["twins"]["MU"].get("bites")
        bh = lab.startswith("FOREST ROW HOLDS"); bf = lab.startswith("FOREST ROW FAILS"); aw = RES["A_word"][ft]
        ap = aw == "DWARFS DELIVERED"; af = aw in ("DWARFS SHORT", "OVERSUPPLIED")
        if not KA_OK or not RES["mutate_A"][ft]["bites"] or bmu is not True or (not bh and not bf and "known answer" in str(B[ft]["labels"]["H1"].get("no_verdict_cause"))):
            w = "NO VERDICT"
        elif ap and bh: w = "EARLY SWITCH WORKS"
        elif ap and bf: w = "DWARFS DELIVERED BUT FOREST BROKEN"
        elif af and bh: w = "FOREST HOLDS BUT DWARFS SHORT" + (" (A: OVERSUPPLIED)" if aw == "OVERSUPPLIED" else "")
        elif af and bf: w = "BOTH FAIL"
        else: w = f"NOT RESOLVED (A {aw}; B {lab})"
        RES["lane_words"][ft] = dict(word=w, A=aw, B=lab, B_MU_bites=bmu, KA_A_ok=KA_OK)
        P(f"\n[{ft}] LANE WORD: {w}   (A: {aw}; B: H1 {lab}; KA-A {KA}; MUTATE A bites {RES['mutate_A'][ft]['bites']}, B MU bites {bmu})")
else:
    P("\nlane words: part B not graded yet")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "esw1_gradeA.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "esw1_gradeA.out"), "w").write("\n".join(OUT) + "\n")
