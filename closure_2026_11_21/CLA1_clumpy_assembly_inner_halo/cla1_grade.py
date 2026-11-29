#!/usr/bin/env python3
"""CLA1 grader (FROZEN_CRITERIA.md sections 1-5; AMENDMENTS.md A1): KA1-KA5, convergence, D_k / f_k per cell (H medians,
S control), words per footing, MUTATE MU1-MU3, per-seed words.  nice -n 19 python3 -B cla1_grade.py -> cla1_grade.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, glob
import numpy as np
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "runs"); OUT = []; MOUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
S = json.load(open(os.path.join(HERE, "cla1_setup.json"))); C = S["cosmo"]
FB, XS = S["FB_ref"], S["XS"]; rho_m0 = C["Om"] * C["rhoc0"]; h = C["h"]
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
FOOTS = ("canonical", "alt"); KIDS = (9.4, 10.45, 10.7, 10.9); ZS = (0.0, 0.3); KS = (2, 3); LO, HI = 0.794, 1.26
def Xlaw(x): return (math.sqrt(1 + 4 * x * x) - 1) / 2
def zkey(z): return f"z{z}"
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
RES = dict(lane="CLA1", criteria_sha256=SHA, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
P(f"CLA1 grader; criteria sha256 {SHA}")

def load(kind, lM, seed, Ng, e):
    f = os.path.join(RUNS, f"cla1_{kind}_M{lM:g}_s{seed}_N{Ng}_e{e:g}.npz")
    if not os.path.exists(f): return None
    z = np.load(f, allow_pickle=True); return z["meta"].item(), z["snaps"].item()

def analyse(run, z):
    meta, sn = run; s = sn[zkey(z)]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]; ms = m[o]
    Mp = np.cumsum(ms); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S["rho_ta"][str(z)])[0].max(); rta = rs[i]; Mta = M[i]; Cta = Mp[i]
    lMb = math.log10((1 - FB) * Mta / XS)
    def F(y): return float(m[r < y * rta].sum() / Cta)
    def fk(y, k):
        ins = r < y * rta; return float(m[ins & (s["nperi"] >= k)].sum() / m[ins].sum())
    a = s["a"]; ok = dens >= 200 * rho_m0 * a ** -3; ok[:50] = False
    i2 = np.where(ok)[0].max(); r200 = rs[i2]; M200 = M[i2]
    return dict(r=r, rta=rta, Mta=Mta, lMb=lMb, F=F, fk=fk, r200=r200, M200=M200, eps=s["eps"], rs=rs, Mp=Mp, Mbt=s["Mbt"], m=m)

def nfw_check(A):
    mn = lambda y: np.log(1 + y) - y / (1 + y)
    rr = np.geomspace(4 * A["eps"], A["r200"], 30); Mr = np.interp(rr, A["rs"], A["Mp"]) + A["Mbt"]
    def res(c): return np.log10(A["M200"] * mn(c * rr / A["r200"]) / mn(c)) - np.log10(Mr)
    o = minimize_scalar(lambda lc: np.sum(res(10 ** lc) ** 2), bounds=(0, 1.8), method="bounded"); c = 10 ** o.x
    rms = float(np.sqrt(np.mean(res(c) ** 2)))
    cd = 10.14 * (A["M200"] * h / 2e12) ** -0.081
    edges = np.geomspace(0.07 * A["r200"], 0.17 * A["r200"], 6); cnt = np.histogram(A["r"], edges, weights=A["m"])[0]
    rho = cnt / (4 * math.pi / 3 * np.diff(edges ** 3)); rc = np.sqrt(edges[1:] * edges[:-1])
    sl = float(np.polyfit(np.log(rc), np.log(rho), 1)[0])
    return dict(c=float(c), c_duffy=float(cd), rms=rms, slope=sl)

# ---------------- known answers from the setup
ka = dict(S["known_answers"])
P(f"KA1 (bookkeeping) {'PASS' if ka['KA1'] else 'FAIL'}; KA2 (Delta_ta ODE) {'PASS' if ka['KA2'] else 'FAIL'} (A1: fails at z 0.3, "
  f"8.520 vs 10.101); KA3 (sigma8 {C['sigma8']:.4f}) {'PASS' if ka['KA3'] else 'FAIL'}")

# ---------------- runs
GROUPS = (9.4, 10.7); SEEDS = (0, 1, 2)
H = {(g, s): load("H", g, s, 40, 1) for g in GROUPS for s in SEEDS}
SP = {g: load("S", g, 0, 40, 1) for g in GROUPS}
missing = [k for k, v in H.items() if v is None] + [g for g, v in SP.items() if v is None]
if missing: P(f"missing runs: {missing}")
AN = {(g, s, z): analyse(H[(g, s)], z) for (g, s) in H if H[(g, s)] is not None for z in ZS}
ANS = {(g, z): analyse(SP[g], z) for g in GROUPS if SP[g] is not None for z in ZS}
P("\nruns (z: r_ta kpc, M_ta, log M_b(run), r200m kpc):")
for (g, s, z), A in sorted(AN.items()):
    P(f"  H group {g} seed {s} z {z}: r_ta {A['rta']:.1f} M_ta {A['Mta']:.3e} logMb {A['lMb']:.3f} r200m {A['r200']:.1f} N(<r_ta) {int(np.sum(A['r'] < A['rta']))} eps {A['eps']:.2f}")
for (g, z), A in sorted(ANS.items()):
    P(f"  S group {g} z {z}: r_ta {A['rta']:.1f} M_ta {A['Mta']:.3e} logMb {A['lMb']:.3f} r200m {A['r200']:.1f}")

# KA4
ka4rows = []; ok4 = True
for g in GROUPS:
    cs = []; cds = []; sls = []
    for s in SEEDS:
        if (g, s, 0.0) not in AN: continue
        n = nfw_check(AN[(g, s, 0.0)]); ka4rows.append(dict(group=g, seed=s, **n)); cs.append(n["c"]); cds.append(n["c_duffy"]); sls.append(n["slope"])
        ok4 &= n["rms"] <= 0.05
        P(f"KA4 H {g} seed {s}: NFW c_200m {n['c']:.2f} (Duffy {n['c_duffy']:.2f}), rms log10 resid {n['rms']:.4f}, slope [0.08, 0.15] r200m {n['slope']:.2f}")
    if cs:
        rc = np.median(cs) / np.median(cds); ms = np.median(sls)
        okg = (1 / 1.6 <= rc <= 1.6) and (-2.3 <= ms <= -1.3); ok4 &= okg
        P(f"KA4 group {g}: median c / Duffy {rc:.3f}, median slope {ms:.2f} -> {'PASS' if okg else 'FAIL'}")
ka["KA4"] = bool(ok4 and len(ka4rows) == 6)
for g in GROUPS:
    if (g, 0.0) in ANS:
        n = nfw_check(ANS[(g, 0.0)]); P(f"  (S control {g}: NFW c {n['c']:.2f}, rms {n['rms']:.4f}, slope {n['slope']:.2f}; reported)")

# KA5 replica
R = load("R", 10.45, 0, 40, 1); RTN = {(0.0, 2): 0.2656, (0.0, 3): 0.2443, (0.3, 2): 0.1822, (0.3, 3): 0.1882}
if R is not None:
    meta, sn = R; Mb = 10 ** 10.45; m = meta["mass"]; ok5 = True; rows5 = {}
    for z in ZS:
        s = sn[zkey(z)]; r0 = np.sqrt((s["x"] ** 2).sum(1)); rc = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1))
        if z == 0.0:
            qta = float(m[s["turned"]].sum() / Mb); okq = abs(qta / 59.32 - 1) <= 0.15; ok5 &= okq
            P(f"KA5 replica turned-around dust {qta:.2f} M_b (RTN1 / CSD1 59.32) -> {'PASS' if okq else 'FAIL'}")
        for k in KS:
            row = RRG[f"canonical|z{z}|k{k}|10.45"]; Dk = float(m[r0 < row["R_k_kpc"]].sum() / Mb / Xlaw(row["x_k"]))
            Dc = float(m[rc < row["R_k_kpc"]].sum() / Mb / Xlaw(row["x_k"]))
            fk = float((s["nperi"][r0 < row["R_k_kpc"]] >= k).mean())
            okc = 0.5 <= Dk / RTN[(z, k)] <= 2.0; ok5 &= okc; rows5[f"z{z}k{k}"] = dict(D=Dk, D_centre=Dc, RTN1=RTN[(z, k)], f_k=fk)
            P(f"KA5 replica z {z} k {k}: D {Dk:.4f} (about the tracked centre {Dc:.4f}) vs RTN1 {RTN[(z, k)]:.4f}, ratio {Dk / RTN[(z, k)]:.2f}; "
              f"f_k {fk:.3f} -> {'PASS' if okc else 'FAIL'}")
    ka["KA5"] = bool(ok5); RES["replica"] = rows5
else:
    ka["KA5"] = False; P("KA5: replica run missing -> FAIL")
KA_OK = all(ka.values()); RES["known_answers"] = ka
P(f"known answers: {ka} -> {'ALL PASS' if KA_OK else 'FAILURE -> lane NO VERDICT'}")

# ---------------- convergence (group 10.7 seed 0)
base = H.get((10.7, 0)); conv = dict(N52=load("H", 10.7, 0, 52, 1), e2=load("H", 10.7, 0, 40, 2), N32=load("H", 10.7, 0, 32, 1))
CONV_OK = True; convrows = []
for lab, run in conv.items():
    if run is None or base is None:
        P(f"convergence {lab}: run missing"); CONV_OK &= lab == "N32"; continue
    for z in ZS:
        Ab = analyse(base, z); Ar = analyse(run, z)
        for k in KS:
            row = RRG[f"canonical|z{z}|k{k}|10.7"]; y = row["x_k"] / row["x_ta"]
            rF = Ar["F"](y) / Ab["F"](y) - 1; dfk = Ar["fk"](y, k) - Ab["fk"](y, k)
            good = abs(rF) <= 0.10 and abs(dfk) <= 0.10
            if lab != "N32": CONV_OK &= good
            convrows.append(dict(run=lab, z=z, k=k, y=y, F_base=Ab["F"](y), F_run=Ar["F"](y), rel=rF, f_base=Ab["fk"](y, k), f_run=Ar["fk"](y, k)))
            P(f"convergence {lab} z {z} k {k} (y {y:.4f}): F {Ab['F'](y):.4f} -> {Ar['F'](y):.4f} ({100 * rF:+.1f} %); f_k {Ab['fk'](y, k):.3f} -> {Ar['fk'](y, k):.3f}"
              f"{'' if lab == 'N32' else (' ok' if good else ' FAIL')}")
P(f"convergence (N52, eps x 2): {'PASS' if CONV_OK else 'FAIL -> NOT RESOLVED'}")
RES["convergence"] = dict(rows=convrows, pass_=bool(CONV_OK))

# ---------------- cells
def cell_values(ft, source="H", kk=None, seeds=SEEDS):
    out = {}
    for z in ZS:
        for k in KS:
            ke = k if kk is None else kk
            for lM in KIDS:
                row = RRG[f"{ft}|z{z}|k{k}|{lM}"]; y = row["x_k"] / row["x_ta"]; dem = Xlaw(row["x_k"])
                gl, gF, gf = [], [], []
                for g in GROUPS:
                    if source == "H":
                        As = [AN[(g, s, z)] for s in seeds if (g, s, z) in AN]
                    else:
                        As = [ANS[(g, z)]] if (g, z) in ANS else []
                    if not As: continue
                    gl.append(np.median([A["lMb"] for A in As])); gF.append(np.median([A["F"](y) for A in As]))
                    gf.append(np.median([A["fk"](y, ke) for A in As]))
                o = np.argsort(gl); gl, gF, gf = np.array(gl)[o], np.array(gF)[o], np.array(gf)[o]
                Fc = float(np.interp(lM, gl, gF)); fc = float(np.interp(lM, gl, gf))
                out[(z, k, lM)] = dict(y=y, demand=dem, F=Fc, D=XS * Fc / dem, f=fc, Dx=XS * Fc * fc / dem, C_R=row["C_R_k"], D_ref=row["C_R_k"] / dem)
    return out

def word(cells, mult=1.0, amount_only=False, key="D"):
    D = np.array([v[key] * mult for v in cells.values()]); f = np.array([v["f"] for v in cells.values()])
    if np.any(D < LO): return "STILL SHORT"
    if np.any(D > HI): return "OVERSUPPLIED"
    if amount_only: return "IN BAND"
    if np.any(f < LO): return "DELIVERS AMOUNT BUT TOO LITTLE CROSSED"
    return "HIERARCHICAL ASSEMBLY DELIVERS"

RES["cells"] = {}; RES["words"] = {}; RES["mutate"] = {}; RES["per_seed"] = {}
for ft in FOOTS:
    cH = cell_values(ft); cS = cell_values(ft, "S"); c5 = cell_values(ft, kk=5)
    P(f"\n=== [{ft}] cells: D_k(H, median of 3 seeds) | D_k(S) | reference D (RRG1) | f_k(H) | f_k(S) | D_k^x = D f (H) ===")
    for (z, k, lM), v in cH.items():
        s = cS[(z, k, lM)]
        P(f"  z {z} k {k} logMb {lM:5.2f} | y {v['y']:.4f} demand {v['demand']:6.2f} | D_H {v['D']:.3f} | D_S {s['D']:.3f} | ref {v['D_ref']:.3f} | "
          f"f_H {v['f']:.3f} | f_S {s['f']:.3f} | Dx_H {v['Dx']:.3f}")
        RES["cells"][f"{ft}|z{z}|k{k}|{lM}"] = dict(H=v, S=s, f5_H=c5[(z, k, lM)]["f"])
    w = word(cH); ws = word(cS); wx = word(cH, key="Dx", amount_only=True)
    Dv = [v["D"] for v in cH.values()]; fv = [v["f"] for v in cH.values()]
    P(f"[{ft}] H: D {min(Dv):.3f}-{max(Dv):.3f}, f_k {min(fv):.3f}-{max(fv):.3f}; cells < 0.794: {sum(d < LO for d in Dv)}, > 1.26: {sum(d > HI for d in Dv)}, "
      f"f < 0.794: {sum(x < LO for x in fv)}")
    P(f"[{ft}] graded word (H): {w}")
    P(f"[{ft}] S control word: {ws}; D_k^x word (rules 3-4): {wx}")
    pw = []
    for s in SEEDS:
        if all((g, s, z) in AN for g in GROUPS for z in ZS): pw.append(word(cell_values(ft, seeds=(s,))))
    P(f"[{ft}] per-seed words: {pw}")
    m1 = ws; m2 = word(cH, mult=2.5); m3 = word(c5)
    appl = "MU2" if w == "STILL SHORT" else "MU1"; mw = m2 if appl == "MU2" else m1; bites = mw != w
    MOUT.append(f"[{ft}] main {w}; MU1 (S in place of H) {m1}; MU2 (supply x 2.5) {m2}; MU3 (k -> 5, reported) {m3}; applicable {appl} -> {'BITES' if bites else 'DOES NOT BITE'}")
    P("[MUTATE] " + MOUT[-1])
    RES["words"][ft] = w; RES["mutate"][ft] = dict(MU1=m1, MU2=m2, MU3=m3, applicable=appl, bites=bool(bites))
    RES["per_seed"][ft] = pw; RES[f"S_word_{ft}"] = ws; RES[f"Dx_word_{ft}"] = wx
BITE = all(v["bites"] for v in RES["mutate"].values())
if not KA_OK or not BITE: lw = "NO VERDICT"
elif not CONV_OK: lw = "NOT RESOLVED"
else: lw = {ft: RES["words"][ft] for ft in FOOTS}
RES["lane_word"] = lw
P(f"\nLANE WORD: {lw}  (known answers {'pass' if KA_OK else 'FAIL'}; MUTATE {'bites' if BITE else 'does not bite'}; convergence {'pass' if CONV_OK else 'FAIL'})")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "cla1_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "cla1_grade.out"), "w").write("\n".join(OUT) + "\n")
open(os.path.join(HERE, "cla1_grade_MUTATE.out"), "w").write("\n".join(MOUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
