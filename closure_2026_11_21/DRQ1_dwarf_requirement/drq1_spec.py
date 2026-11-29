#!/usr/bin/env python3
"""DRQ1 (FROZEN_CRITERIA.md): requirement sheet for the missing dwarf ingredient.
Part 1 deficit sizing (CLA4 exact-kernel runs primary; CLA3 / CLA2 flagged), radius range; part 2 scaling; part 3 the
paper numbers behind the candidate words; part 4 the falsification numbers; known answers; MUTATE (--mutate: demand x 0.6).
Reads other lanes' runs / json read only. Light CPU only.
  nice -n 19 python3 -I -B drq1_spec.py [--mutate] -> drq1_spec[_MUTATE].json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from scipy.optimize import brentq
MUT = "--mutate" in sys.argv; DEM = 0.6 if MUT else 1.0; SUF = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.abspath(os.path.join(HERE, ".."))
CLA4 = os.path.join(CL, "CLA4_relaxation_or_physics"); CLA3 = os.path.join(CL, "CLA3_clumpy_dwarf_delivery")
CLA2 = os.path.join(CL, "CLA2_clumpy_assembly_clean"); ESW1 = os.path.join(CL, "ESW1_early_switch_k1")
RRG1 = os.path.join(CL, "RRG1_rearrangement_budget")
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
P(f"DRQ1 spec; criteria sha256 {SHA}; {'MUTATE MU1 (demand x 0.6)' if MUT else 'main run'}")
S4 = json.load(open(os.path.join(CLA4, "cla4_setup.json"))); S3 = json.load(open(os.path.join(CLA3, "cla3_setup.json")))
C = S4["cosmo"]; G, H0, Om, OL, rhoc0 = C["G"], C["H0"], C["Om"], C["OL"], C["rhoc0"]
XS = S4["XS"]; FB = S4["FB_ref"]; FB_REC = 5.41 / XS
RR = json.load(open(os.path.join(RRG1, "rrg1_budget.json")))["rows"]
RR1 = json.load(open(os.path.join(ESW1, "esw1_rows.json")))["rows"]
FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (2, 3); LO, HI = 0.794, 1.26
GRID = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5)
def X(x): return (np.sqrt(1 + 4 * np.asarray(x, float) ** 2) - 1) / 2
def row(ft, z, k, lMb):
    src = RR1 if k == 1 else RR
    rr = [src[f"{ft}|z{z}|k{k}|{g}"] for g in GRID]
    li = lambda key: 10 ** float(np.interp(lMb, GRID, [math.log10(r[key]) for r in rr]))
    out = dict(Rk=li("R_k_kpc"), dem=float(np.interp(lMb, GRID, [r["demand"] for r in rr])) * DEM,
               rM=rr[2]["R_k_kpc"] / rr[2]["x_k"] * 10 ** ((lMb - 9.4) / 2))
    if k != 1: out["Rzv"] = li("R_zv_kpc")
    return out
def lawC(r, rM): return DEM * X(np.asarray(r) / rM)               # law's held charge inside r, in M_b
def t_of_a(a): return 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / Om) * a ** 1.5)
def gm(v): return float(np.exp(np.mean(np.log(v))))

def loadf(f):
    z = np.load(f, allow_pickle=True); return z["meta"].item(), z["snaps"].item()
def analyse(run, z, S):
    meta, sn = run; s = sn[f"z{z}"]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]; ms = m[o]; npo = s["nperi"][o]
    Mp = np.cumsum(ms); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S["rho_ta"][str(z)])[0].max(); rta = rs[i]; Cta = Mp[i]; Mta = M[i]
    lMb = math.log10((1 - S["FB_ref"]) * Mta / S["XS"])
    Nn = np.arange(1, len(rs) + 1, dtype=float); Vc = np.sqrt(G * M / np.maximum(rs, 1e-6))
    trel = Nn / (8 * np.log(np.maximum(Nn, 2.0))) * 2 * math.pi * rs / Vc; age = t_of_a(s["a"])
    inn = np.arange(len(rs)) <= i; inn[:20] = False
    bad = np.where(inn & (trel < age))[0]; r_conv = float(rs[bad.max()]) if bad.size else float(rs[20])
    Fr = lambda R: float(ms[rs < R].sum() / Cta)
    A = dict(lMb=lMb, rta=float(rta), r_conv=r_conv, cells={}, rs=rs[:i + 1], cum=Mp[:i + 1] / Cta)
    for ft in FOOTS:
        for k in (1, 2, 3):
            w = row(ft, z, k, lMb); Rk, dem, rM = w["Rk"], w["dem"], w["rM"]
            F = Fr(Rk); D = XS * F / dem; c = dict(Rk=Rk, rM=rM, xk=Rk / rM, dem=dem, F=F, D=D)
            if k != 1:
                Rzv = min(w["Rzv"], float(rta)); shell = (rs >= Rk) & (rs < Rzv); out = (rs >= Rk) & (np.arange(len(rs)) <= i)
                c.update(Rzv=Rzv, A_zv=XS * float(ms[shell].sum() / Cta), A_ta=XS * float(ms[out].sum() / Cta),
                         Qx_zv=XS * float(ms[shell & (npo >= k)].sum() / Cta), Qx_ta=XS * float(ms[out & (npo >= k)].sum() / Cta),
                         r_src=float((rs[shell] * ms[shell]).sum() / ms[shell].sum()) if shell.any() else float("nan"),
                         Dr={f: XS * Fr(f * Rk) / float(lawC(f * Rk, rM)) for f in (0.25, 0.5, 1.0)},
                         D_zv=XS * Fr(Rzv) / float(lawC(Rzv, rM)), law_zv=float(lawC(Rzv, rM)))
            A["cells"][(ft, k)] = c
    return A

# ---------------- load CLA4 exact-kernel runs and CLA3 T 9.0 rung-0 runs
CFG = {"R0": (44, "1", 44, "c3"), "R2": (58, "0.444444", 58, "fix"), "N2b": (92, "0.444444", 58, "fix"), "E3": (66, "0.296296", 58, "fix")}
def tag(s, cid):
    Ng, e, modes, mp = CFG[cid]; return f"cla4_H_T9.4_s{s}_N{Ng}_e{float(e):g}_m{modes}" + ("_fix" if mp == "fix" else "") + ".npz"
SEEDS = (0, 8, 16, 19, 21, 23); AN = {}
for s in SEEDS:
    for cid in CFG:
        f = os.path.join(CLA4, "runs", tag(s, cid))
        if not os.path.exists(f): continue
        run = loadf(f)
        for z in ZS: AN[(s, cid, z)] = analyse(run, z, S4)
AN3 = {}
for f in sorted(os.listdir(os.path.join(CLA3, "runs"))):
    if f.startswith("cla3_H_T9_") and f.endswith("_N44_e1.npz"):
        run = loadf(os.path.join(CLA3, "runs", f)); s = int(f.split("_s")[1].split("_")[0])
        for z in ZS: AN3[(s, z)] = analyse(run, z, S3)
P(f"loaded CLA4 runs: {len(AN) // 2} (seed, rung) pairs; CLA3 T 9.0 rung-0 runs: {len(AN3) // 2}")
RES = dict(lane="DRQ1", mutate=MUT, criteria_sha256=SHA, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

# ---------------- known answers
KA = {}
def Dg(cid, ft, k, z=0.0, seeds=SEEDS): return gm([AN[(s, cid, z)]["cells"][(ft, k)]["D"] for s in seeds if (s, cid, z) in AN])
ref = {("canonical", "R0"): (0.949, 0.959), ("canonical", "R2"): (0.800, 0.771), ("canonical", "N2b"): (0.804, 0.776),
       ("canonical", "E3"): (0.627, 0.573), ("alt", "R0"): (0.861, 0.870), ("alt", "R2"): (0.726, 0.699), ("alt", "N2b"): (0.730, 0.704)}
got = {key: (round(Dg(key[1], key[0], 2), 3), round(Dg(key[1], key[0], 3), 3)) for key in ref}
ka1 = all(got[k] == ref[k] for k in ref) if not MUT else None
seedN2b = [round(AN[(s, "N2b", 0.0)]["cells"][("canonical", 2)]["D"], 3) for s in SEEDS]
ka1 = (ka1 and seedN2b == [0.601, 0.660, 1.055, 0.777, 0.967, 0.859]) if not MUT else None
P(f"KA1 CLA4 geometric means (D_2, D_3) {got}; per-seed N2b canonical D_2 {seedN2b} -> {'PASS' if ka1 else 'FAIL' if ka1 is not None else 'n/a (MUTATE)'}")
r94 = RR["canonical|z0.0|k2|9.4"]; ka2 = (round(float(X(r94["x_k"])), 3) == 21.408 == round(r94["demand"], 3) and round(r94["demand"] - r94["C_R_k"], 3) == 4.716)
P(f"KA2 RRG1 row canonical z 0 k 2 9.4: X(x_k) {float(X(r94['x_k'])):.3f}, demand {r94['demand']:.3f}, demand - C_R_k {r94['demand'] - r94['C_R_k']:.3f} -> {'PASS' if ka2 else 'FAIL'}")
F3 = json.load(open(os.path.join(CLA3, "cla3_grade.json")))["fits"]; F2 = json.load(open(os.path.join(CLA2, "cla2_posthoc_P1.json")))
ka3 = (round(F3["canonical|9.0|0.0|2"]["D_fit"], 3), round(F3["canonical|9.0|0.0|3"]["D_fit"], 3), round(F2["canonical|10.45|z0.0|k2"]["D_at_target"], 3), round(F2["canonical|10.45|z0.0|k3"]["D_at_target"], 3))
ka3ok = ka3 == (0.703, 0.719, 1.163, 1.179)
P(f"KA3 CLA3 9.0 fits / CLA2 P1 10.45 fits (canonical z 0 k 2, k 3): {ka3} -> {'PASS' if ka3ok else 'FAIL'}")
KA = dict(KA1=ka1, KA2=ka2, KA3=ka3ok); RES["known_answers"] = KA
def ext(D): return D / DEM                                           # external D values carry the demand in the denominator

# ---------------- part 2 first: rung-0 slope beta_0 (needed for the 9.4 mass move)
def dem_at(ft, z, k, lMb): return row(ft, z, k, lMb)["dem"]
SC = {}
P("\n=== Part 2: scaling (rung-0 points; OLS of log10 D on log M_b) ===")
for ft in FOOTS:
    for z in ZS:
        for k in KS:
            l4 = float(np.mean([AN[(s, "R0", z)]["lMb"] for s in SEEDS])); D4 = Dg("R0", ft, k, z)
            pts = [("CLA3 9.0", 9.0, ext(F3[f"{ft}|9.0|{z}|{k}"]["D_fit"])), ("CLA3 9.4", 9.4, ext(F3[f"{ft}|9.4|{z}|{k}"]["D_fit"])),
                   ("CLA4 R0", l4, D4), ("CLA2 9.4", 9.4, ext(F2[f"{ft}|9.4|z{z}|k{k}"]["D_at_target"])),
                   ("CLA2 10.45", 10.45, ext(F2[f"{ft}|10.45|z{z}|k{k}"]["D_at_target"]))]
            x = np.array([p[1] for p in pts]); y = np.log10([p[2] for p in pts])
            b0, a0_ = np.polyfit(x, y, 1)
            jk = [np.polyfit(np.delete(x, j), np.delete(y, j), 1)[0] for j in range(len(x))]
            Rres = gm([AN[(s, "N2b", z)]["cells"][(ft, k)]["D"] / AN[(s, "R0", z)]["cells"][(ft, k)]["D"] for s in SEEDS])
            rE3 = gm([AN[(s, "E3", z)]["cells"][(ft, k)]["D"] / AN[(s, "R2", z)]["cells"][(ft, k)]["D"] for s in (0, 8)])
            yA = np.log10([p[2] * (Rres * rE3 if p[0] != "CLA2 10.45" else 1.0) for p in pts]); bA = np.polyfit(x, yA, 1)[0]
            jkA = [np.polyfit(np.delete(x, j), np.delete(yA, j), 1)[0] for j in range(len(x))]
            # law's own dependence: F = D X(x_k) / X_s at the D_ext level (bracket A)
            Fs = [10 ** yA[j] * dem_at(ft, z, k, x[j]) / XS for j in range(len(x))]
            bF, aF = np.polyfit(x - 10, np.log10(Fs), 1)
            jkF = [np.polyfit(np.delete(x - 10, j), np.delete(np.log10(Fs), j), 1) for j in range(len(x))]
            blaw = -(math.log10(dem_at(ft, z, k, 10.45)) - math.log10(dem_at(ft, z, k, 9.0))) / 1.45
            F0s = [p[2] * dem_at(ft, z, k, p[1]) / XS for p in pts]; bF0 = np.polyfit(x, np.log10(F0s), 1)[0]
            word = "CARRIED BY THE LAW'S X(x_k)" if abs(bF0) <= 0.5 * abs(b0) else "DUST FRACTION ALSO SCALES"
            SC[(ft, z, k)] = dict(pts=[(p[0], float(p[1]), float(p[2])) for p in pts], beta0=float(b0), a0=float(a0_), beta0_jk=[float(min(jk)), float(max(jk))],
                                  Rres=Rres, rE3=rE3, l4=l4, betaA=float(bA), betaA_jk=[float(min(jkA)), float(max(jkA))],
                                  aF=float(aF), bF=float(bF), jkF=[(float(a[1]), float(a[0])) for a in jkF], bF0=float(bF0), beta_law=blaw, word=word)
            P(f"[{ft}] z {z} k {k}: points " + ", ".join(f"{p[0]} ({p[1]:.2f}) {p[2]:.3f}" for p in pts))
            P(f"    beta_0 {b0:+.3f} (jackknife {min(jk):+.3f} .. {max(jk):+.3f}); resolved beta_A {bA:+.3f} (jk {min(jkA):+.3f} .. {max(jkA):+.3f}); beta_B = beta_0"
              f" | R_res {Rres:.3f}, r_E3 {rE3:.3f} | beta_law (-dlog X(x_k)/dlog M_b) {blaw:+.3f}; beta_F rung 0 {bF0:+.3f}, D_ext level {bF:+.3f} -> {word}")
RES["scaling"] = {f"{k[0]}|z{k[1]}|k{k[2]}": v for k, v in SC.items()}

# ---------------- part 1: deficit at the exact masses
P("\n=== Part 1: deficit dN = X(x_k)(1 - D) in M_b at the exact masses [D_gen, D_best, D_ext, D_ext2] ===")
DEF = {}; spec = {}
for ft in FOOTS:
    for z in ZS:
        for k in KS:
            sc = SC[(ft, z, k)]
            for T in (9.0, 9.4, 10.45):
                if T == 9.4: Dgen = Dg("R0", ft, k, z) * 10 ** (sc["beta0"] * (9.4 - sc["l4"]))
                elif T == 9.0: Dgen = ext(F3[f"{ft}|9.0|{z}|{k}"]["D_fit"])
                else: Dgen = ext(F2[f"{ft}|10.45|z{z}|k{k}"]["D_at_target"])
                w = row(ft, z, k, T); dem = w["dem"]
                if T < 10:
                    Ds = dict(gen=Dgen, best=Dgen * sc["Rres"], ext=Dgen * sc["Rres"] * sc["rE3"], ext2=Dgen * sc["Rres"] * sc["rE3"] ** 2)
                else:
                    Ds = dict(gen=Dgen, best=Dgen, ext=Dgen, ext2=Dgen, B_best=Dgen * sc["Rres"], B_ext=Dgen * sc["Rres"] * sc["rE3"], B_ext2=Dgen * sc["Rres"] * sc["rE3"] ** 2)
                dN = {kk: dem * (1 - v) for kk, v in Ds.items()}
                lg = {kk: math.log10((1 + v * dem) / (1 + dem)) for kk, v in Ds.items()}
                DEF[(ft, z, k, T)] = dict(D=Ds, dN=dN, dem=dem, Rk=w["Rk"], Rzv=w["Rzv"], xk=w["Rk"] / w["rM"], dlogg=lg)
                wd = "SHORT" if Ds["best"] < LO else "IN BAND" if Ds["best"] <= HI else "OVER"
                if T < 10: spec[(ft, z, k, T)] = (wd, "SHORT" if Ds["ext"] < LO else "IN BAND" if Ds["ext"] <= HI else "OVER")
                extra = f" | bracket B (universal fall): D {Ds['B_best']:.3f} / {Ds['B_ext']:.3f} / {Ds['B_ext2']:.3f}, dN {dN['B_best']:+.2f} / {dN['B_ext']:+.2f} / {dN['B_ext2']:+.2f}" if T > 10 else f" -> {wd} (D_ext: {spec[(ft, z, k, T)][1]})"
                P(f"[{ft}] log M_b {T:5.2f} z {z} k {k}: R_k {w['Rk']:.1f} kpc, x_k {w['Rk'] / w['rM']:.2f}, demand X(x_k) {dem:.2f} M_b | D {Ds['gen']:.3f} / {Ds['best']:.3f} / {Ds['ext']:.3f} / {Ds['ext2']:.3f}"
                  f" | dN {dN['gen']:+.2f} / {dN['best']:+.2f} / {dN['ext']:+.2f} / {dN['ext2']:+.2f} M_b | dlog g(R_k) {lg['best']:+.3f} / {lg['ext']:+.3f}{extra}")
RES["deficit"] = {f"{k[0]}|z{k[1]}|k{k[2]}|{k[3]}": v for k, v in DEF.items()}
def specword(ft):
    c90 = all(spec[(ft, z, k, 9.0)][0] == "SHORT" for z in ZS for k in KS); c94 = all(spec[(ft, z, k, 9.4)][1] == "SHORT" for z in ZS for k in KS)
    anyb = any(spec[(ft, z, k, T)][0] == "SHORT" for z in ZS for k in KS for T in (9.0, 9.4))
    return c90, c94, anyb
sw = {ft: specword(ft) for ft in FOOTS}
lane_spec = "DWARF DEFICIT CONFIRMED" if all(sw[f][0] and sw[f][1] for f in FOOTS) else "DWARF DEFICIT PARTIAL" if any(sw[f][2] for f in FOOTS) else "NO DWARF DEFICIT"
P(f"\nspec cells (D_best word, D_ext word): " + "; ".join(f"{k[0][:3]} {k[3]} z{k[1]} k{k[2]} {v[0]}/{v[1]}" for k, v in spec.items()))
P(f"LANE SPEC WORD: {lane_spec}  (9.0 all SHORT at D_best: {{{', '.join(f'{f}: {sw[f][0]}' for f in FOOTS)}}}; 9.4 all SHORT at D_ext: {{{', '.join(f'{f}: {sw[f][1]}' for f in FOOTS)}}})")
RES["spec_cells"] = {f"{k[0]}|z{k[1]}|k{k[2]}|{k[3]}": v for k, v in spec.items()}; RES["lane_spec_word"] = lane_spec

# ---------------- the missing piece's law (D_ext level, bracket A)
P("\n=== Part 2b: the missing piece's law dN(M_b)/M_b = X(x_k) - X_s F(M_b), F = 10^(a_F + beta_F (log M_b - 10)) (D_ext level, bracket A) ===")
LAW = {}
for ft in FOOTS:
    for z in ZS:
        for k in KS:
            sc = SC[(ft, z, k)]; tab = []
            for T in (8.0, 9.0, 9.4, 10.0, 10.45):
                dem = dem_at(ft, z, k, T); Fm = 10 ** (sc["aF"] + sc["bF"] * (T - 10)); dN = dem - XS * Fm
                jk = [dem - XS * 10 ** (a + b * (T - 10)) for a, b in sc["jkF"]]
                # resolution bracket: dwarf points at D_gen (x 1 / (Rres rE3)) and D_ext2 (x rE3)
                lo_hi = [dem - XS * Fm / (sc["Rres"] * sc["rE3"]), dem - XS * Fm * sc["rE3"]]
                tab.append(dict(T=T, dem=dem, F=Fm, dN=dN, D=XS * Fm / dem, jk=[min(jk), max(jk)], res=[min(lo_hi), max(lo_hi)]))
            fz = lambda T: dem_at(ft, z, k, T) - XS * 10 ** (sc["aF"] + sc["bF"] * (T - 10))
            try: Ms = brentq(fz, 8.0, 11.5)
            except ValueError: Ms = float("nan")
            # supply multiplier m_D = 1/D as a power of M_b over 9.0 - 10.45
            mD = [1 / t["D"] for t in tab if 9.0 <= t["T"] <= 10.45]; Tm = [t["T"] for t in tab if 9.0 <= t["T"] <= 10.45]
            pm = np.polyfit(Tm, np.log10(mD), 1)
            LAW[(ft, z, k)] = dict(tab=tab, logMb_star=Ms, mD_slope=float(pm[0]), mD_at10=float(10 ** np.polyval(pm, 10)))
            P(f"[{ft}] z {z} k {k}: a_F {sc['aF']:+.3f} beta_F {sc['bF']:+.3f}; dN = 0 at log M_b* {Ms:.2f}; m_D = 1/D ~ M_b^{pm[0]:+.3f} ({10 ** np.polyval(pm, 10):.3f} at 10.0)")
            for t in tab:
                P(f"      log M_b {t['T']:5.2f}: X(x_k) {t['dem']:6.2f}, X_s F {XS * t['F']:6.2f}, D {t['D']:.3f}, dN/M_b {t['dN']:+6.2f} (jackknife {t['jk'][0]:+.2f} .. {t['jk'][1]:+.2f}; resolution {t['res'][0]:+.2f} .. {t['res'][1]:+.2f})")
RES["missing_piece_law"] = {f"{k[0]}|z{k[1]}|k{k[2]}": v for k, v in LAW.items()}

# R_k scaling with M_b (is the row's R_k tied to the halo, ~M^(1/3), or to the law?)
for ft in FOOTS:
    sl = [(math.log10(row(ft, 0.0, k, 10.45)["Rk"]) - math.log10(row(ft, 0.0, k, 9.0)["Rk"])) / 1.45 for k in KS]
    P(f"[{ft}] row R_k ~ M_b^p, p (k 2, 3, z 0, 9.0 -> 10.45) = {sl[0]:.3f}, {sl[1]:.3f}  (halo r_ta ~ M^0.333; r_M ~ M^0.5)")

# ---------------- radius range (CLA4 N2b, primary; CLA3 9.0 rung 0, flagged)
P("\n=== Part 1b: radius range (medians over runs; dN at D_ext of the run's own D: D_run x r_E3) ===")
RAD = {}
def radius(sets, label):
    for ft in FOOTS:
        for z in ZS:
            for k in KS:
                rE3 = SC[(ft, z, k)]["rE3"]; rows_ = []
                for A in sets(z):
                    c = A["cells"][(ft, k)]; dN = c["dem"] * (1 - c["D"] * rE3)
                    rows_.append(dict(dN=dN, A_zv=c["A_zv"], A_ta=c["A_ta"], Qx_zv=c["Qx_zv"], Qx_ta=c["Qx_ta"], phi_zv=dN / c["A_zv"], chi_zv=dN / c["Qx_zv"] if c["Qx_zv"] > 0 else float("inf"),
                                      phi_ta=dN / c["A_ta"], chi_ta=dN / c["Qx_ta"] if c["Qx_ta"] > 0 else float("inf"), Dq=c["Dr"][0.25], Dh=c["Dr"][0.5], Dk=c["Dr"][1.0], Dzv=c["D_zv"],
                                      flag_q=0.25 * c["Rk"] < 2 * A["r_conv"], lgq=math.log10((1 + c["Dr"][0.25] * float(lawC(0.25 * c["Rk"], c["rM"]))) / (1 + float(lawC(0.25 * c["Rk"], c["rM"])))),
                                      lgh=math.log10((1 + c["Dr"][0.5] * float(lawC(0.5 * c["Rk"], c["rM"]))) / (1 + float(lawC(0.5 * c["Rk"], c["rM"])))), Esink=dN * math.log(c["r_src"] / c["Rk"]), law_zv=c["law_zv"], Rzv_over_Rk=c["Rzv"] / c["Rk"]))
                med = {key: float(np.median([r_[key] for r_ in rows_])) for key in rows_[0] if key not in ("flag_q",)}
                med["n_flag_q"] = int(sum(r_["flag_q"] for r_ in rows_)); med["n"] = len(rows_)
                wd = "IN THE SHELL, CROSSED" if med["chi_zv"] <= 1 else "IN THE SHELL, NOT CROSSED" if med["phi_zv"] <= 1 else "NEEDS BEYOND R_zv"
                med["word"] = wd; RAD[(label, ft, z, k)] = med
                P(f"[{label}] [{ft}] z {z} k {k} (n {med['n']}): dN {med['dN']:.2f} M_b; shell [R_k, R_zv] holds A_zv {med['A_zv']:.2f} (k-crossed {med['Qx_zv']:.2f}); [R_k, r_ta] A_ta {med['A_ta']:.2f} (crossed {med['Qx_ta']:.2f})"
                  f" | phi_zv {med['phi_zv']:.2f}, chi_zv {med['chi_zv']:.2f}, phi_ta {med['phi_ta']:.2f}, chi_ta {med['chi_ta']:.2f} -> {wd}")
                P(f"      D(r) at R_k/4 {med['Dq']:.3f} ({med['n_flag_q']} runs inside 2 r_conv), R_k/2 {med['Dh']:.3f}, R_k {med['Dk']:.3f}, R_zv {med['Dzv']:.3f} (law inside R_zv {med['law_zv']:.1f} M_b vs X_s {XS}; R_zv/R_k {med['Rzv_over_Rk']:.2f})"
                  f" | E_sink ~ dN ln(r_src/R_k) {med['Esink']:.2f} M_b v_f^2 | dlog g at R_k/4 {med['lgq']:+.3f}, R_k/2 {med['lgh']:+.3f} (run's own D, no r_E3)")
radius(lambda z: [AN[(s, "N2b", z)] for s in SEEDS], "CLA4 N2b 9.4")
radius(lambda z: [AN3[(s, z)] for s in sorted({k[0] for k in AN3})], "CLA3 R0 9.0 (flagged)")
RES["radius"] = {"|".join(map(str, k)): v for k, v in RAD.items()}

# ---------------- part 3 numbers: (c) concentration, (d) retention, (e1) k
P("\n=== Part 3 numbers ===")
def mu(y): return np.log1p(y) - y / (1 + y)
def Fnfw(c, x): return float(mu(c * x) / mu(c))
def c_for(F, x):
    if F >= 1 or F <= Fnfw(0.05, x): return float("nan")
    return brentq(lambda c: Fnfw(c, x) - F, 0.05, 1e4)
def prof(A, R): return float(np.interp(R, A["rs"], A["cum"]))
CON = {}; RET = {}
for ft in FOOTS:
    for z in ZS:
        for k in KS:
            rE3 = SC[(ft, z, k)]["rE3"]; cq = []; ret = []
            for s in SEEDS:
                A = AN[(s, "N2b", z)]; c = A["cells"][(ft, k)]; xr = c["Rk"] / A["rta"]
                Fext = min(c["F"] * rE3, 0.999); cext = c_for(Fext, xr)
                q = {}
                for tgt in (1.0, LO):
                    Freq = tgt * c["dem"] / XS; cr = c_for(Freq, xr); q[tgt] = cr / cext if cext == cext and cr == cr else float("nan")
                cq.append(dict(c_ext=cext, q1=q[1.0], q794=q[LO]))
                # retention: halo rescaled by m at fixed M_b
                def Dh(mm): return rE3 * XS * mm * c["F"] / float(DEM * X(c["xk"] * mm ** (1 / 3)))          # R_k tied to the halo (primary)
                def Db(mm): return rE3 * XS * mm * prof(A, c["Rk"] * mm ** (-1 / 3)) / c["dem"]            # R_k tied to M_b (rows)
                rr = {}
                for nm, fn in (("halo", Dh), ("Mb", Db)):
                    for tgt in (1.0, LO):
                        try: mm = 1.0 if fn(1.0) >= tgt else brentq(lambda v: fn(v) - tgt, 1.0, 20.0)
                        except ValueError: mm = float("nan")
                        rr[(nm, tgt)] = mm
                    m1 = rr[(nm, 1.0)]
                    if m1 == m1:
                        e = 1e-3; Dp = fn(m1); dl = (math.log(fn(m1 * (1 + e))) - math.log(fn(m1 * (1 - e)))) / (2 * e)
                        X0 = c["dem"] if nm == "Mb" else float(DEM * X(c["xk"] * m1 ** (1 / 3)))
                        rr[(nm, "dlogg")] = Dp * X0 / (1 + Dp * X0) * dl
                ret.append(rr)
            med = lambda key: float(np.nanmedian([d[key] for d in cq]))
            CON[(ft, z, k)] = dict(c_ext=med("c_ext"), q1=med("q1"), q794=med("q794"), q794_range=[float(np.nanmin([d["q794"] for d in cq])), float(np.nanmax([d["q794"] for d in cq]))])
            R = {}
            for nm in ("halo", "Mb"):
                for tgt in (1.0, LO):
                    v = [d[(nm, tgt)] for d in ret]; R[f"{nm}|m|{tgt}"] = float(np.nanmedian(v)); R[f"{nm}|m_range|{tgt}"] = [float(np.nanmin(v)), float(np.nanmax(v))]
                    R[f"{nm}|Fb|{tgt}"] = FB_REC / R[f"{nm}|m|{tgt}"]
                R[f"{nm}|dlogg"] = float(np.nanmedian([d.get((nm, "dlogg"), float("nan")) for d in ret]))
                R[f"{nm}|sig_Fb_max"] = 0.054 / R[f"{nm}|dlogg"] if R[f"{nm}|dlogg"] > 0 else float("nan")
            RET[(ft, z, k)] = R
            P(f"[{ft}] z {z} k {k} (N2b, D_ext level): (c) NFW c_ta {CON[(ft, z, k)]['c_ext']:.1f}; q = c_req/c for D 1: {CON[(ft, z, k)]['q1']:.2f}, for 0.794: {CON[(ft, z, k)]['q794']:.2f} (runs {CON[(ft, z, k)]['q794_range'][0]:.2f}-{CON[(ft, z, k)]['q794_range'][1]:.2f})")
            P(f"      (d) retention m for D 1 / 0.794: halo-tied {R['halo|m|1.0']:.2f} / {R['halo|m|0.794']:.2f} (F_b {R['halo|Fb|1.0']:.4f} / {R['halo|Fb|0.794']:.4f}); M_b-tied {R['Mb|m|1.0']:.2f} / {R['Mb|m|0.794']:.2f} (F_b {R['Mb|Fb|1.0']:.4f} / {R['Mb|Fb|0.794']:.4f});"
              f" dlog g/dlog m {R['halo|dlogg']:.3f} / {R['Mb|dlogg']:.3f} -> sigma(log F_b) <= {R['halo|sig_Fb_max']:.3f} / {R['Mb|sig_Fb_max']:.3f} dex")
RES["concentration"] = {f"{k[0]}|z{k[1]}|k{k[2]}": v for k, v in CON.items()}; RES["retention"] = {f"{k[0]}|z{k[1]}|k{k[2]}": v for k, v in RET.items()}

# 9.0 retention / concentration on CLA3's runs (flagged; resolution factor R_res x r_E3 of 9.4 applied)
RET9 = {}
for ft in FOOTS:
    for z in ZS:
        for k in KS:
            fac = SC[(ft, z, k)]["Rres"] * SC[(ft, z, k)]["rE3"]; ms_ = []; qs = []
            for s in sorted({kk[0] for kk in AN3}):
                A = AN3[(s, z)]; c = A["cells"][(ft, k)]
                if not c["F"] > 0: continue
                fn = lambda mm: fac * XS * mm * c["F"] / float(DEM * X(c["xk"] * mm ** (1 / 3)))
                try: mm = 1.0 if fn(1.0) >= 1.0 else brentq(lambda v: fn(v) - 1.0, 1.0, 20.0)
                except ValueError: mm = float("nan")
                ms_.append(mm)
                xr = c["Rk"] / A["rta"]; ce = c_for(min(c["F"] * fac, 0.999), xr); cr = c_for(LO * c["dem"] / XS, xr)
                qs.append(cr / ce if ce == ce and cr == cr else float("nan"))
            RET9[(ft, z, k)] = dict(m1=float(np.nanmedian(ms_)), Fb1=FB_REC / float(np.nanmedian(ms_)), q794=float(np.nanmedian(qs)))
            P(f"[{ft}] 9.0 (CLA3 rung 0 x R_res x r_E3, flagged) z {z} k {k}: retention m(D 1) halo-tied {RET9[(ft, z, k)]['m1']:.2f} (F_b {RET9[(ft, z, k)]['Fb1']:.4f}); concentration q(0.794) {RET9[(ft, z, k)]['q794']:.2f}")
RES["retention_9.0"] = {f"{k[0]}|z{k[1]}|k{k[2]}": v for k, v in RET9.items()}

# (e1) switch count k = 1, 2, 3 at D_best level
P("")
KW = {}
for ft in FOOTS:
    for z in ZS:
        best = {k: gm([AN[(s, "N2b", z)]["cells"][(ft, k)]["D"] for s in SEEDS]) * 10 ** (SC[(ft, z, 2)]["beta0"] * (9.4 - SC[(ft, z, 2)]["l4"])) for k in (1, 2, 3)}
        KW[(ft, z)] = best
        P(f"[{ft}] (e1) 9.4 z {z} D_best for k 1 / 2 / 3: {best[1]:.3f} / {best[2]:.3f} / {best[3]:.3f}; max {max(best.values()):.3f} vs 0.794")
for ft in FOOTS:
    for z in ZS:
        rat = {k: gm([AN3[(s, z)]["cells"][(ft, k)]["D"] / AN3[(s, z)]["cells"][(ft, 2)]["D"] for s in sorted({kk[0] for kk in AN3}) if AN3[(s, z)]["cells"][(ft, 2)]["D"] > 0]) for k in (1, 2, 3)}
        b9 = {k: DEF[(ft, z, 2, 9.0)]["D"]["best"] * rat[k] for k in (1, 2, 3)}
        KW[(ft, z, 9.0)] = b9
        P(f"[{ft}] (e1) 9.0 z {z} D_best for k 1 / 2 / 3 (k 2 value x CLA3 run ratio D_k/D_2, flagged): {b9[1]:.3f} / {b9[2]:.3f} / {b9[3]:.3f}; max {max(b9.values()):.3f} vs 0.794")
RES["k_switch"] = {"|".join(map(str, k)): v for k, v in KW.items()}

# (f4) epoch: D_best at z 0 vs z 0.3
for ft in FOOTS:
    P(f"[{ft}] (f4) D_best 9.4 k 2: z 0 {DEF[(ft, 0.0, 2, 9.4)]['D']['best']:.3f}, z 0.3 {DEF[(ft, 0.3, 2, 9.4)]['D']['best']:.3f}; 9.0: z 0 {DEF[(ft, 0.0, 2, 9.0)]['D']['best']:.3f}, z 0.3 {DEF[(ft, 0.3, 2, 9.0)]['D']['best']:.3f}")
# (f3) resolution-artefact reading: D_gen at 9.0
for ft in FOOTS:
    P(f"[{ft}] (f3) D_gen (rung 0) at 9.0 z 0 k 2 / k 3: {DEF[(ft, 0.0, 2, 9.0)]['D']['gen']:.3f} / {DEF[(ft, 0.0, 3, 9.0)]['D']['gen']:.3f} (line 0.794)")

RES["out"] = OUT
json.dump(RES, open(os.path.join(HERE, f"drq1_spec{SUF}.json"), "w"), indent=1, default=lambda o: o if not isinstance(o, (np.floating, np.integer)) else o.item())
open(os.path.join(HERE, f"drq1_spec{SUF}.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
