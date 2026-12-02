#!/usr/bin/env python3
"""G6 follow-ups (written AFTER the first g6_arm_a_globulars.py run; reported only; they do not change the word).

(a) Mass segregation, two geometries, all 18 cells, primary set, f_b 0.3, E-P:
    S1 (the variant G6_CRITERIA.md named): mass Plummer scale a = r_h,l, RV tracer Plummer scale 0.8 a.
    S2 (geometry consistent with the observed light): RV tracer at the observed r_h,l, mass Plummer scale 1.25 r_h,l
        (same total mass; the mass is more extended than the light, as segregation makes it).
    S3 (data-driven size of the effect): tracer at r_h,l, mass Plummer scale s r_h,l with s = (r_h,m / r_h,l) / 1.305
        from Baumgardt's N-body fits on disk (3D half-mass over projected half-light, divided by Plummer's 1.305).
    Reference for dchi2: min over {Newton, D10's AQUAL (simple mu), Arm A} in the same geometry (D10's L* grid is not
    re-solved; this omits the record's stiffened curve and is favourable to Arm A where that curve was the minimum).
(b) The Upsilon_V Arm A needs for Pal 4 and Pal 14 (profile likelihood, no prior, E_mid) at f_b 0 and 0.3, against the
    hard floor from directly counted Pal 4 stars: 5960 +- 110 Msun in 0.55-0.85 Msun inside r < 2.26 arcmin, no
    extrapolation, no remnants (Frank et al. 2012, MNRAS 423, 2917, sec. 4.5; read at arXiv:1205.2693 HTML, PROVISIONAL),
    divided by the record's L_V.
Likelihood tables are D10's stored ones; g6_arm_a_globulars.py check A2 showed they equal a fresh recomputation exactly.
Check F1: the baseline geometry (mass a, tracer a) reproduces the main run's Arm A chi2 in the E_mid cells to 1e-9.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 g6_followups.py   (~6-10 min)
kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g6_solver as S  # noqa: E402

T0 = time.time(); OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


G, Msun, kpc, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A_H = 3.0 * kpc; GE2_8KPC = 2.0592e-10
D10 = json.load(open(os.path.join(S.D10DIR, "d10_native_lstar_results.json")))
MAIN = json.load(open(os.path.join(HERE, "g6_arm_a_globulars_results.json")))
CL = json.load(open(os.path.join(S.REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes", "cfg332_globulars_results.json")))
GC = {g["name"]: dict(g) for g in CL["clusters"]}; UMF = CL["route2"]["ups_mf"]
for n, g in GC.items():
    g.update(MAIN["clusters"][n])
PARF = os.path.join(S.REPO, "real_research", "data", "globular_clusters", "baumgardt_gc_parameters.tsv")
for line in open(PARF, encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    if f[0] in GC:
        GC[f[0]]["s_bm"] = float(f[12]) / float(f[11]) / 1.305
PRIMARY = ["NGC 2419", "Pal 4", "Pal 14"]
UPSG = np.array(D10["Ups_grid"]); SIGI = np.array(D10["sigma_int_grid"])
LIK = {(k.split("|")[0], float(k.split("|")[1])): np.array(v) for k, v in D10["lik_tables"].items()}
LU = np.linspace(math.log(UPSG[0]), math.log(UPSG[-1]), 600)
EKS = ("E_lo", "E_mid", "E_hi"); PKS = ("P1", "P2", "P3")


def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0); return gN * (8 * kpc + A_H) ** 2 / G / Msun


EBR = {f: {"E_lo": 4.0e10, "E_mid": 6.0e10, "E_hi": Mb_hi(a0)} for f, a0 in A0.items()}
KS, KR = S.Simple(), S.RAR()
GR = S.Grid2D(nper=24, Nt=16)


def g_mw(K, R_kpc, Mb, a0):
    gN = G * Mb * Msun / (R_kpc * kpc + A_H) ** 2; return float(S.law_v(K, gN / a0)) * a0


def sig_tab(K, foot, ek, g, upsg, s_mass, b_tr):
    """E-P sigma (km/s) at R_bin: mass Plummer scale A = s_mass r_h,l, tracer scale b_tr A. K None = Newton."""
    a0 = A0[foot]; A = s_mass * g["rhl"] * PC; unit = math.sqrt(a0 * A) / 1e3
    xe = g_mw(K if K is not None else KR, g["RGC"], EBR[foot][ek], a0) / a0
    Rb = g["Rbin_pc"] / (s_mass * g["rhl"])
    out = np.zeros(len(upsg))
    for i, ups in enumerate(upsg):
        y = G * ups * g["LV"] * Msun / (A * A * a0)
        if K is None:
            rf = GR.re[1:-1]; gr = S.plummer_gN(rf, y)
        else:
            sv = S.GSolver(GR, y, xe, K); sv.solve(); rf, gr = sv.field_monopole()
        out[i] = math.sqrt(S.jeans_tracer(rf, gr, [Rb], b_tr)[0]) * unit
    return out


def prior_of(pk, name):
    if pk == "P1":
        return 1.6, 0.15
    br = "K" if pk == "P2" else "S"; return UMF[br][name][0], UMF[br][name][1]


def lnL_sig(sig, name, pk, f):
    lsig = np.interp(LU, np.log(UPSG), np.log(sig))
    lp = np.interp(lsig, np.log(SIGI), LIK[(name, f)], left=-690.0, right=-690.0)
    c, w = prior_of(pk, name); z = (LU / math.log(10) - math.log10(c)) / w; pr = np.exp(-0.5 * z * z); pr /= np.trapz(pr, LU)
    mx = lp.max(); return mx + math.log(max(np.trapz(pr * np.exp(lp - mx), LU), 1e-300))


def chi2(tabs, pk, f=0.3):
    return -2 * sum(lnL_sig(tabs[n], n, pk, f) for n in PRIMARY)


P("=" * 100); P("G6 follow-ups (reported only): mass-segregation geometries; Upsilon_V Arm A needs vs counted stars"); P("=" * 100)
# F1: baseline reproduction
f1 = 0.0
for foot in A0:
    tabs = {n: sig_tab(KR, foot, "E_mid", GC[n], UPSG, 1.0, 1.0) for n in PRIMARY}
    for pk in PKS:
        c = chi2(tabs, pk); ref = MAIN["row"][f"armA|{foot}|{pk}|E_mid"]["chi2"]; f1 = max(f1, abs(c - ref))
ok1 = f1 < 1e-9
P(f"F1 {'PASS' if ok1 else 'FAIL'} {f1:.1e} < 1e-9 :: baseline geometry reproduces the main run's Arm A chi2 (E_mid, 6 cells)")

P("   Baumgardt N-body mass/light scale s = (r_h,m / r_h,l) / 1.305: " + ", ".join(f"{n} {GC[n]['s_bm']:.3f}" for n in PRIMARY))
GEOM = {"S1 tracer 0.8 a (as named)": lambda n: (1.0, 0.8), "S2 tracer at r_h,l, mass 1.25 r_h,l": lambda n: (1.25, 0.8),
        "S3 tracer at r_h,l, mass s r_h,l (Baumgardt N-body s)": lambda n: (GC[n]["s_bm"], 1.0 / GC[n]["s_bm"])}
RES = {}
for gname, geo in GEOM.items():
    P(f"\n--- (a) {gname}: dchi2 Arm A vs min(Newton, D10 AQUAL, Arm A) | vs Newton | D10 AQUAL vs Newton ---")
    for foot in A0:
        for ek in EKS:
            tA = {n: sig_tab(KR, foot, ek, GC[n], UPSG, *geo(n)) for n in PRIMARY}
            tS = {n: sig_tab(KS, foot, ek, GC[n], UPSG, *geo(n)) for n in PRIMARY}
            tN = {n: sig_tab(None, foot, ek, GC[n], UPSG, *geo(n)) for n in PRIMARY}
            for pk in PKS:
                cA, cS, cN = chi2(tA, pk), chi2(tS, pk), chi2(tN, pk); m = min(cA, cS, cN)
                RES[f"{gname}|{foot}|{pk}|{ek}"] = dict(dchi2_ref=cA - m, dchi2_newton=cA - cN, aqual_vs_newton=cS - cN)
                P(f"   [{foot:9s} {pk} {ek:5s}] Arm A {cA - m:6.2f} | vs Newton {cA - cN:6.2f} | D10 AQUAL vs Newton {cS - cN:6.2f}")
            if ek == "E_mid":
                for n in PRIMARY:
                    i16 = int(np.argmin(np.abs(np.log(UPSG / 1.6))))
                    P(f"      {n:9s} Ups {UPSG[i16]:.2f}: Arm A {tA[n][i16]:.3f} Newton {tN[n][i16]:.3f} km/s (obs {GC[n]['so']:.3f})")
        P(f"   [{foot}] {gname}: Arm A excluded (dchi2 > 3.84 vs the 3-law reference) in "
          f"{sum(RES[f'{gname}|{foot}|{pk}|{ek}']['dchi2_ref'] > 3.84 for pk in PKS for ek in EKS)}/9 cells; vs Newton > 3.84 in "
          f"{sum(RES[f'{gname}|{foot}|{pk}|{ek}']['dchi2_newton'] > 3.84 for pk in PKS for ek in EKS)}/9")

# (b) Upsilon needed vs counted stars
P("\n--- (b) Upsilon_V Arm A needs (profile, no prior, E_mid) vs the counted-star floor ---")
FLOOR_M = 5960.0
UX = np.geomspace(0.02, 8.0, 25); LUX = np.linspace(math.log(UX[0]), math.log(UX[-1]), 2000)
PROF = {}
for foot in A0:
    for n in ("Pal 4", "Pal 14"):
        g = GC[n]; tA = sig_tab(KR, foot, "E_mid", g, UX, 1.0, 1.0); tN = sig_tab(None, foot, "E_mid", g, UX, 1.0, 1.0)
        for f in (0.0, 0.3):
            for law, t in (("Arm A", tA), ("Newton", tN)):
                lp = np.interp(np.interp(LUX, np.log(UX), np.log(t)), np.log(SIGI), LIK[(n, f)], left=-690.0, right=-690.0)
                m2 = -2 * (lp - lp.max()); ok2 = np.where(m2 <= 4.0)[0]
                best = float(np.exp(LUX[int(np.argmin(m2))])); hi2 = float(np.exp(LUX[ok2[-1]]))
                line = f"   [{foot:9s}] {n:6s} f_b {f}: {law:6s} Ups best {best:.3f}, 2-sigma upper {hi2:.3f}"
                if n == "Pal 4":
                    fl = FLOOR_M / g["LV"]
                    d_at = float(np.interp(math.log(fl), LUX, m2))
                    line += f" | counted-star floor Ups {fl:.3f}: -2 dlnL there {d_at:.2f}"
                    PROF[f"{foot}|{n}|{f}|{law}"] = dict(best=best, upper2=hi2, floor=fl, m2_at_floor=d_at)
                else:
                    PROF[f"{foot}|{n}|{f}|{law}"] = dict(best=best, upper2=hi2)
                P(line)
json.dump(dict(F1=f1, segregation=RES, upsilon_needed=PROF, runtime_s=time.time() - T0),
          open(os.path.join(HERE, "g6_followups_results.json"), "w"), indent=1)
P(f"\nG6 FOLLOW-UPS COMPLETE: F1 {'PASS' if ok1 else 'FAIL'}.  {time.time() - T0:.0f} s")
open(os.path.join(HERE, "g6_followups.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok1 else 1)
