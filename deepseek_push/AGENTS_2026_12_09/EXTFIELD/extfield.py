#!/usr/bin/env python3
"""EXTFIELD: the charge delivered to the third caustic in an ambient field.

One run. Route: SWE1's C2 machinery (QEMOND enclosed charge, actual-field reading e_N = e^2/(1+e)),
applied at the third caustic R_3 instead of at turnaround, with the host's tide carried explicitly.

Inputs, all read from committed files (no fetch):
  HRE1  closure_2026_11_22/HRE1_held_region_edge/hre1_numbers.json   cells: x_k, R_k, Q_k, x_ta
  JDB1  closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md  R_3 = 23 pc (M/1 Msun)^0.336
  PAL1  closure_2026_12_07/PAL1_outer_halo_globulars/{pal1.py,pal1.out,pal1.json}
        Milky Way = Hernquist baryons a_H = 3 kpc, M_b = 4.0/6.0/1.0e10? (E_lo/E_mid/E_hi); x_e per cluster
  EFR1  field galaxies' actual field 0.01 to 0.02 a0
  CSD1  the clock's own flow delivers 0.9-6.8 % of the law's charge inside R_3 (1.7-12 % seeded)
  TFD3  retained fractions 15.1-16.5 % (N-body, a different measurement; carried as an information column)
  SWE1  G_MW = 1.191e-12 m s^-2, supply 59.49 / 59.50 M_b, Q_gauss/Q_mu

Units: accelerations in a0, radii in r_M = sqrt(G M_b/a0), masses in M_b. Footings never pooled.
kappa = 1/2 and 5.41 FITTED. Information only. Adopts nothing. Changes no gate word. G0b stays FAILS.
Usage: python3 extfield.py            -> extfield.out, numbers.json
       EXT_MUTATE=1 python3 extfield.py -> extfield_MUTATE.out, numbers_MUTATE.json
"""
import hashlib
import importlib.util
import json
import math
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
MUT = os.environ.get("EXT_MUTATE", "") == "1"
TAG = "_MUTATE" if MUT else ""
T0 = time.time()
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- SWE1 machinery, imported unmodified
def load_swe1():
    p = os.path.join(ROOT, "closure_2026_12_08", "SWE1_supply_wall_external_field", "swe1.py")
    spec = importlib.util.spec_from_file_location("swe1", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m, hashlib.sha256(open(p, "rb").read()).hexdigest()


S, SWE1_SHA = load_swe1()
nu = S.nu
if MUT:                                                   # MUTATE: the Newtonian-source reading e_N := e
    def eN_of(e):
        return e
else:
    eN_of = S.eN_of
X_iso = S.X_iso
Q_gauss = S.Q_gauss
Q_mu = S.Q_mu

# ---------------------------------------------------------------- record constants
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}         # m s^-2, never pooled
XS = {"canonical": 59.49, "alt": 59.50}                   # SWE1 supply, M_b
G_MW = 1.191e-12                                          # m s^-2, the Milky Way's actual field (SWE1)
KPC, PC = 3.0857e19, 3.0857e16
G_N, MSUN = 6.674e-11, 1.989e30
A_H = 3.0 * KPC                                           # PAL1 Hernquist scale
GE2_8KPC = 2.0592e-10                                     # PAL1: the MW's field at 8 kpc, m s^-2
EN_REC = {"canonical": 0.000160, "alt": 0.000110}         # PAL1 EN (owner 2026-11-12 actual-field reading)
R3_ANCHOR_PC, R3_SLOPE = 23.0, 0.336                      # JDB1: R_3 = 23 pc (M/1 Msun)^0.336
PAL4_RGC_KPC = 104.05                                     # PAL1 output (Baumgardt orbit table)
PAL4_XE = {"canonical": {"E_lo": 0.0747, "E_mid": 0.0923, "E_hi": 0.1346},
           "alt":       {"E_lo": 0.0678, "E_mid": 0.0836, "E_hi": 0.1178}}   # pal1.out lines 9-10
PAL14_XE = {"canonical": {"E_lo": 0.1138, "E_mid": 0.1411, "E_hi": 0.2078},
            "alt":       {"E_lo": 0.1031, "E_mid": 0.1276, "E_hi": 0.1811}}
NGC2419_XE = {"canonical": {"E_lo": 0.0811, "E_mid": 0.1002, "E_hi": 0.1464},
              "alt":       {"E_lo": 0.0735, "E_mid": 0.0908, "E_hi": 0.1280}}
PAL4_LV, PAL14_LV = 1.8382e4, 1.1564e4                    # PAL1 (CFG332 L_V)
UPS = 1.6                                                 # PAL1 P1 central
PAL4_RJ_NOW_PC = {"canonical": 290.47539601241544, "alt": 282.0068909276257}   # pal1.json (baryons only)
PAL14_RJ_PERI_PC = {"canonical": 12.076270712415273, "alt": 11.887798001462404}
PAL14_RP_KPC = {"canonical": 0.641034621074249, "alt": 0.6240693178714083}

F_DEL = {"CSD1": (0.009, 0.068), "CSD1_seeded": (0.017, 0.12), "TFD3": (0.151, 0.165)}


# ---------------------------------------------------------------- PAL1's Milky Way field, reproduced
def gN_mw(R_m, Mb):
    return G_N * Mb * MSUN / (R_m + A_H) ** 2


def nu_scalar(y):
    y = max(float(y), 1e-14)
    return 0.5 + math.sqrt(0.25 + 1.0 / y)


MU = np.linspace(-1.0, 1.0, 2001)
TRAPZ = getattr(np, "trapezoid", None) or np.trapz


def g_law(gN, a0, eN):
    """PAL1's kernel (pal1.py line for line): g = (1/2) Int nu(s) (x + eN mu) dmu, s = sqrt(x^2+eN^2+2 x eN mu)."""
    x = float(gN) / a0
    if eN == 0.0:
        return nu_scalar(x) * x * a0
    gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU)
    nuv = 0.5 + np.sqrt(0.25 + 1.0 / gm)
    return float(TRAPZ(nuv * (x + eN * MU), MU) / 2.0) * a0


def dg_over_dr(R_m, Mb, a0, eN):
    """d g_law/dR by central difference of the same kernel (for PAL1's Jacobi radius)."""
    h = 1e-4 * R_m
    return (g_law(gN_mw(R_m + h, Mb), a0, eN) - g_law(gN_mw(R_m - h, Mb), a0, eN)) / (2 * h)


def R3_pc(Mb):
    return R3_ANCHOR_PC * (Mb / 1.0) ** R3_SLOPE


def F_of(x, e):
    """Q(<x;e) / X_iso(x), the in-field fraction of the isolated law charge inside x."""
    return Q_gauss(x, eN_of(e)) / X_iso(x)


def bisect(f, lo, hi, tol=1e-12):
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0.0:
        return None
    for _ in range(300):
        m = math.sqrt(lo * hi)
        fm = f(m)
        if flo * fm <= 0.0:
            hi, fhi = m, fm
        else:
            lo, flo = m, fm
        if hi / lo - 1.0 < tol:
            break
    return math.sqrt(lo * hi)


def e_need(x, frac):
    """The actual field e at which Q(<x;e) = frac * X_iso(x): the field that makes a frac delivery 100 %."""
    tgt = frac * X_iso(x)
    return bisect(lambda e: Q_gauss(x, eN_of(e)) - tgt, 1e-6, 300.0)


def main():
    say(f"EXTFIELD {'MUTATE (Newtonian-source reading e_N := e)' if MUT else 'main run'}; SWE1 machinery sha256 {SWE1_SHA[:16]}...")
    H = json.load(open(os.path.join(ROOT, "closure_2026_11_22", "HRE1_held_region_edge", "hre1_numbers.json")))["cells"]
    cells = {f: [c for c in H if c["footing"] == f] for f in A0}
    assert all(len(v) == 12 for v in cells.values())
    c3 = {f: [c for c in cells[f] if c["k"] == 3] for f in A0}          # the third caustic, 6 cells per footing
    c2 = {f: [c for c in cells[f] if c["k"] == 2] for f in A0}
    eMW = {f: G_MW / A0[f] for f in A0}
    say(f"Milky Way's actual field e_MW = {eMW['canonical']:.6f} (canonical) / {eMW['alt']:.6f} (alt) a0")
    say(f"Pal 4's actual field (PAL1 E_mid) = {PAL4_XE['canonical']['E_mid']:.4f} / {PAL4_XE['alt']['E_mid']:.4f} a0; "
        f"bracket {PAL4_XE['canonical']['E_lo']:.4f}-{PAL4_XE['canonical']['E_hi']:.4f} / "
        f"{PAL4_XE['alt']['E_lo']:.4f}-{PAL4_XE['alt']['E_hi']:.4f}")

    ctl = {}
    failed = []

    def control(name, ok, **kw):
        ctl[name] = dict(pass_=bool(ok), **kw)
        if not ok:
            failed.append(name)
        say(f"  {name}: {'PASS' if ok else 'FAIL'}  " + "  ".join(
            f"{k}={v:.6g}" if isinstance(v, float) else f"{k}={v}" for k, v in kw.items()))

    say("\nCONTROLS")
    # K0a: e = 0 reproduces the isolated closed form in every cell (24)
    w = max(abs(Q_gauss(c["x_k"], 0.0) / X_iso(c["x_k"]) - 1.0) for c in H)
    control("K0a", w <= 1e-12, worst_rel_24_cells=w)
    # K0b: Q at the third caustic reproduces HRE1's stored Q_k in all 12 k=3 cells
    w2 = max(abs(Q_gauss(c["x_k"], 0.0) / c["Q_k"] - 1.0) for f in A0 for c in c3[f])
    control("K0b", w2 <= 1e-10, worst_rel_12_cells=w2)
    # K1: the two independent quadratures agree in the new regime (small x, large e)
    k1 = {}
    for f in A0:
        for c in c3[f]:
            for e in (0.02, 0.05, PAL4_XE[f]["E_mid"], 0.2, 0.5):
                g, m = Q_gauss(c["x_k"], eN_of(e)), Q_mu(c["x_k"], eN_of(e))
                k1[f"{f}:{c['logMb']:.2f}:{c['z']:.1f}:{e:.4f}"] = abs(g / m - 1.0)
    control("K1", max(k1.values()) <= 1e-8, worst_rel=max(k1.values()), cells=len(k1))
    # K2: far field against the saturated total X_tot(e) at large e
    k2 = max(abs(Q_gauss(1e4 / e, eN_of(e)) / S.X_tot_general(eN_of(e)) - 1.0) for e in (0.05, 0.0923, 0.2, 0.5, 1.0))
    control("K2", k2 <= 1e-8, worst_rel=k2)
    # K3: JDB1's R_3 fit (z = 0, as stated there) against HRE1's stored z = 0 third-caustic radii
    k3 = {}
    for f in A0:
        for c in c3[f]:
            if c["z"] != 0.0:
                continue
            xfit = R3_pc(10 ** c["logMb"]) / 1000.0 * KPC / (c["R_k_kpc"] * KPC / c["x_k"])
            k3[f"{f}:{c['logMb']:.2f}"] = (xfit, c["x_k"], abs(xfit / c["x_k"] - 1.0))
    control("K3", max(v[2] for v in k3.values()) <= 0.02, worst_rel_z0=max(v[2] for v in k3.values()),
            fit_x3_min=min(v[0] for v in k3.values()), fit_x3_max=max(v[0] for v in k3.values()))
    k3b = {}
    for f in A0:
        for c in c3[f]:
            if c["z"] == 0.0:
                continue
            xfit = R3_pc(10 ** c["logMb"]) / 1000.0 * KPC / (c["R_k_kpc"] * KPC / c["x_k"])
            k3b[f"{f}:{c['logMb']:.2f}"] = abs(xfit / c["x_k"] - 1.0)
    say(f"  information (not a control): at z = 0.3 the fit, which is a z = 0 fit, misses HRE1's x_3 by up to "
        f"{max(k3b.values())*100:.1f} %; HRE1's stored x_3 is used for the cells, the fit only for Pal 4")
    # K4: PAL1's printed x_e reproduced from the Hernquist + kernel (three brackets, both footings)
    k4 = {}
    for f in A0:
        for ek, Mb in (("E_lo", 4.0e10), ("E_mid", 6.0e10)):
            g = g_law(gN_mw(PAL4_RGC_KPC * KPC, Mb), A0[f], EN_REC[f]) / A0[f]
            k4[f"{f}:{ek}"] = (g, PAL4_XE[f][ek], abs(g / PAL4_XE[f][ek] - 1.0))
    control("K4", max(v[2] for v in k4.values()) <= 5e-3, worst_rel=max(v[2] for v in k4.values()),
            canon_Emid=k4["canonical:E_mid"][0], alt_Emid=k4["alt:E_mid"][0])
    # K5: planted field recovered (solve for e with a planted target, get the planted e back)
    kp = {}
    for f in A0:
        c = c3[f][0]
        planted = F_of(c["x_k"], 0.0314)
        back = bisect(lambda e: F_of(c["x_k"], e) - planted, 1e-6, 300.0)
        kp[f] = (back, abs(back - 0.0314) / 0.0314)
    control("K5", max(v[1] for v in kp.values()) <= 1e-9, canon=kp["canonical"][0], alt=kp["alt"][0])
    # K6: F is nonincreasing in e at every (cell, e) of the grid (needed for the bisection)
    kg = True
    for f in A0:
        for c in c3[f]:
            prev = 2.0
            for e in (0.0, 0.005, 0.01, 0.02, 0.05, 0.0923, 0.15, 0.3, 0.6, 1.2, 3.0):
                v = F_of(c["x_k"], e)
                kg &= v <= prev + 1e-15
                prev = v
    control("K6", kg)
    say(f"  information: X_tot(e) at the two named fields -- MW {S.X_tot_general(eN_of(eMW['canonical'])):.4f} / "
        f"{S.X_tot_general(eN_of(eMW['alt'])):.4f} M_b; Pal 4 {S.X_tot_general(eN_of(PAL4_XE['canonical']['E_mid'])):.4f} / "
        f"{S.X_tot_general(eN_of(PAL4_XE['alt']['E_mid'])):.4f} M_b")

    # ------------------------------------------------------------------ the table
    out = {}
    say("\nTHE THIRD CAUSTIC IN THE ACTUAL FIELD (k = 3 cells; demand = the law's own charge inside R_3)")
    say("   logMb   z     x_3     X_iso   R_3[kpc]  r_M[kpc] | F(e_MW)  F(Pal4)  F(0.02) | frac_del at e_MW (0.9-6.8%)   at Pal4   | e_need(6.8%) e_need(0.9%)")
    for f in A0:
        rows = []
        for c in c3[f]:
            x = c["x_k"]
            rM_kpc = c["R_k_kpc"] / x
            X0 = X_iso(x)
            Fmw = F_of(x, eMW[f])
            Fp4 = F_of(x, PAL4_XE[f]["E_mid"])
            F002 = F_of(x, 0.02)
            fr = {k: (v[0] / Fmw, v[1] / Fmw) for k, v in F_DEL.items()}
            fr4 = {k: (v[0] / Fp4, v[1] / Fp4) for k, v in F_DEL.items()}
            en68 = e_need(x, 0.068)
            en09 = e_need(x, 0.009)
            en165 = e_need(x, 0.165)
            en151 = e_need(x, 0.151)
            e_take = 1.0 / eMW[f]                              # takeover radius in r_M, this field
            rows.append(dict(logMb=c["logMb"], z=c["z"], x3=x, X_iso=X0, R3_kpc=c["R_k_kpc"], rM_kpc=rM_kpc,
                             F_MW=Fmw, F_Pal4=Fp4, F_002=F002,
                             frac_del_MW=fr, frac_del_Pal4=fr4,
                             e_need_f068=en68, e_need_f009=en09, e_need_f165=en165, e_need_f151=en151,
                             takeover_x_MW=e_take,
                             ratio_x3_takeover=x / e_take,
                             e_need_x3_f068=en68 * x, e_need_x3_f009=en09 * x,
                             closed_form_f068=5.0 / (6.0 * 0.068) , closed_form_f009=5.0 / (6.0 * 0.009),
                             tau_need_f068=eN_of(en68) * x * x, tau_need_f009=eN_of(en09) * x * x,
                             x_ta=c["x_ta"], ratio_x_ta_x3=c["x_ta"] / x,
                             efe_radius_rM=1.0 / eMW[f], ratio_efe_radius_x3=(1.0 / eMW[f]) / x,
                             Q_MW=Q_gauss(x, eN_of(eMW[f])), Q_Pal4=Q_gauss(x, eN_of(PAL4_XE[f]["E_mid"]))))
            say(f"   {c['logMb']:5.2f}  {c['z']:.1f}  {x:7.4f} {X0:8.4f}  {c['R_k_kpc']:8.3f}  {rM_kpc:8.3f} | "
                f"{Fmw:.6f} {Fp4:.6f} {F002:.6f} | {fr['CSD1'][0]*100:6.2f}-{fr['CSD1'][1]*100:5.2f} %   "
                f"{fr4['CSD1'][0]*100:6.2f}-{fr4['CSD1'][1]*100:5.2f} % | {en68:7.4f} {en09:9.4f}")
        Fmw_all = [r["F_MW"] for r in rows]
        Fp4_all = [r["F_Pal4"] for r in rows]
        say(f"  closed form at the needed field: e_need * x_3 = {min(r['e_need_x3_f068'] for r in rows):.2f}-"
            f"{max(r['e_need_x3_f068'] for r in rows):.2f} against 5/(6 f) = {5/(6*0.068):.2f} for f = 6.8 %, and "
            f"{min(r['e_need_x3_f009'] for r in rows):.1f}-{max(r['e_need_x3_f009'] for r in rows):.1f} against "
            f"{5/(6*0.009):.1f} for f = 0.9 % (the saturated total X_tot(e) = 5/(6e) must fall to f X_iso(x_3))")
        say(f"  the external-to-internal Newtonian ratio at R_3 at the needed field: tau = e_N x_3^2 = "
            f"{min(r['tau_need_f068'] for r in rows):.0f}-{max(r['tau_need_f068'] for r in rows):.0f} (f = 6.8 %), "
            f"{min(r['tau_need_f009'] for r in rows):.0f}-{max(r['tau_need_f009'] for r in rows):.0f} (f = 0.9 %)")
        out[f] = dict(a0=A0[f], X_s=XS[f], e_MW=eMW[f], e_Pal4=PAL4_XE[f], cells=rows,
                      F_MW_range=[min(Fmw_all), max(Fmw_all)], F_Pal4_range=[min(Fp4_all), max(Fp4_all)],
                      frac_del_MW_range=[[min(r["frac_del_MW"]["CSD1"][0] for r in rows), max(r["frac_del_MW"]["CSD1"][1] for r in rows)]],
                      frac_del_Pal4_range=[[min(r["frac_del_Pal4"]["CSD1"][0] for r in rows), max(r["frac_del_Pal4"]["CSD1"][1] for r in rows)]],
                      e_need_f068_range=[min(r["e_need_f068"] for r in rows), max(r["e_need_f068"] for r in rows)],
                      e_need_f009_range=[min(r["e_need_f009"] for r in rows), max(r["e_need_f009"] for r in rows)],
                      Q_at_R3_MW=[min(r["Q_MW"] for r in rows), max(r["Q_MW"] for r in rows)],
                      Q_at_R3_Pal4=[min(r["Q_Pal4"] for r in rows), max(r["Q_Pal4"] for r in rows)])
        say(f"  [{f}] F(e_MW) {min(Fmw_all):.6f}-{max(Fmw_all):.6f}; F(Pal4) {min(Fp4_all):.6f}-{max(Fp4_all):.6f}; "
            f"delivered {min(r['frac_del_MW']['CSD1'][0] for r in rows)*100:.2f}-{max(r['frac_del_MW']['CSD1'][1] for r in rows)*100:.2f} % at e_MW, "
            f"{min(r['frac_del_Pal4']['CSD1'][0] for r in rows)*100:.2f}-{max(r['frac_del_Pal4']['CSD1'][1] for r in rows)*100:.2f} % at Pal 4's field; "
            f"e_need {min(r['e_need_f068'] for r in rows):.4f}-{max(r['e_need_f068'] for r in rows):.4f} (6.8 %) / "
            f"{min(r['e_need_f009'] for r in rows):.4f}-{max(r['e_need_f009'] for r in rows):.4f} (0.9 %)")

    # ------------------------------------------------------------------ low mass: Pal 4's own caustic
    say("\nPAL 4'S OWN THIRD CAUSTIC (R_3 from JDB1's fit; an extrapolation 2.5 dex below its grid)")
    mb4 = UPS * PAL4_LV
    R3_4 = R3_pc(mb4)
    rM4 = math.sqrt(G_N * mb4 * MSUN / A0["canonical"])
    p4 = {}
    for f in A0:
        rm = math.sqrt(G_N * mb4 * MSUN / A0[f])
        x4 = R3_4 * PC / rm
        X0 = X_iso(x4)
        row = dict(logMb=math.log10(mb4), R3_pc=R3_4, x3=x4, X_iso=X0, rM_pc=rm / PC)
        for lab, e in (("E_lo", PAL4_XE[f]["E_lo"]), ("E_mid", PAL4_XE[f]["E_mid"]), ("E_hi", PAL4_XE[f]["E_hi"])):
            F = F_of(x4, e)
            row[f"F_{lab}"] = F
            row[f"frac_del_{lab}"] = {k: (v[0] / F, v[1] / F) for k, v in F_DEL.items()}
        row["e_need_f068"] = e_need(x4, 0.068)
        row["e_need_f009"] = e_need(x4, 0.009)
        row["e_need_f017"] = e_need(x4, 0.017)
        row["e_need_f120"] = e_need(x4, 0.12)
        row["e_need_f151"] = e_need(x4, 0.151)
        row["e_need_f165"] = e_need(x4, 0.165)
        p4[f] = row
        say(f"  [{f}] logMb {row['logMb']:.3f} R_3 {R3_4:.0f} pc = {x4:.1f} r_M; X_iso(R_3) = {X0:.1f} M_b")
        for lab in ("E_lo", "E_mid", "E_hi"):
            F = row[f"F_{lab}"]
            fr = row[f"frac_del_{lab}"]
            say(f"      e = {PAL4_XE[f][lab]:.4f}: F = {F:.4f}, delivered {fr['CSD1'][0]*100:.1f}-{fr['CSD1'][1]*100:.1f} % (CSD1), "
                f"{fr['CSD1_seeded'][0]*100:.1f}-{fr['CSD1_seeded'][1]*100:.1f} % (seeded), {fr['TFD3'][0]*100:.1f}-{fr['TFD3'][1]*100:.1f} % (TFD3)")
        say(f"      e_need: 6.8 % -> {row['e_need_f068']:.4f}, 12 % -> {row['e_need_f120']:.4f}, 1.7 % -> {row['e_need_f017']:.4f}, 0.9 % -> {row['e_need_f009']:.4f}")
        # sensitivity: JDB1's fit is extrapolated 2.5 dex; what if R_3 sits elsewhere?
        sens = {}
        for R in (100.0, 200.0, 300.0, 500.0, 730.0, 1000.0, 1500.0):
            xs = R * PC / math.sqrt(G_N * mb4 * MSUN / A0[f])
            Fe = F_of(xs, PAL4_XE[f]["E_mid"])
            sens[f"{R:.0f}"] = dict(x3=xs, F=Fe, dl=[F_DEL["CSD1"][0] / Fe, F_DEL["CSD1"][1] / Fe])
        p4[f]["R3_sensitivity"] = sens
        say("      R_3 sensitivity (R_3 [pc]: F at E_mid, delivered range): " + "; ".join(
            f"{k}: {v['F']:.3f}, {v['dl'][0]*100:.1f}-{v['dl'][1]*100:.1f} %" for k, v in sens.items()))
        # the R_3 at which the top of the delivery range would reach 100 %, per field bracket
        r3t = {}
        for lab in ("E_lo", "E_mid", "E_hi"):
            e = PAL4_XE[f][lab]
            r3t[lab] = bisect(lambda R: F_of(R * PC / math.sqrt(G_N * mb4 * MSUN / A0[f]), e) - F_DEL["CSD1"][1],
                              10.0, 2.0e4)
        p4[f]["R3_for_top_100pct"] = r3t
        say("      R_3 at which the top of the CSD1 range (6.8 %) would be 100 %: " + "; ".join(
            f"{k} {v:.0f} pc" for k, v in r3t.items()) + f" (JDB1's fit: {R3_4:.0f} pc)")

    # ------------------------------------------------------------------ where the transition sits
    say("\nWHERE THE SUPPRESSION TURNS ON (F against the actual field, two representative x)")
    turn = {}
    for f in A0:
        for lab, x in (("a log Mb 9.4 cell (x_3 = %.3f)" % c3[f][0]["x_k"], c3[f][0]["x_k"]),
                       ("Pal 4's own caustic (x_3 = %.1f)" % p4[f]["x3"], p4[f]["x3"])):
            row = []
            for e in (0.0, 0.005, 0.01, 0.02, 0.05, 0.0923, 0.15, 0.3, 0.6, 1.0, 2.0, 5.0):
                row.append((e, F_of(x, e)))
            turn[f"{f}:{lab}"] = row
            say(f"  [{f}] {lab}: F = " + "  ".join(f"{e:.3f}:{v:.4f}" for e, v in row))
    say("  (F = 1 means the ambient field leaves the law's charge inside R_3 untouched; the turn-on is at "
        "e_N ~ 1/x_3^2, i.e. where the external Newtonian field reaches the galaxy's own at R_3)")

    # ------------------------------------------------------------------ the tide
    say("\nTHE HOST TIDE AT THE THIRD CAUSTIC")
    say("   r_J = [G M / (Omega^2 - dg/dR)]^(1/3) (PAL1's formula), Omega^2 = g/R, host = Hernquist MW 6e10")
    tide = {}
    for f in A0:
        a0 = A0[f]
        # Pal 4 itself at its own distance: reproduce PAL1's r_J (baryons only), then the three mass contents
        R4 = PAL4_RGC_KPC * KPC
        Om2 = g_law(gN_mw(R4, 6.0e10), a0, EN_REC[f]) / R4
        rj4 = (G_N * mb4 * MSUN / (Om2 - dg_over_dr(R4, 6.0e10, a0, EN_REC[f]))) ** (1.0 / 3.0)
        rj4_pc = rj4 / PC
        x4 = R3_4 * PC / math.sqrt(G_N * mb4 * MSUN / a0)
        X4 = X_iso(x4)
        rjA = rj4 * X4 ** (1.0 / 3.0)                                  # test A: the isolated law halo
        rjAe = rj4 * (X4 * p4[f]["F_E_mid"]) ** (1.0 / 3.0)            # in-field law halo
        tide[f] = dict(
            Pal4=dict(rJ_pc_baryons=rj4_pc, rJ_record=PAL4_RJ_NOW_PC[f], rel=abs(rj4_pc / PAL4_RJ_NOW_PC[f] - 1.0),
                      R3_pc=R3_4, ratio_baryons=rj4_pc / R3_4, ratio_testA=rjA / PC / R3_4,
                      ratio_infield=rjAe / PC / R3_4,
                      tau=abs(dg_over_dr(R4, 6.0e10, a0, EN_REC[f])) * (R3_4 * PC) /
                          g_law(gN_mw(R4, 6.0e10), a0, EN_REC[f])),
        )
        say(f"  [{f}] Pal 4: r_J(baryons) {rj4_pc:.1f} pc against PAL1's stored {PAL4_RJ_NOW_PC[f]:.1f} pc "
            f"(rel {abs(rj4_pc/PAL4_RJ_NOW_PC[f]-1.0):.1e}); R_3 {R3_4:.0f} pc -> r_J/R_3 "
            f"{rj4_pc/R3_4:.3f} baryons, {rjA/PC/R3_4:.3f} with the law halo, {rjAe/PC/R3_4:.3f} with the in-field halo; "
            f"field variation across R_3 {tide[f]['Pal4']['tau']*100:.2f} %")
        rows = []
        for c in c3[f]:
            x = c["x_k"]
            X0 = X_iso(x)
            R3m = c["R_k_kpc"] * KPC
            ref = [r for r in out[f]["cells"] if r["logMb"] == c["logMb"] and r["z"] == c["z"]][0]
            # distance at which the same MW host gives the Pal-4 field, and at which it gives the e_need field
            def rj_at(e, mult):
                # solve g_law(GM_h/D^2) = e a0 for D (host = Hernquist MW, 6e10)
                D = bisect(lambda Dm: g_law(gN_mw(Dm, 6.0e10), a0, EN_REC[f]) - e * a0, 10.0 * PC, 5e3 * KPC)
                if D is None:
                    return None, None
                Om = g_law(gN_mw(D, 6.0e10), a0, EN_REC[f]) / D
                rj = (G_N * (10 ** c["logMb"]) * MSUN * mult / (Om - dg_over_dr(D, 6.0e10, a0, EN_REC[f]))) ** (1.0 / 3.0)
                return D, rj
            D_p4, rj_p4 = rj_at(PAL4_XE[f]["E_mid"], 1.0)
            D_68, rj_68 = rj_at(ref["e_need_f068"], 1.0)
            _, rj_law = rj_at(PAL4_XE[f]["E_mid"], X_iso(x))
            _, rj_inf = rj_at(PAL4_XE[f]["E_mid"], X_iso(x) * ref["F_Pal4"])
            tau = 2.0 * R3m / D_p4 if D_p4 else None
            rows.append(dict(logMb=c["logMb"], z=c["z"], x3=x, D_p4_kpc=D_p4 / KPC if D_p4 else None,
                             rj_p4_kpc=rj_p4 / KPC if rj_p4 else None, ratio_p4=rj_p4 / R3m if rj_p4 else None,
                             ratio_law=rj_law / R3m if rj_law else None,
                             ratio_infield=rj_inf / R3m if rj_inf else None,
                             D_need_kpc=D_68 / KPC if D_68 else None, ratio_need=rj_68 / R3m if rj_68 else None,
                             e_need=ref["e_need_f068"], tau=tau))
            say(f"      logMb {c['logMb']:.2f} z {c['z']:.1f}: at Pal 4's field the host sits at {D_p4/KPC:7.1f} kpc, "
                f"r_J/R_3 = {rj_p4/R3m:.3f} (baryons), {rj_law/R3m:.3f} (law halo), {rj_inf/R3m:.3f} (in-field halo); "
                f"at e_need(6.8 %) = {rows[-1]['e_need']:.3f} the host sits at {D_68/KPC:6.2f} kpc, r_J/R_3 = {rj_68/R3m:.3f}")
        tide[f]["cells"] = rows

    # ------------------------------------------------------------------ where the field is on record
    say("\nFIELDS ON RECORD (a0, per footing; never pooled)")
    rec = {}
    for f in A0:
        rec[f] = {"field galaxies (the 12 cells' class)": (0.01, 0.02, "EFR1 RESULT.md line 90"),
                  "the Milky Way (its own ambient field)": (eMW[f], eMW[f], "SWE1 / decision 2026-11-12"),
                  "Pal 4 (R_GC 104.05 kpc, PAL1)": (PAL4_XE[f]["E_lo"], PAL4_XE[f]["E_hi"], "pal1.out"),
                  "Pal 14 (R_GC 68.55 kpc, PAL1)": (PAL14_XE[f]["E_lo"], PAL14_XE[f]["E_hi"], "pal1.out"),
                  "NGC 2419 (R_GC 95.93 kpc, PAL1)": (NGC2419_XE[f]["E_lo"], NGC2419_XE[f]["E_hi"], "pal1.out"),
                  "the MW's disc at 8 kpc (GE2_8KPC)": (GE2_8KPC / A0[f], GE2_8KPC / A0[f], "PAL1 GE2_8KPC")}
        for k, v in rec[f].items():
            say(f"  [{f}] {k}: {v[0]:.4f}-{v[1]:.4f} a0  [{v[2]}]")
    # Pal 14 at pericentre
    pal14 = {}
    for f in A0:
        R = PAL14_RP_KPC[f] * KPC
        e = g_law(gN_mw(R, 6.0e10), A0[f], EN_REC[f]) / A0[f]
        m14 = UPS * PAL14_LV
        R3_14 = R3_pc(m14)
        Om = g_law(gN_mw(R, 6.0e10), A0[f], EN_REC[f]) / R
        rj = (G_N * m14 * MSUN / (Om - dg_over_dr(R, 6.0e10, A0[f], EN_REC[f]))) ** (1.0 / 3.0)
        pal14[f] = dict(Rp_kpc=PAL14_RP_KPC[f], e_at_peri=e, R3_pc=R3_14, rJ_pc=rj / PC,
                        ratio=rj / PC / R3_14, rJ_record=PAL14_RJ_PERI_PC[f],
                        rel=abs(rj / PC / PAL14_RJ_PERI_PC[f] - 1.0))
        rec[f]["Pal 14 at pericentre"] = (e, e, "this lane, PAL1's model + PAL1's orbit")
        say(f"  [{f}] Pal 14 at pericentre ({PAL14_RP_KPC[f]:.2f} kpc): e = {e:.3f} a0, R_3 = {R3_14:.0f} pc, "
            f"r_J = {rj/PC:.1f} pc (record {PAL14_RJ_PERI_PC[f]:.1f}, rel {abs(rj/PC/PAL14_RJ_PERI_PC[f]-1.0):.1e}) "
            f"-> r_J/R_3 = {rj/PC/R3_14:.4f}")

    # supply check at the two named fields
    for f in A0:
        qmw = [r["Q_MW"] for r in out[f]["cells"]]
        say(f"  [{f}] supply check at R_3: the in-field demand is {min(qmw):.3f}-{max(qmw):.3f} M_b against the supply "
            f"{XS[f]} M_b -- the shortfall is delivery, not supply")

    # the one field on record that is above e_need: the Milky Way's disc at 8 kpc. What the tide does there.
    disc = {}
    for f in A0:
        e8 = GE2_8KPC / A0[f]
        R8 = 8.0 * KPC
        out_rows = []
        for c in c3[f]:
            mb = 10 ** c["logMb"]
            Om = g_law(gN_mw(R8, 6.0e10), A0[f], EN_REC[f]) / R8
            rj = (G_N * mb * MSUN / (Om - dg_over_dr(R8, 6.0e10, A0[f], EN_REC[f]))) ** (1.0 / 3.0)
            R3m = c["R_k_kpc"] * KPC
            out_rows.append((c["logMb"], c["z"], F_of(c["x_k"], e8), rj / R3m, e_need(c["x_k"], 0.068)))
        disc[f] = dict(e=e8, rows=out_rows)
        say(f"  [{f}] the MW's disc at 8 kpc (e = {e8:.3f} a0): " + "; ".join(
            f"logMb {a:.2f} z {b:.1f} F {cc:.4f} r_J/R_3 {dd:.3f}" for a, b, cc, dd, _ in out_rows)
            + " -- a field that would work exists only where the tide is 12-15 times inside R_3")

    # ------------------------------------------------------------------ the words
    say("\nWORDS (as the numbers give them; no gate word is touched)")
    words = {}
    for f in A0:
        rows = out[f]["cells"]
        Fmw_lo, Fmw_hi = min(r["F_MW"] for r in rows), max(r["F_MW"] for r in rows)
        Fp4_lo, Fp4_hi = min(r["F_Pal4"] for r in rows), max(r["F_Pal4"] for r in rows)
        en68 = [r["e_need_f068"] for r in rows]
        en165 = [r["e_need_f165"] for r in rows]
        en09 = [r["e_need_f009"] for r in rows]
        w1 = ("DELIVERY NOT MOVED AT THE MILKY WAY'S FIELD" if Fmw_lo >= 0.999 else "DELIVERY MOVED AT THE MILKY WAY'S FIELD")
        rec_class = 0.02                                    # EFR1's upper end for field galaxies
        rec_hosted = max(PAL14_XE[f]["E_hi"], PAL4_XE[f]["E_hi"], NGC2419_XE[f]["E_hi"])
        ok68 = min(en68) > rec_hosted
        ok165 = min(en165) > rec_hosted
        w2 = ("A FIELD ON RECORD MAKES 100 %" if not ok68 else
              ("100 % NEEDS A FIELD ABOVE EVERY FIELD ON RECORD FOR A HOSTED SYSTEM" if ok165 else
               "100 % NEEDS A FIELD ABOVE EVERY FIELD ON RECORD FOR A HOSTED SYSTEM, ABOVE THE TOP READING ONLY"))
        p4F = p4[f]["F_E_mid"]
        p4top = max(p4[f][f"frac_del_{lab}"]["CSD1"][1] for lab in ("E_lo", "E_mid", "E_hi"))
        p4top_mid = p4[f]["frac_del_E_mid"]["CSD1"][1]
        w3 = ("100 PER CENT REACHED AT PAL 4'S OWN CAUSTIC ABOVE THE TOP OF ITS FIELD BRACKET" if p4top < 1.0 else
              "100 PER CENT REACHED AT PAL 4'S OWN CAUSTIC ONLY AT THE TOP OF BOTH RANGES"
              + ("" if p4top_mid >= 1.0 else f" (at E_mid it needs R_3 >= {p4[f]['R3_for_top_100pct']['E_mid']:.0f} pc "
                                              f"against the fit's {p4[f]['R3_pc']:.0f})"))
        words[f] = dict(W1=w1, W1_numbers=f"F(e_MW) = {Fmw_lo:.6f} to {Fmw_hi:.6f} over the six k=3 cells; "
                                          f"Q(R_3) = {min(r['Q_MW'] for r in rows):.3f}-{max(r['Q_MW'] for r in rows):.3f} M_b",
                        W2=w2, W2_numbers=f"e_need(6.8 %) = {min(en68):.3f}-{max(en68):.3f}; e_need(16.5 %) = "
                                          f"{min(en165):.3f}-{max(en165):.3f}; e_need(0.9 %) = {min(en09):.3f}-{max(en09):.3f} a0; "
                                          f"the highest field on record for a hosted system is {rec_hosted:.4f} a0, for a field galaxy {rec_class:.3f}",
                        W3=w3, W3_numbers=f"Pal 4's own caustic: F(E_mid) = {p4F:.4f}, delivered at the top field "
                                          f"{p4[f]['frac_del_E_hi']['CSD1'][0]*100:.1f}-{p4[f]['frac_del_E_hi']['CSD1'][1]*100:.1f} % (CSD1), "
                                          f"r_J/R_3 in-field {tide[f]['Pal4']['ratio_infield']:.3f}")
        for k in ("W1", "W2", "W3"):
            say(f"  [{f}] {k}: {words[f][k]}")
            say(f"        {words[f][k + '_numbers']}")

    # ------------------------------------------------------------------ summary numbers
    summ = {}
    for f in A0:
        rows = out[f]["cells"]
        summ[f] = dict(
            F_MW=[min(r["F_MW"] for r in rows), max(r["F_MW"] for r in rows)],
            F_Pal4=[min(r["F_Pal4"] for r in rows), max(r["F_Pal4"] for r in rows)],
            del_MW=[min(r["frac_del_MW"]["CSD1"][0] for r in rows), max(r["frac_del_MW"]["CSD1"][1] for r in rows)],
            del_Pal4=[min(r["frac_del_Pal4"]["CSD1"][0] for r in rows), max(r["frac_del_Pal4"]["CSD1"][1] for r in rows)],
            e_need_068=[min(r["e_need_f068"] for r in rows), max(r["e_need_f068"] for r in rows)],
            e_need_009=[min(r["e_need_f009"] for r in rows), max(r["e_need_f009"] for r in rows)],
            Pal4=dict(F=[p4[f]["F_E_lo"], p4[f]["F_E_mid"], p4[f]["F_E_hi"]],
                      del_CSD1=[p4[f]["frac_del_E_mid"]["CSD1"], p4[f]["frac_del_E_hi"]["CSD1"]],
                      del_seeded=[p4[f]["frac_del_E_mid"]["CSD1_seeded"], p4[f]["frac_del_E_hi"]["CSD1_seeded"]],
                      e_need_068=p4[f]["e_need_f068"], e_need_009=p4[f]["e_need_f009"],
                      R3_pc=p4[f]["R3_pc"], x3=p4[f]["x3"]),
            tide_p4=tide[f]["Pal4"])
    say("\nSUMMARY")
    for f in A0:
        s = summ[f]
        say(f"  [{f}] 12 cells: F(e_MW) {s['F_MW'][0]:.6f}-{s['F_MW'][1]:.6f}; F(Pal4) {s['F_Pal4'][0]:.4f}-{s['F_Pal4'][1]:.4f}; "
            f"delivered at e_MW {s['del_MW'][0]*100:.2f}-{s['del_MW'][1]*100:.2f} %, at Pal4 {s['del_Pal4'][0]*100:.2f}-{s['del_Pal4'][1]*100:.2f} %")
        say(f"  [{f}] e_need(6.8 %) {s['e_need_068'][0]:.3f}-{s['e_need_068'][1]:.3f}; e_need(0.9 %) {s['e_need_009'][0]:.3f}-{s['e_need_009'][1]:.3f} a0")
        say(f"  [{f}] Pal 4's own caustic: F {s['Pal4']['F'][1]:.4f} at E_mid; delivered {s['Pal4']['del_CSD1'][0][0]*100:.1f}-"
            f"{s['Pal4']['del_CSD1'][0][1]*100:.1f} % (CSD1) / {s['Pal4']['del_seeded'][0][0]*100:.1f}-{s['Pal4']['del_seeded'][0][1]*100:.1f} % (seeded)")
    say(f"\nseconds: {time.time() - T0:.1f}")
    J = dict(lane="EXTFIELD", mutate=MUT, swe1_sha256=SWE1_SHA, units="a0, r_M, M_b",
             law="nu(y) = 1/2 + sqrt(1/4 + 1/y)", e_N="e" if MUT else "e^2/(1+e)",
             produced_by="extfield.py (this folder); all inputs read from committed files",
             inputs=dict(
                 cells="closure_2026_11_22/HRE1_held_region_edge/hre1_numbers.json (x_k, R_k, Q_k, x_ta; k = 3 rows)",
                 supply="closure_2026_12_08/SWE1_supply_wall_external_field (NOGO1 N12: 59.49 / 59.50 M_b)",
                 e_MW="closure_2026_12_08/SWE1_supply_wall_external_field: G_MW = 1.191e-12 m s^-2, e = G_MW/a0",
                 e_Pal4="closure_2026_12_07/PAL1_outer_halo_globulars/pal1.out lines 9-10 (Hernquist a_H 3 kpc, E_lo/E_mid/E_hi)",
                 R3_law="closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md: R_3 = 23 pc (M/1 Msun)^0.336",
                 delivery="closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md dated note: CSD1 0.9-6.8 % (1.7-12 % seeded)",
                 tfd3="closure_2026_11_29/TFD3_energy_angular_momentum_exchange/direct_summary.json: 15.1-16.5 %",
                 fields_class="closure_2026_11_19/EFR1_external_field_rule_search/RESULT.md line 90: 0.01-0.02 a0",
                 tide="closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py rJ formula; SFR1 addendum A4 for the tidal tensor"),
             gate_row="G0b (rule 6's charge), route C3 delivery; G0b stays FAILS",
             footings=out, pal4=p4, tide=tide, pal14=pal14, fields_on_record=rec, summary=summ, turn=turn, disc=disc,
             controls=ctl, failed=failed, words=words, seconds=time.time() - T0, log=LOG)
    json.dump(J, open(os.path.join(HERE, "numbers" + TAG + ".json"), "w"), indent=1)
    open(os.path.join(HERE, "extfield" + TAG + ".out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
