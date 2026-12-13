"""QW8_G2_SCREEN falsifier: the best member's full card and the inner-GC (R_GC < 5 kpc) prediction.

The best member is chosen deterministically from qw8_scan.json: fewest failed checks (C1, C2a, C3C4, C5, C6a,
C6b, C7 over both footings), ties broken by the smaller summed band distance, then by the lexicographic
parameter string.  Under NO-SCREEN it is reported as the LEAST-FAILING member, labelled information.

The inner-GC falsifier uses the record's own cluster cells (D10): each cluster's internal structure held fixed
and only its Galactocentric radius changed, so the environment is the only variable.  The ambient field and
density come from the record's Hernquist MW model (M_b 6e10 Msun, a = 3 kpc); the sigma columns are D10's own
predicted sigma_p at Upsilon_V 1.67 (AQUAL and Newton), so the screen's prediction is the S-weighted
interpolation between two committed numbers, not a new fit.

kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import json
import math

import numpy as np

import qw8_common as Q

OUT = []
RES = {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


# ---------------------------------------------------------------- pick the best member
SC = json.load(open("qw8_scan.json"))
ROWS = SC["rows"]
KEYS = ("C1", "C2a", "C3C4", "C5", "C6a", "C6b", "C7")


def nfail(r):
    n = 0
    for foot in Q.FOOT:
        d = r["feet"].get(foot, {})
        if "stop" in d:
            n += len(KEYS) - 1
            continue
        if not (d.get("chi2") is not None and d["chi2"] <= Q.CHI2_LINE):
            n += 1
        if not (d.get("S4") is not None and Q.band_ok(d["S4"], foot) and d.get("EXT") is not None
                and Q.band_ok(d["EXT"], foot)):
            n += 1
        if not (d.get("C2a") is not None and d["C2a"] <= Q.PAL4_LINE):
            n += 1
        if not (d.get("park") is not None and d["park"] <= 1.0):
            n += 1
        if not d.get("C6a_ok"):
            n += 1
        if not (d.get("mwS") is not None and min(d["mwS"]) >= 0.99):
            n += 1
        if not d.get("health"):
            n += 1
        if not (d.get("minF") is not None and d["minF"] >= 0.5):
            n += 1
    return n


def bandpen(r):
    v = 0.0
    for foot in Q.FOOT:
        d = r["feet"].get(foot, {})
        s4 = d.get("S4")
        if s4 is not None:
            v += Q.M.band_dist(s4, foot)
    return v


best = min(ROWS, key=lambda r: (nfail(r), bandpen(r), json.dumps(r["p"], sort_keys=True)))

# the analytic corner (D3/D10) is not in the scan grid; evaluate it and take it if it fails fewer checks
WMAX = 0.5 * (np.log10(Q.GE_SUN / Q.A0["alt"]) - np.log10(Q.GE_WB / Q.A0["canonical"])) / 3.26
V0 = np.log10(Q.GE_WB / Q.A0["canonical"]) + 2.0 * WMAX
CORNER = Q.screen("F9", v0=float(V0 - WMAX / 2), u1=-12.0, u2=-9.2, w=float(WMAX / 2))


def grade_one(scr):
    rec = dict(fam=scr["fam"], p=dict(scr["p"]), feet={}, all_ok=False)
    for foot in Q.FOOT:
        a0 = Q.A0[foot]
        g2 = Q.c1_g2(scr, foot, a0, full=True, pool_to=1e9)
        p4 = Q.c2a_pal4(scr, foot, a0)
        su = Q.c3_c4_sun(scr, foot, a0)
        ln = Q.c6a_lengths(scr, foot, a0)
        mw = Q.c6b_mw(scr, foot, a0)
        hl = Q.c5_health(scr, foot, a0)
        c7 = Q.c7_sfr1(scr, foot, a0)
        rec["feet"][foot] = dict(chi2=g2["chi2"], S4=g2["S4"], EXT=g2["EXT"], C2a=p4["maxS"],
                                 park=su["park"], C3C4_ok=bool(su["ok"]), worst_planet=su["worst_planet"],
                                 C6a_ok=bool(ln["ok"]), len_minS=ln["minS_inside"], mwS=mw["S"],
                                 health=hl["ok"], minF=c7["minF"])
    rec["all_ok"] = all(d["C2a"] <= Q.PAL4_LINE and d["C3C4_ok"] and d["C6a_ok"] and d["health"]
                        and min(d["mwS"]) >= 0.99 for d in rec["feet"].values())
    return rec


CAND = [("scan", best), ("corner", grade_one(CORNER))]
best = min(CAND, key=lambda t: (nfail(t[1]), bandpen(t[1])))[1]
P("QW8_G2_SCREEN falsifier -- best (least-failing) member, chosen deterministically from qw8_scan.json")
P("  %s  %s   failed checks (of %d over both footings): %d"
  % (best["fam"], json.dumps(best["p"], sort_keys=True), 2 * len(KEYS), nfail(best)))
P("  candidate pool: the best scan member and the analytic F9 corner (D3); the smaller failure count wins.")
P("  graded members in the scan: %d; admissible (all checks, both footings): %d"
  % (SC["n"], len(SC["admissible"])))
P("")

scr = Q.screen(best["fam"], **best["p"])
P("  functional form: %s" % Q.FAMILIES[best["fam"]]["note"])
P("")

# ---------------------------------------------------------------- the full card
P("== 1. The full card, both footings (every check with its number)")
for foot in Q.FOOT:
    a0 = Q.A0[foot]
    g2 = Q.c1_g2(scr, foot, a0, full=True, pool_to=1e9)
    p4 = Q.c2a_pal4(scr, foot, a0)
    c2b = Q.c2b_floor(scr, foot, a0)
    su = Q.c3_c4_sun(scr, foot, a0)
    ln = Q.c6a_lengths(scr, foot, a0)
    mw = Q.c6b_mw(scr, foot, a0)
    hl = Q.c5_health(scr, foot, a0)
    c7 = Q.c7_sfr1(scr, foot, a0)
    P("  -- %s (a0 = %.4e m/s^2)" % (foot, a0))
    P("     C1  G2      bins chi2 %9.4f (line 14.067)   S4 %s (band %s)   EXT %s"
      % (g2["chi2"], "%.6f" % g2["S4"] if g2["S4"] is not None else "n/a",
         "%.4f-%.4f" % Q.BAND[foot], "%.6f" % g2["EXT"] if g2["EXT"] is not None else "n/a"))
    P("     C2a G6      Pal 4 max S %.3e (line 0.02)   -> %s" % (p4["maxS"], "PASS" if p4["ok"] else "FAIL"))
    P("     C2b floor   r99(Pal 4) %s pc (floor %.2f pc)  -> %s"
      % (["%.2f" % x for x in c2b["r99_pc"]], c2b["floor"], "PASS" if c2b["ok"] else "FAIL"))
    P("     C3  G1      Q2/Park %.4g (line 1.0)         -> %s" % (su["park"], "PASS" if su["ok_g1"] else "FAIL"))
    P("     C4  G3      worst planet %.3g, ppn %.2e     -> %s" % (su["worst_planet"], su["ppn"],
                                                                  "PASS" if su["ok_g3"] else "FAIL"))
    P("     C5  G8      %s -> %s" % (hl["msg"][:150], "PASS" if hl["ok"] else "FAIL"))
    P("     C6a G10a    min S inside LMAX %.3e (line 0.99), r99 %.3g pc -> %s (card label %s)"
      % (ln["minS_inside"], ln["max_pc"], "PASS" if ln["ok"] else "FAIL", ln["label"]))
    P("     C6b G12     S at 8/20 kpc %s -> %s" % (["%.3e" % x for x in mw["S"]], "PASS" if mw["ok"] else "FAIL"))
    P("     C7  SFR1    min F^(q) %.4f (line 0.5), growth %.3g -> %s"
      % (c7["minF"], c7["growth"], "PASS" if c7["ok"] else "FAIL"))
    RES[foot] = dict(chi2=g2["chi2"], S4=g2["S4"], EXT=g2["EXT"], pal4=p4["maxS"], park=su["park"],
                     len_minS=ln["minS_inside"], mwS=mw["S"], minF=c7["minF"], health=hl["ok"])
P("")

# ---------------------------------------------------------------- the inner-GC falsifier
P("== 2. The inner-GC (R_GC < 5 kpc) prediction -- the immediate falsifier")
P("   The record's own cluster cells (D10) with their internal structure held fixed and only R_GC changed.")
P("   sigma columns are D10's predicted sigma_p at Upsilon_V 1.67 (AQUAL and Newton), README 'The numbers'.")
CL = [  # name, R_GC kpc, r_h pc, sigma_obs, eso, sigma_AQUAL, sigma_Newton
    ("NGC 2419", 95.93, 19.76, 4.7709, 0.4808, 5.81, 4.36),
    ("NGC 2419 @ 4 kpc", 4.0, 19.76, 4.7709, 0.4808, 5.81, 4.36),
    ("NGC 2419 @ 2 kpc", 2.0, 19.76, 4.7709, 0.4808, 5.81, 4.36),
    ("Pal 14", 68.55, 27.63, 0.71, 0.16, 1.41, 0.56),
    ("Pal 3", 98.17, 20.16, 1.70, 0.34, None, None),
    ("Pal 4", 104.05, 15.88, 0.88, 0.185, 2.16, 0.97),
]
MCL = {"NGC 2419": 1.67 * 5.021021193819449e5, "Pal 14": 1.67 * 1.1564305789366848e4,
       "Pal 3": 1.67 * 1.2929540492572054e4, "Pal 4": 1.67 * 1.8381893522253922e4}
P("%-18s %7s %8s %10s %10s %9s %8s %9s %8s %8s" % ("cluster", "R_GC", "g_amb/a0", "rho_amb", "|Phi|/c^2",
                                                    "S", "sigma_N", "sigma_pred", "obs", "pull"))
tab = {}
for nm, R, rh, so, eso, sA, sN in CL:
    base = nm.split(" @")[0]
    g = float(Q.mw_g(np.array([R * Q.KPC]))[0])
    rho = float(Q.mw_rho(np.array([R * Q.KPC]))[0])
    M = MCL[base]
    yint = float(Q.phi_depth(M, rh * Q.PC))
    ctx = dict(M=np.array([M]), r=np.array([rh * Q.PC]), T=np.zeros(1), g=np.zeros(1), rho=np.zeros(1))
    S = float(np.atleast_1d(Q.S_of(scr, ctx, Q.A0["canonical"], g))[0])
    if sA is not None:
        sp = sN * math.sqrt(max(1.0 + S * ((sA / sN) ** 2 - 1.0), 0.0))
        pull = (sp - so) / eso
        line = "%-18s %7.2f %8.3f %10.2e %10.2e %9.4f %8.2f %9.2f %8.2f %+8.2f" % (nm, R, g / Q.A0["canonical"], rho, yint, S, sN, sp, so, pull)
        tab[nm] = dict(R_kpc=R, g_amb=g, rho=rho, yint=yint, S=S, sigma_newton=sN, sigma_pred=sp, obs=so, eso=eso, pull=pull)
    else:
        line = "%-18s %7.2f %8.3f %10.2e %10.2e %9.4f %8s %9s %8.2f %8s" % (nm, R, g / Q.A0["canonical"], rho, yint, S, "-", "-", so, "-")
        tab[nm] = dict(R_kpc=R, g_amb=g, rho=rho, yint=yint, S=S, obs=so, eso=eso)
    P(line)
RES["inner_gc"] = tab
P("")
P("   The two placements of the SAME cluster differ only in the environment:")
P("     outer (R_GC = 95.93 kpc): g_amb/a0 = %.3f, rho_amb = %.2e kg/m^3, S = %.4f"
  % (tab["NGC 2419"]["g_amb"] / Q.A0["canonical"], tab["NGC 2419"]["rho"], tab["NGC 2419"]["S"]))
P("     inner (R_GC = 4 kpc):    g_amb/a0 = %.3f, rho_amb = %.2e kg/m^3, S = %.4f"
  % (tab["NGC 2419 @ 4 kpc"]["g_amb"] / Q.A0["canonical"], tab["NGC 2419 @ 4 kpc"]["rho"], tab["NGC 2419 @ 4 kpc"]["S"]))
P("")
P("   FALSIFIER (immediate): the screen predicts NGC 2419's velocity dispersion at R_GC = 4 kpc to be")
_nn = lambda x: float("nan") if x is None else float(x)
P("   %.2f km/s against a Newtonian %.2f (S = %.3f); the record's measured value is %.2f +- %.2f, i.e. a pull"
  % (_nn(tab["NGC 2419 @ 4 kpc"].get("sigma_pred")), _nn(tab["NGC 2419 @ 4 kpc"].get("sigma_newton")),
     tab["NGC 2419 @ 4 kpc"]["S"], tab["NGC 2419 @ 4 kpc"]["obs"], tab["NGC 2419 @ 4 kpc"]["eso"]))
P("   of %+0.2f sigma from the prediction and %+0.2f sigma from Newton."
  % (_nn(tab["NGC 2419 @ 4 kpc"].get("pull")),
     (_nn(tab["NGC 2419 @ 4 kpc"].get("sigma_newton")) - tab["NGC 2419 @ 4 kpc"]["obs"]) / tab["NGC 2419 @ 4 kpc"]["eso"]))
P("   A measured inner-GC dispersion at its Newtonian value with <= 1%% errors, or the AQUAL value, decides")
P("   between S = 0 and S = 1 at R_GC < 5 kpc -- the one place the two invariants take values no outer GC takes.")
P("")
P("QW8_G2_SCREEN FALSIFIER COMPLETE: best member %s %s, %d failed checks."
  % (best["fam"], json.dumps(best["p"], sort_keys=True), nfail(best)))
json.dump(RES, open("qw8_falsifier.json", "w"), indent=1, default=str)
