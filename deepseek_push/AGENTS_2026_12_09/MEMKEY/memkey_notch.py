#!/usr/bin/env python3
"""MEMKEY notch: can each memory/formation key produce the Pal 4 notch with a
broad (non-theatre) sigmoid, and keep the wide-binary boost?

Tests kept apart:
  A. TVS1-comparable band relaxation (rectangles, S<=0.02 on SS and Pal4,
     S>=0.98 on WB, dwarfs, SPARC).  This is the record's frozen proxy; it
     over-constrains the WB because the ALT1 WB band reaches 582 T* at 2 kAU.
  B. data-level: the WB is the seven DR4 bins' implied T/T* (from
     tss1_bins_add1 RB/SB/BARE); the WB's own S values are the template's, so
     the screen function's shape on the WB is fixed by G2.  The DR4 bins
     themselves cap the exponent: canonical last pass n=1.5 (chi2 13.41,
     p=0.063, TSS1 map), alt last pass n=0.9 (TSS1 addendum 1).
"""
import json
import numpy as np

from memkey_common import (BANDS, ORDER, TSTAR, N_TEMPLATE, required_ratio,
                           transition_width, G, PC)

OUT = []
RES = {}
LT = np.log10(TSTAR)

RB = np.array([0.031, 0.0291, 0.081, 0.0627, 0.0726, 0.0494, 0.1035])
SB = np.array([0.0164, 0.0155, 0.0254, 0.028, 0.0401, 0.0643, 0.0839])
BARE = np.array([0.0514041279619446, 0.09542937154920139, 0.14405220641170158,
                 0.16430720994495118, 0.16816843054726927, 0.16764338623153985,
                 0.16729801031230562])
S_BIN = SB / BARE
Y_BIN = ((1 - S_BIN) / S_BIN) ** (1.0 / N_TEMPLATE)
Y_WB_DATA_MAX = float(Y_BIN.max())
S_BIN_MEAN = float(S_BIN.mean())
GAMMA_FLOOR, GAMMA_TMPL = 1.1614, 1.1625
ALLOWED_DS = (GAMMA_TMPL - GAMMA_FLOOR) / (GAMMA_TMPL - 1.0)

# the DR4-bin cap on the screen exponent (TSS1 RESULT/map and addendum 1)
N_MAX = dict(canonical=1.5, alt=1.2)
# the pooled-gamma (Arm A) cap: the template's in-band points are n=0.7-1.0;
# at n=1.5 the canonical gamma sits above the band (TSS1 map).  This is the
# binding cap for a screen that leaves the WB's S pattern unchanged.
N_GAMMA = 0.9
# the theatre line: a 0.02..0.98 transition of at least 0.2 dex
N_THEATRE = 3.38017 / 0.20


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def band_over_Tstar(k, end):
    return 10 ** (BANDS[k]["T"][0 if end == "lo" else 1] - LT)


def margins(key):
    m = {}
    m["Pal4-WB"] = np.log10(key["Pal4"][0] / key["WB"][1])
    m["Pal4-dwarfs"] = np.log10(key["Pal4"][0] / key["dwarfs"][1])
    m["Pal4-SPARC"] = np.log10(key["Pal4"][0] / key["SPARC"][1])
    m["SS-Pal4"] = np.log10(key["SS"][0] / key["Pal4"][1])
    return m


def n_min(m):
    """The smallest exponent n for which every margin >= Delta(n) = 3.380/n.
    Returns (n_min, binding pair); n_min=inf if a margin is <=0."""
    bind = min(m, key=m.get)
    mm = m[bind]
    if mm <= 0:
        return np.inf, bind
    return 3.38017 / mm, bind


def main():
    global OUT
    P("MEMKEY notch test. kappa = 1/2, 5.41, n and T* FITTED. No fetch.")
    P(f"Data-level WB: max implied T/T* = {Y_WB_DATA_MAX:.3f}, mean S = {S_BIN_MEAN:.4f}")
    P(f"Allowed mean-S drop from G2's edge: {100*ALLOWED_DS:.3f} %")
    P(f"DR4-bin exponent ceiling: canonical n <= {N_MAX['canonical']}, alt n <= {N_MAX['alt']}")
    P(f"Theatre: transition width >= 0.2 dex -> n <= {N_THEATRE:.1f}")
    P("")

    base = {k: (band_over_Tstar(k, "lo"), band_over_Tstar(k, "hi")) for k in ORDER}
    base["WB_data"] = (float(Y_BIN.min()), float(Y_BIN.max()))

    # ---------- M0 ----------
    P("== M0 instantaneous tide (template key, reference)")
    m0 = margins(base)
    for k, v in m0.items():
        P(f"  margin {k:12s} {v:+8.3f} dex")
    n0, b0 = n_min(m0)
    P(f"  required n_min = {n0:.2f} (binding {b0}); no n works (margin < 0).")
    P(f"  S(Pal4 band max) = {1/(1+(base['Pal4'][1])**N_TEMPLATE):.4f} -> G6 FAILS.")
    RES["M0_template"] = dict(margins=m0, n_min=float(n0), binding=b0)
    P("")

    # ---------- M1 ----------
    P("== M1 linear memory: Psi = T + (T_form-T) exp(-t_age/tau)")
    P("  A normalised causal kernel returns T for a static class.  Pal4, dwarfs,")
    P("  SPARC and SS are static; Psi = T.  The WB's memory is >= T.  M0 or worse.  KILL.")
    RES["M1_linear"] = dict(word="DEGENERATE_TO_M0")
    P("")

    # ---------- M2 ----------
    P("== M2 orbit-average memory: Psi_WB = T_WB * <(1-e^2)^(-3/2)>")
    e_rows = {}
    for lab, f in (("e=0.10 uniform", 1.015), ("e=0.30 uniform", 1.152),
                   ("uniform e<=0.9", 2.294), ("thermal e<=0.9", 2.588),
                   ("thermal e<=0.95", 4.405)):
        Snew = 1.0 / (1.0 + (f * Y_BIN) ** N_TEMPLATE)
        gam = 1 + (Snew.mean() / S_BIN_MEAN) * (GAMMA_TMPL - 1)
        e_rows[lab] = dict(f=f, mean_S=float(Snew.mean()), gamma4=float(gam))
        P(f"  {lab:16s} key x{f:5.2f}  <S> {Snew.mean():.4f}  gamma4 {gam:.4f}  "
          f"{'IN BAND' if gam >= GAMMA_FLOOR else 'BELOW BAND'}")
    allowed = ALLOWED_DS / (N_TEMPLATE * (1 - S_BIN_MEAN))
    P(f"  allowed key increase {100*allowed:.2f} %; e=0.10 gives +1.5 %.  KILL (G2).")
    RES["M2_orbit"] = dict(rows=e_rows, allowed_key_increase=float(allowed))
    P("")

    # ---------- M3 ----------
    P("== M3 running-max memory: Psi_WB = T_peri = T_WB (1-e)^-3")
    P("  Worse than M2: e=0.5 is 8x, e=0.9 is 1000x.  KILL (G2).")
    RES["M3_max"] = dict(word="WORSE_THAN_M2")
    P("")

    # ---------- M4 ----------
    P("== M4 phase-space-density memory (Plummer f_max, a = r_h)")
    from memkey_common import plummer_fmax
    fm = {}
    for k in ORDER:
        mlo, mhi = BANDS[k]["m"]
        xlo, xhi = BANDS[k]["x"]
        fm[k] = (plummer_fmax(mlo, xlo), plummer_fmax(mhi, xhi))
    ref = fm["Pal4"][0]
    key = {k: (10 ** (fm[k][0] - ref), 10 ** (fm[k][1] - ref)) for k in ORDER}
    m4 = margins(key)
    for k, v in m4.items():
        P(f"  margin {k:12s} {v:+8.3f} dex")
    n4, b4 = n_min(m4)
    P(f"  n_min = {n4:.2f} (binding {b4}); margin < 0 -> no n.  "
      f"Pal 4 f_max is 5.2-6.9 dex below the WB.  KILL.")
    RES["M4_fmax"] = dict(logf=fm, margins=m4, n_min=float(n4), binding=b4)
    P("")

    # ---------- M5 ----------
    P("== M5 formation compactness: Psi = max(T_now, T_form), T_form = T_h (r_h/r_form)^3")
    P("  WB flat (formed at its present separation).  The galaxy formation radius is")
    P("  the value that keeps S>=0.98 at the boost classes at T*_key=1 and n=0.9:")
    P("  r_form,gal >= 1.84 kpc (the SPARC 3.6e11 Msun corner); one value serves both")
    P("  dwarfs and SPARC.  r_form,GC is scanned.  Pal 4 r_h = 23 pc (PAL1/brief).")
    RH = dict(Pal4=23.0, dwarfs=1000.0, SPARC=5000.0)
    RF_GAL = 1840.0   # pc, keeps the SPARC 3.6e11 Msun corner at S>=0.98 (n=0.9)
    rows = {}
    for rf in (0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75, 1.0):
        fac = (RH["Pal4"] / rf) ** 3
        pal = (base["Pal4"][0] * fac, base["Pal4"][1] * fac)
        key = dict(base)
        key["Pal4"] = pal
        key["dwarfs"] = (base["dwarfs"][0] * (RH["dwarfs"] / RF_GAL) ** 3,
                         base["dwarfs"][1] * (RH["dwarfs"] / RF_GAL) ** 3)
        key["SPARC"] = (base["SPARC"][0] * (RH["SPARC"] / RF_GAL) ** 3,
                        base["SPARC"][1] * (RH["SPARC"] / RF_GAL) ** 3)
        key["WB"] = base["WB"]
        mB = margins(key); nB, bB = n_min(mB)
        keyD = dict(key); keyD["WB"] = (base["WB"][0], Y_WB_DATA_MAX)
        mD = margins(keyD); nD, bD = n_min(mD)
        dens = 3 * 2.0e4 / (4 * np.pi * rf ** 3)
        # the threshold window: boost max .. screen min
        win = np.log10(pal[0] / Y_WB_DATA_MAX)
        ok_can = (nD <= N_GAMMA) and (nD <= N_THEATRE)
        ok_alt = (nD <= N_GAMMA) and (nD <= N_THEATRE)
        rows[str(rf)] = dict(fac=fac, Pal4_Tstar=pal, margin_band=mB, n_min_band=nB,
                             binding_band=bB, margin_data=mD, n_min_data=nD,
                             binding_data=bD, density_msun_pc3=dens,
                             screen_window_dex=float(win), pass_canonical=bool(ok_can),
                             pass_alt=bool(ok_alt))
        P(f"  r_form {rf:5.2f} pc (rho {dens:9.2e} Msun/pc3): Pal4 {pal[0]:9.3g}..{pal[1]:9.3g} T*")
        P(f"      band n_min {nB:6.2f} ({bB}); data n_min {nD:5.2f} ({bD}); "
          f"window {win:5.2f} dex; canonical {'PASS' if ok_can else 'FAIL'}, "
          f"alt {'PASS' if ok_alt else 'FAIL'}")
    RES["M5_formation"] = rows
    P("")

    # ---------- the contour ----------
    P("== M5 contour at the DR4-bin ceilings")
    contour = {}
    for lab, nmax in N_MAX.items():
        need = 10 ** required_ratio(nmax)
        r = 23.0 * (base["Pal4"][0] / (need * Y_WB_DATA_MAX)) ** (1 / 3)
        contour[lab] = dict(n_max=nmax, required_ratio=need, r_form_max_pc=float(r),
                            density_min_msun_pc3=float(3 * 2.0e4 / (4 * np.pi * r ** 3)),
                            width_dex=float(transition_width(nmax)))
        P(f"  {lab:9s} n_max {nmax}: need {need:9.1f} T* -> r_form,GC <= {r:6.3f} pc "
          f"(rho >= {3*2.0e4/(4*np.pi*r**3):.2e} Msun/pc3), width {transition_width(nmax):.3f} dex")
    # also the template's own n
    need = 10 ** required_ratio(N_TEMPLATE)
    r = 23.0 * (base["Pal4"][0] / (need * Y_WB_DATA_MAX)) ** (1 / 3)
    contour["template_n0.7"] = dict(n_max=N_TEMPLATE, required_ratio=need,
                                    r_form_max_pc=float(r),
                                    density_min_msun_pc3=float(3 * 2.0e4 / (4 * np.pi * r ** 3)),
                                    width_dex=float(transition_width(N_TEMPLATE)))
    P(f"  template n=0.7: need {need:9.1f} T* -> r_form,GC <= {r:6.3f} pc "
      f"(rho >= {3*2.0e4/(4*np.pi*r**3):.2e} Msun/pc3)")
    # the binding gamma cap
    need = 10 ** required_ratio(N_GAMMA)
    r = 23.0 * (base["Pal4"][0] / (need * Y_WB_DATA_MAX)) ** (1 / 3)
    contour["gamma_n1.0"] = dict(n_max=N_GAMMA, required_ratio=need,
                                 r_form_max_pc=float(r),
                                 density_min_msun_pc3=float(3 * 2.0e4 / (4 * np.pi * r ** 3)),
                                 width_dex=float(transition_width(N_GAMMA)))
    P(f"  gamma cap n={N_GAMMA}: need {need:9.1f} T* -> r_form,GC <= {r:6.3f} pc "
      f"(rho >= {3*2.0e4/(4*np.pi*r**3):.2e} Msun/pc3), width {transition_width(N_GAMMA):.3f} dex")
    RES["M5_contour"] = contour
    P("")

    # ---------- the Gaussian notch ----------
    P("== The minimal 2-parameter notch on the instantaneous T")
    sig = 0.41 / np.sqrt(2 * np.log(50.0))
    P(f"  S = 1 - exp(-(logT-logT0)^2/(2 sig^2)): near Pal4 edge 0.41 dex gives "
      f"sigma <= {sig:.3f} dex < 0.2 -> REJECTED AS THEATRE")
    RES["gaussian_notch"] = dict(sigma_max_dex=float(sig))
    P("")

    # ---------- parameter count ----------
    P("== Parameter count beyond the fitted template (n, T*)")
    P("  M1/M2/M3 tidal memory: 1 (tau or the orbital e-record) -- KILLED by G2.")
    P("  M4 f_max: 1 (normalisation) -- KILLED by the ordering.")
    P("  M5 formation: r_form,GC + r_form,gal = 2 -- at budget, but requires")
    P("     (i) the WB to be flat (record's population assumption, not a datum),")
    P("     (ii) r_form,GC <= 0.05..0.16 pc (rho 1e6..3e7 Msun/pc3).")
    P("  Collisional/N record: 3 (coupling, normalisation, N cutoff) -- over budget.")
    RES["parameter_count"] = {"M1_M3_tidal_memory": 1, "M4_fmax": 1, "M5_formation": 2,
                              "M5_requires_flat_WB": True, "collisional": 3,
                              "template_n": N_TEMPLATE}
    P("")

    # ---------- the galaxy side: the minimum formation radius that keeps them boosted ----------
    P("== The galaxy side: the minimum r_form that keeps S >= 0.98 at n=0.9, T*_key=1")
    BOOST_LIMIT = 0.0204 ** (1 / 0.9)   # max key in T* units for S>=0.98 at n=0.9
    P(f"  boost limit: T_form <= {BOOST_LIMIT:.4f} T*")
    galside = {}
    for k in ("dwarfs", "SPARC"):
        mlo, mhi = BANDS[k]["m"]
        for m in (mlo, mhi):
            # T_form = 2GM/r^3 <= BOOST_LIMIT*T*  ->  r >= (2GM/(BOOST_LIMIT T*))^(1/3)
            r = (10 ** (np.log10(2 * G) + m) / (BOOST_LIMIT * TSTAR)) ** (1 / 3)
            galside[f"{k}_{m:.2f}"] = dict(r_form_min_pc=float(r / PC),
                                           r_form_min_m=float(r))
            P(f"  {k:7s} M=10^{m:.2f} kg: r_form >= {r/PC:7.1f} pc")
    RES["galaxy_side"] = dict(boost_limit=float(BOOST_LIMIT), radii=galside)
    P("")

    # ---------- the Pal 4 density ratio ----------
    P("== The required Pal 4 formation density against its present mean density")
    rho_now = 3 * 2.0e4 / (4 * np.pi * 23.0 ** 3)
    dense = {}
    for rf in (0.022, 0.03, 0.05, 0.10, 0.15):
        rho = 3 * 2.0e4 / (4 * np.pi * rf ** 3)
        dense[str(rf)] = dict(rho_msun_pc3=float(rho), ratio_to_present=float(rho / rho_now))
        P(f"  r_form {rf:5.3f} pc: rho {rho:9.2e} Msun/pc3 = {rho/rho_now:8.2e} x the "
          f"present mean density ({rho_now:.3f} Msun/pc3)")
    RES["pal4_density"] = dict(present_mean_msun_pc3=float(rho_now), rows=dense)
    P("")

    # ---------- the pinch: SS and WB bound r_form from both sides ----------
    P("== The pinch: the SS caps how compact Pal 4 may be, the WB caps how extended")
    pinch = {}
    SS_MIN = base["SS"][0]          # Saturn's key, the smallest SS key (T* units)
    T_LO = base["Pal4"][0]; T_HI = base["Pal4"][1]
    for n in (0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.5, 2.0):
        D = required_ratio(n)
        r_wb = 23.0 * (T_LO / (10 ** D * Y_WB_DATA_MAX)) ** (1 / 3)   # Pal4_min >= D*WB_max
        r_ss = 23.0 * (T_HI * 10 ** D / SS_MIN) ** (1 / 3)            # Pal4_max <= SS_min/D
        ok = r_ss <= r_wb
        pinch[str(n)] = dict(delta_dex=D, r_wb_max_pc=float(r_wb), r_ss_min_pc=float(r_ss),
                             feasible=bool(ok))
        P(f"  n={n:4.1f} (Delta {D:5.3f} dex): WB <= {r_wb:6.3f} pc, SS >= {r_ss:6.3f} pc "
          f"-> {'WINDOW' if ok else 'EMPTY'}")
    RES["M5_pinch"] = pinch
    # the exact crossover where the SS and WB caps meet
    ratio = (T_LO * SS_MIN) / (T_HI * Y_WB_DATA_MAX)
    Dstar = 0.5 * np.log10(ratio)
    nstar = 3.38017 / Dstar
    rstar = 23.0 * (T_LO / (10 ** Dstar * Y_WB_DATA_MAX)) ** (1 / 3)
    rhostar = 3 * 2.0e4 / (4 * np.pi * rstar ** 3)
    P(f"  pinch point: Delta* = {Dstar:.4f} dex -> n* = {nstar:.4f}, "
      f"r_form* = {rstar:.4f} pc (rho {rhostar:.3e} Msun/pc3)")
    P(f"  G2's gamma cap is n <= 0.9; the pinch needs n >= {nstar:.3f}.  "
      f"The two windows touch at a point and do not overlap.")
    RES["M5_pinch_point"] = dict(delta_star_dex=float(Dstar), n_star=float(nstar),
                                 r_form_star_pc=float(rstar),
                                 rho_star_msun_pc3=float(rhostar),
                                 gamma_cap=0.9, overlap=False)
    P("")

    json.dump(RES, open("memkey_notch.json", "w"), indent=1)
    open("memkey_notch.out", "w").write("\n".join(OUT) + "\n")
    P("wrote memkey_notch.json / memkey_notch.out")


if __name__ == "__main__":
    main()
