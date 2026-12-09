#!/usr/bin/env python3
"""MEMKEY models: the class-level arithmetic of five memory/formation keys.

Every input is committed:
  ALT1 band table (closure_2026_12_08/ALT1_screen_alternation_g2_g6/RESULT.md)
  T* = 4.22e-26 s^-2, n = 0.7 (deepseek_push/DR4_CLOSURE_2026_12_09/TVS1_RESULT.md,
    TSS1 addendum 1)
  the DR4 per-bin screened/bare excesses RB, SB and BARE (TSS1 bins_add1 json,
    closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_bins_add1.json)
  the gamma4 band 1.1614-1.1814 and the template's 1.1625 (TSS1 RESULT addendum 1)
  PAL1's Plummer mass model a_m = s*r_h,l, s = 1 (PAL1_CRITERIA.md)
Assumptions are named where used: isotropic Plummer profiles, a Kepler
eccentricity distribution for the orbit average, and formation radii that are
scanned, not read.
"""
import json
import numpy as np
from scipy.optimize import linprog

from memkey_common import (G, MSUN, PC, BANDS, ORDER, TSTAR, N_TEMPLATE,
                           sigmoid, required_ratio, transition_width,
                           plummer_tidal_ceiling, plummer_fmax,
                           orbit_average_factor, pericentre_factor)

OUT = []
RES = {}


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def logT(k, end):
    return BANDS[k]["T"][0 if end == "lo" else 1]


def main():
    global OUT
    lt = np.log10(TSTAR)
    P("MEMKEY model arithmetic. kappa = 1/2, 5.41, n and T* FITTED. No fetch.")
    P(f"T* = {TSTAR:.4e} s^-2, n_template = {N_TEMPLATE}")
    P("")

    # ---------- 0. the template at the class bands ----------
    P("== 0. The template S = 1/(1+(T/T*)^n) at the band edges")
    P(f"{'class':8s} {'state':5s} {'T/T* lo':>10s} {'T/T* hi':>10s} {'S lo':>7s} {'S hi':>7s}")
    tmpl = {}
    for k in ORDER:
        ylo = 10 ** (logT(k, "lo") - lt)
        yhi = 10 ** (logT(k, "hi") - lt)
        slo, shi = sigmoid(logT(k, "lo"), lt, N_TEMPLATE), sigmoid(logT(k, "hi"), lt, N_TEMPLATE)
        tmpl[k] = dict(T_over_Tstar=(ylo, yhi), S=(slo, shi))
        P(f"{k:8s} {BANDS[k]['state']:5s} {ylo:10.3e} {yhi:10.3e} {slo:7.4f} {shi:7.4f}")
    RES["template_at_bands"] = tmpl
    P("")
    P("  Pal 4 sits at S = %.3f..%.3f: the template leaves it BOOSTED, 2.4 dex below T*." % (
        tmpl["Pal4"]["S"][0], tmpl["Pal4"]["S"][1]))
    P("  The notch needs S(Pal4) <= 0.02, i.e. a key >= %.0f T* (n=0.7) or %.0f T* (n=1)."
      % (10 ** required_ratio(0.7) , 10 ** required_ratio(1.0)))
    P("")

    # ---------- 1. required ratio and transition width ----------
    P("== 1. The sigmoid's required screen/boost key ratio and 0.02..0.98 width")
    ratios = {}
    for n in (0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0):
        r = required_ratio(n)
        ratios[str(n)] = dict(ratio_dex=r, width_dex=r,
                              ratio_linear=10 ** r)
        P(f"  n={n:5.2f}  ratio {r:6.3f} dex ({10**r:12.3e} x)  width {r:6.3f} dex")
    RES["required_ratio"] = ratios
    P("")

    # ---------- 2. the eccentric-orbit memory ----------
    P("== 2. The tidal memory of a Kepler orbit (WB): <T>/T_circ and T_peri/T_circ")
    ecc = {}
    for e in (0.0, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95):
        a, b = orbit_average_factor(e), pericentre_factor(e)
        ecc[str(e)] = dict(mean=a, pericentre=b)
        P(f"  e={e:4.2f}  mean {a:8.3f}  pericentre {b:12.1f}")
    # distribution means (assumption: the e distribution is NOT in the band table)
    dist = {}
    for em in (0.9, 0.95, 0.99):
        uni = 1.0 / np.sqrt(1 - em * em)          # uniform e on [0, em]
        th = 2.0 * (1.0 / np.sqrt(1 - em * em) - 1.0)  # thermal f(e)=2e on [0, em]
        dist[str(em)] = dict(uniform=uni, thermal=th)
        P(f"  truncated at e<={em:.2f}: uniform mean {uni:.3f}, thermal mean {th:.3f}")
    RES["eccentricity"] = dict(single=ecc, distribution=dist)
    P("")

    # ---------- 3. the G2 edge: how flat must the WB key be? ----------
    P("== 3. G2's edge: the wide-binary key may not move")
    RB = np.array([0.031, 0.0291, 0.081, 0.0627, 0.0726, 0.0494, 0.1035])
    SB = np.array([0.0164, 0.0155, 0.0254, 0.028, 0.0401, 0.0643, 0.0839])
    BARE = np.array([0.0514041279619446, 0.09542937154920139, 0.14405220641170158,
                     0.16430720994495118, 0.16816843054726927, 0.16764338623153985,
                     0.16729801031230562])
    Sbin = SB / BARE
    P("  DR4 bins: bare excess, screened excess, implied S per bin")
    for i in range(7):
        P(f"    bin {i+1}: bare {BARE[i]:.4f}  screened {SB[i]:.4f}  S {Sbin[i]:.4f}")
    P(f"  mean S over the 7 bins: {Sbin.mean():.4f}")
    gamma_floor, gamma_tmpl = 1.1614, 1.1625
    allowed_dS = (gamma_tmpl - gamma_floor) / (gamma_tmpl - 1.0)
    P(f"  gamma4 floor {gamma_floor}, template {gamma_tmpl}: allowed dS/S = {allowed_dS:.5f} "
      f"({100*allowed_dS:.3f} %)")
    # dS/S = -n (1-S) dY/Y  -> allowed dY/Y
    n, S0 = N_TEMPLATE, float(Sbin.mean())
    allowed_dY = allowed_dS / (n * (1 - S0))
    P(f"  at n={n}, <S>={S0:.3f}: allowed key increase dY/Y = {allowed_dY:.5f} "
      f"({100*allowed_dY:.3f} %)")
    # what the orbit average does to the bins
    def drop(f):
        y = (SB / BARE)  # placeholder; the true y per bin is not stored
        return None
    # Reconstruct y per bin from S and the template's n: y = ((1-S)/S)^(1/n)
    ybin = ((1 - Sbin) / Sbin) ** (1.0 / n)
    P("  implied T/T* per bin: " + ", ".join(f"{v:.2f}" for v in ybin))
    for f in (1.03, 1.15, 1.54, 2.3, 2.6):
        Snew = 1.0 / (1.0 + (f * ybin) ** n)
        # gamma scales with the mean S; the bin-weighted mean is the proxy
        ratio = Snew.mean() / Sbin.mean()
        gam = 1 + ratio * (gamma_tmpl - 1)
        P(f"  key x{f:.2f}: <S> {Snew.mean():.4f} (x{ratio:.3f}), gamma4 {gam:.4f} "
          f"({'IN' if gam >= gamma_floor else 'BELOW BAND'})")
    RES["g2_edge"] = dict(
        RB=RB.tolist(), SB=SB.tolist(), BARE=BARE.tolist(), S_per_bin=Sbin.tolist(),
        mean_S=float(Sbin.mean()), gamma_floor=gamma_floor, gamma_template=gamma_tmpl,
        allowed_dS_over_S=float(allowed_dS), allowed_dY_over_Y=float(allowed_dY),
        implied_y_per_bin=ybin.tolist(),
        orbit_shift={str(f): dict(mean_S=float((1.0/(1.0+(f*ybin)**n)).mean()),
                                  gamma4=float(1 + ((1.0/(1.0+(f*ybin)**n)).mean()/Sbin.mean())*(gamma_tmpl-1)))
                     for f in (1.03, 1.15, 1.54, 2.3, 2.6)})
    P("")

    # ---------- 4. the Plummer ceiling (Pal 4 and the dwarfs) ----------
    P("== 4. Plummer ceiling: max over r of 2G M(<r)/r^3 = 2G M/a^3 (a = r_h)")
    ceil = {}
    for k in ("Pal4", "dwarfs", "SPARC", "WB"):
        mlo, mhi = BANDS[k]["m"]
        xlo, xhi = BANDS[k]["x"]
        vals = [plummer_tidal_ceiling(m, x) for m in (mlo, mhi) for x in (xlo, xhi)]
        clo, chi = min(vals), max(vals)
        ceil[k] = dict(logT=(clo, chi), T_over_Tstar=(10**(clo-lt), 10**(chi-lt)))
        P(f"  {k:7s} ceiling logT {clo:.3f}..{chi:.3f}  = {10**(clo-lt):.3e}..{10**(chi-lt):.3e} T*")
    P("  (the Plummer ceiling 2GM/a^3 equals the band's own T = 2GM/r_h^3 at each corner)")
    # direct numeric check on the Pal 4 reference profile
    M = 2.0e4 * MSUN
    a = 23 * PC
    r = np.logspace(-4, 2, 20000) * a
    T = 2 * G * M / (r * r + a * a) ** 1.5
    P(f"  numeric check: max T over r/a in [1e-4,100] = {T.max():.6e} s^-2; "
      f"2GM/a^3 = {2*G*M/a**3:.6e}; ratio {T.max()/(2*G*M/a**3):.12f}")
    P(f"  Pal 4 at r_h=23 pc, M=2e4 Msun: ceiling {T.max():.4e} s^-2 = "
      f"{T.max()/TSTAR:.4e} T*")
    RES["plummer_ceiling"] = dict(
        bands=ceil,
        pal4_check=dict(M_msun=2.0e4, a_pc=23.0, max_T=float(T.max()),
                        analytic=float(2*G*M/a**3), ratio=float(T.max()/(2*G*M/a**3)),
                        over_Tstar=float(T.max()/TSTAR)))
    P("")

    # ---------- 5. phase-space density (Plummer f_max) ----------
    P("== 5. Coarse-grained phase-space density f_max = rho0/(2 pi sigma_3d^2)^(3/2)")
    fmax = {}
    for k in ORDER:
        mlo, mhi = BANDS[k]["m"]
        xlo, xhi = BANDS[k]["x"]
        flo = plummer_fmax(mlo, xlo)
        fhi = plummer_fmax(mhi, xhi)
        fmax[k] = (flo, fhi)
        P(f"  {k:7s} log10 f_max {flo:.2f}..{fhi:.2f}  (kg m^-3 (m/s)^-3)")
    P(f"  Pal 4 vs WB: Delta log10 f_max = {fmax['Pal4'][0]-fmax['WB'][0]:+.2f} .. "
      f"{fmax['Pal4'][1]-fmax['WB'][1]:+.2f}  (WB is ABOVE Pal 4 if negative)")
    RES["fmax"] = {k: dict(logf=list(v)) for k, v in fmax.items()}
    RES["fmax_pal4_minus_wb"] = [fmax["Pal4"][0]-fmax["WB"][0], fmax["Pal4"][1]-fmax["WB"][1]]
    P("")

    # ---------- 6. the power-law cone ----------
    P("== 6. The power-law cone: y = a logM + b logr. Maximise the Pal4 margin.")
    corners = {}
    for k in ORDER:
        mlo, mhi = BANDS[k]["m"]
        xlo, xhi = BANDS[k]["x"]
        corners[k] = [(mlo, xlo), (mlo, xhi), (mhi, xlo), (mhi, xhi)]
    # variables a, b, m ; maximise m
    # y(corner) = a*logM + b*logr
    # screen Pal4 above boost X: a*dM + b*dx >= m ; dM = Mp4 - Mx, dx = xp4 - xx
    A, bvec = [], []
    pairs = [("WB", "Pal4"), ("dwarfs", "Pal4"), ("SPARC", "Pal4")]
    for boost, scr in pairs:
        for (mb, xb) in corners[boost]:
            for (ms, xs) in corners[scr]:
                # -(a*(ms-mb) + b*(xs-xb)) + m <= 0
                A.append([-(ms - mb), -(xs - xb), 1.0]); bvec.append(0.0)
    # SS above Pal4
    for (mb, xb) in corners["Pal4"]:
        for (ms, xs) in corners["SS"]:
            A.append([-(ms - mb), -(xs - xb), 1.0]); bvec.append(0.0)
    res = linprog([0, 0, -1], A_ub=np.array(A), b_ub=np.array(bvec),
                  bounds=[(-1, 1), (-1, 1), (None, None)], method="highs")
    P(f"  LP status {res.status}: max margin = {res.x[2]:.4f} dex at a={res.x[0]:.4f}, "
      f"b={res.x[1]:.4f} (a,b bounded to [-1,1]; >0 means a separating power law exists)")
    feas = {}
    for need in (0.0, 0.5, 1.0, 3.38, 4.83):
        A2 = []
        b2 = []
        # a*dM + b*dx >= need  ->  -(a*dM+b*dx) <= -need
        for boost, scr in pairs:
            for (mb, xb) in corners[boost]:
                for (ms, xs) in corners[scr]:
                    A2.append([-(ms - mb), -(xs - xb), 0.0]); b2.append(-need)
        for (mb, xb) in corners["Pal4"]:
            for (ms, xs) in corners["SS"]:
                A2.append([-(ms - mb), -(xs - xb), 0.0]); b2.append(-need)
        r2 = linprog([0, 0, 0], A_ub=np.array(A2), b_ub=np.array(b2),
                     bounds=[(-50, 50), (-50, 50), (None, None)], method="highs")
        feas[str(need)] = bool(r2.success)
        P(f"    feasibility at a {need:.2f} dex margin: {'FEASIBLE' if r2.success else 'INFEASIBLE'}")
    P(f"  required for n=1: {required_ratio(1.0):.3f} dex; for n=0.7: {required_ratio(0.7):.3f} dex")
    # also test the specific natural scalings
    tests = {
        "density M r^-3": (1.0, -3.0),
        "T = M r^-3": (1.0, -3.0),
        "f_max M^-1/2 r^-3/2": (-0.5, -1.5),
        "formation tide M r^-3": (1.0, -3.0),
        "relaxation time M^1/2 r^3/2": (0.5, 1.5),
    }
    spec = {}
    for name, (aa, bb) in tests.items():
        def y(k, corner):
            return aa * corner[0] + bb * corner[1]
        m = min(min(y("Pal4", c) for c in corners["Pal4"]) - max(y(X, c) for c in corners[X])
                for X in ("WB", "dwarfs", "SPARC"))
        mss = min(y("SS", c) for c in corners["SS"]) - max(y("Pal4", c) for c in corners["Pal4"])
        spec[name] = dict(a=aa, b=bb, margin_pal4=float(m), margin_ss=float(mss))
        P(f"  {name:30s} Pal4 margin {m:+.3f} dex, SS-Pal4 {mss:+.3f} dex")
    RES["power_law"] = dict(
        lp=dict(status=int(res.status), max_margin_dex=float(res.x[2]),
                a=float(res.x[0]), b=float(res.x[1])),
        specific=spec)
    P("")

    # ---------- 7. the formation tide ----------
    P("== 7. Formation tide T_form = 2 G M / r_form^3, r_form scanned (ASSUMED, not data)")
    form = {}
    for k in ("SS", "WB", "Pal4", "dwarfs", "SPARC"):
        mlo, mhi = BANDS[k]["m"]
        row = {}
        for rf_pc in (0.1, 0.2, 0.3, 0.5, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0):
            lr = np.log10(rf_pc * PC)
            tlo = np.log10(2 * G) + mlo - 3 * lr
            thi = np.log10(2 * G) + mhi - 3 * lr
            row[str(rf_pc)] = (tlo - lt, thi - lt)  # in T*
        form[k] = row
    for k in ("Pal4", "dwarfs", "SPARC", "WB", "SS"):
        P(f"  {k}: T_form/T* by r_form(pc)")
        for rf in ("0.1", "0.2", "0.3", "0.5", "1.0", "3.0", "10.0", "30.0", "100.0"):
            lo, hi = form[k][rf]
            P(f"      r_form {rf:>5s} pc: {10**lo:10.3e} .. {10**hi:10.3e}")
    # the r_form at which Pal 4 reaches the required key
    req = {}
    for n in (0.7, 1.0, 1.5, 2.0):
        need = 10 ** required_ratio(n)
        # T_h * (r_h/r_form)^3 = need T*  ->  r_form = r_h (T_h/(need T*))^(1/3)
        lo = 10 ** (logT("Pal4", "lo") - lt) / need
        hi = 10 ** (logT("Pal4", "hi") - lt) / need
        rlo = 23.0 * lo ** (1 / 3)
        rhi = 23.0 * hi ** (1 / 3)
        req[str(n)] = dict(need_Tstar=need, r_form_pc=(rlo, rhi))
        P(f"  Pal 4 reaches {need:8.1f} T* (n={n}) if r_form <= {rhi:.3f}..{rlo:.3f} pc "
          f"(present r_h 23 pc)")
    RES["formation_tide"] = dict(bands=form, required_r_form=req)
    P("")

    # ---------- 8. the collisional record ----------
    P("== 8. Collisional record: t_cross = sqrt(2/T), t_relax ~ (N/lnN) t_cross, N_rel = t_age/t_relax")
    tage = 12e9 * 365.25 * 86400.0
    coll = {}
    for k in ORDER:
        mlo, mhi = BANDS[k]["m"]
        tlo, thi = BANDS[k]["T"]
        Nlo, Nhi = 10 ** (mlo - np.log10(MSUN)), 10 ** (mhi - np.log10(MSUN))
        tclo = np.sqrt(2.0 / 10 ** thi)  # shortest crossing (high T)
        tchi = np.sqrt(2.0 / 10 ** tlo)
        # two-body relaxation needs N >> 1; N < 10 is a collisionless few-body system
        if Nhi < 10:
            nrel_lo = nrel_hi = 0.0
        else:
            Nl = max(Nlo, 10.0)
            nrel_lo = tage * np.log(Nhi) / (Nhi * tchi)
            nrel_hi = tage * np.log(Nl) / (Nl * tclo)
        coll[k] = dict(N=(10 ** (mlo - np.log10(MSUN)), 10 ** (mhi - np.log10(MSUN))),
                       t_cross_yr=(tclo / 3.156e7, tchi / 3.156e7),
                       N_rel=(nrel_lo, nrel_hi))
        P(f"  {k:7s} N {10**(mlo-np.log10(MSUN)):.1e}..{10**(mhi-np.log10(MSUN)):.1e}  "
          f"t_cross {tclo/3.156e7:.2e}..{tchi/3.156e7:.2e} yr  N_rel {nrel_lo:.2e}..{nrel_hi:.2e}")
    P("  (N_rel ~ sqrt(T) lnN/N: a monotone function of T at fixed N; the WB wins on t_cross)")
    P("  (N<10 set to 0: a two-body system has no two-body relaxation. That step is the key.)")
    P("  SS birth cluster (assumption, N=1e3, t_cross=1e5 yr, age 4.6 Gyr): N_rel = %.2f"
      % (4.6e9 * 365.25 * 86400.0 * np.log(1e3) / (1e3 * 1e5 * 3.156e7)))
    RES["collisional"] = coll
    P("")

    json.dump(RES, open("memkey_models.json", "w"), indent=1)
    open("memkey_models.out", "w").write("\n".join(OUT) + "\n")
    P("\nwrote memkey_models.json / memkey_models.out")


if __name__ == "__main__":
    main()
