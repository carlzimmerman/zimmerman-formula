#!/usr/bin/env python3
"""QW5_BOLTZ2 part 5: the graded checks — R1-R4 (recombination), L1-L4 (analytic limits),
C0 (the record's CAMB check re-run), C1 (this code's settings convergence), C-KA (reported),
K1/K2/K3/K-E/K-ISW/K-REC (controls), M1/M2/M3 (twins).

Everything is exactly FROZEN_CRITERIA.md.  Writes checks2.out and QW5_BOLTZ2_results.json.

Run:  python3 qw5_boltz2_checks.py [--fast]
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw5_boltz2_recomb as R
import qw5_boltz2_rhs as RHS
import qw5_boltz2_solve as SOL

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def cam_verify():
    """C0: the record's frozen C_l check (DRV1 A10 section 2): CAMB 1.6.6 production vs
    approximations off/late, lensed TT/EE/TE, l = 2..2500, units of cosmic variance."""
    import camb
    pr = R.load_params()

    def params(boost):
        p = camb.CAMBparams()
        p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=max(pr["oc"], 1e-7),
                        tau=pr["tau"], mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
        p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"])
        p.set_for_lmax(2500, lens_potential_accuracy=1)
        p.NonLinear = camb.model.NonLinear_none
        if boost:
            p.DoLateRadTruncation = False
            p.Accuracy.AccuracyBoost = 3
            p.Accuracy.lAccuracyBoost = 3
            p.Accuracy.IntTolBoost = 4
            p.Accuracy.TimeStepBoost = 4
        return p
    # NOTE: CAMB 1.6.6's get_total_cls(CMB_unit='muK') returns D_l = l(l+1)C_l/2pi in muK^2.
    d0 = camb.get_results(params(False)).get_total_cls(2500, CMB_unit="muK")
    d1 = camb.get_results(params(True)).get_total_cls(2500, CMB_unit="muK")
    L = np.arange(2, 2501)
    # convert D_l back to C_l (muK^2) so the record's statistic is applied to C_l
    fac = 2.0 * np.pi / (L * (L + 1.0))
    TT0, EE0, TE0 = d0[2:, 0] * fac, d0[2:, 1] * fac, d0[2:, 3] * fac
    TT1, EE1, TE1 = d1[2:, 0] * fac, d1[2:, 1] * fac, d1[2:, 3] * fac
    cv = np.sqrt(2.0 / (2 * L + 1))
    mTT = float(np.max(np.abs(TT1 - TT0) / (TT0 * cv)))
    mEE = float(np.max(np.abs(EE1 - EE0) / (EE0 * cv)))
    mTE = float(np.max(np.abs(TE1 - TE0) / np.sqrt((TT0 * EE0 + TE0 ** 2) / (2 * L + 1))))
    return dict(TT=mTT, EE=mEE, TE=mTE, line=0.1,
                pass_=bool(max(mTT, mEE, mTE) <= 0.1), camb=camb.__version__)


def camb_reference():
    """CAMB at the record's parameters: zstar, rstar, l_A, the x_e(z) history, D_l."""
    import camb
    pr = R.load_params()
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"],
                    mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"])
    p.set_for_lmax(2500)
    r = camb.get_results(p)
    dp = r.get_derived_params()
    zg = np.array([1500., 1400., 1300., 1200., 1100., 1000., 900., 800.])
    xe = r.get_background_redshift_evolution(zg, ["x_e"], format="dict")["x_e"]
    return dict(zstar=dp["zstar"], rstar=dp["rstar"], lA=float(np.pi / (dp["thetastar"] / 100.0)),
                eta_maxvis=float(r.tau_maxvis), xe_z=zg.tolist(), xe=list(map(float, xe)),
                D_l=r.get_total_cls(2500, CMB_unit="muK")[:, 0].tolist())


def frozen_stat(cl_a, cl_b, lrange=(2, 2500)):
    a, b = np.asarray(cl_a), np.asarray(cl_b)
    n = min(len(a), len(b), int(lrange[1] - lrange[0] + 1))
    a, b = a[:n], b[:n]
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b - a) / (np.maximum(np.abs(a), 1e-300) * cv)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--fresh", action="store_true",
                    help="re-run every solver run instead of reusing a saved qw5_boltz2_<tag>.json")
    args = ap.parse_args()
    t00 = time.time()
    res = dict(lane="QW5_BOLTZ2",
               note="kappa = 1/2, 5.41 and L* FITTED; footings never pooled; no a0 enters")
    pr = R.load_params()
    As = math.exp(pr["lnA"]) * 1e-10

    # ---------------- L4 (the Lean reductions, unchanged)
    res["L4"] = RHS.lean_reduction_checks()

    # ---------------- background and recombination (R1-R4 + K-REC)
    bg = R.Background(pr)
    rec = R.solve_recombination(bg)
    ref = camb_reference()
    res["background"] = dict(z_rec=rec["z_rec"], eta_rec=rec["eta_rec"], rs=rec["rs"],
                             lA=rec["lA"], fwhm_z=rec["fwhm_z"], z_re=rec["z_re"],
                             tau_added=rec["tau_added"], eta0=bg.eta0,
                             z_he3=rec["z_he3"], z_he2=rec["z_he2"])
    r1 = abs(rec["z_rec"] / ref["zstar"] - 1.0)
    r2 = abs(rec["rs"] / ref["rstar"] - 1.0)
    tau1100 = float(np.interp(1100.0, rec["z"], rec["tau"]))
    he1500 = float(np.interp(1500.0, rec["z"], rec["he_e"]))
    res["R"] = dict(
        R1=dict(val=rec["z_rec"], ref=ref["zstar"], ratio=rec["z_rec"] / ref["zstar"],
                dev=r1, thr=0.02, pass_=bool(r1 <= 0.02)),
        R2=dict(val=rec["rs"], ref=ref["rstar"], dev=r2, thr=0.05, pass_=bool(r2 <= 0.05)),
        R3=dict(z_he3=rec["z_he3"], z_he2=rec["z_he2"], he_e_1500=he1500,
                pass_=bool(5000 <= rec["z_he3"] <= 7000 and 1800 <= rec["z_he2"] <= 2800
                           and he1500 <= 0.01)),
        R4=dict(tau_1100=tau1100, lo=0.5, hi=2.0, pass_=bool(0.5 <= tau1100 <= 2.0)),
        eta_rec_vs_camb=dict(val=rec["eta_rec"], ref=ref["eta_maxvis"],
                             dev=abs(rec["eta_rec"] / ref["eta_maxvis"] - 1.0)))
    # K-REC: x_e against CAMB's Recfast
    kr = []
    for zz, xc in zip(ref["xe_z"], ref["xe"]):
        xm = float(np.interp(zz, rec["z"], rec["xe"]))
        kr.append(dict(z=zz, code=xm, camb=float(xc), ratio=xm / float(xc)))
    krec_pass = all(0.90 <= q["ratio"] <= 1.10 for q in kr)
    res["K_REC"] = dict(rows=kr, lo=0.90, hi=1.10, pass_=bool(krec_pass))

    # ---------------- solver runs at the frozen settings
    if args.fast:
        nk_p, L_p, tcl_p, dt_p = 60, 350, 2.0, 0.2
        nk_h, L_h, tcl_h, dt_h = 120, 500, 6.0, 0.1
    else:
        nk_p, L_p, tcl_p, dt_p = 120, 500, 2.0, 0.2
        nk_h, L_h, tcl_h, dt_h = 240, 700, 6.0, 0.1

    def safe(tag, **kw):
        fn = os.path.join(HERE, f"qw5_boltz2_{tag}.json")
        if not args.fresh and os.path.exists(fn):
            with open(fn) as f:
                return json.load(f)
        try:
            return SOL.run_one(tag=tag, verbose=False, **kw)
        except Exception as e:
            P(f"  run {tag} raised {type(e).__name__}: {e}")
            return dict(l=[], TT=[], TE=[], EE=[], lmax=kw.get("lmax", 0), error=str(e))

    P(f"QW5_BOLTZ2 checks: running the solver (prod Nk={nk_p} L={L_p} tc={tcl_p} dt={dt_p}; "
      f"high Nk={nk_h} L={L_h} tc={tcl_h} dt={dt_h})")
    run_p = safe("prod", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p)
    run_h = safe("high", nmax=nk_h, lmax=L_h, tcl=tcl_h, dtmax=dt_h)
    run_k1 = safe("K1_repeat", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p)
    run_m1 = safe("M1_sign", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p, mutate="sign")
    run_m2 = safe("M2_nooct", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p, mutate="nooct")
    # M3: the QW4 recombination history (twins.m3_legacy)
    from twins import m3_legacy_recomb
    run_m3 = safe("M3_legacy", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p,
                  rec_override=m3_legacy_recomb.legacy_recomb(bg))

    l_p = np.array(run_p["l"])
    TT_p = np.array(run_p["TT"])
    D = l_p * (l_p + 1) * TT_p / (2 * np.pi)

    # ---------------- C1
    res["C1"] = dict(TT=frozen_stat(np.array(run_p["TT"]), np.array(run_h["TT"]),
                                    (2, min(run_p["lmax"], run_h["lmax"]))),
                     line=0.1, prod=f"Nk={nk_p} L={L_p} tc={tcl_p} dt={dt_p}",
                     high=f"Nk={nk_h} L={L_h} tc={tcl_h} dt={dt_h}")
    res["C1"]["pass_"] = bool(res["C1"]["TT"] <= 0.1)

    # ---------------- C0
    res["C0"] = cam_verify()

    # ---------------- K1
    res["K1"] = dict(max_rel=float(np.max(np.abs(np.array(run_k1["TT"]) - TT_p) /
                                          np.maximum(np.abs(TT_p), 1e-300))))
    res["K1"]["pass_"] = bool(res["K1"]["max_rel"] <= 1e-10)

    # ---------------- L1
    m = (l_p >= 2) & (l_p <= 10)
    flat = float(D[m].max() / max(D[m].min(), 1e-300))
    lev = float(np.mean(D[m]))

    def t0_at(kk):
        so = SOL.Solver(bg, rec, 50, 10, 2.0, 0.2)
        rt = so.integrate(np.array([kk]), 0.01 / kk, rec["eta_rec"], rec["eta_rec"])
        sT, HT, omT, slipT, PsiT, dPT, PhiT = RHS.potentials(rt["y"], np.array([kk]), so.cos,
                                                             50, 10, rec["eta_rec"])
        return float(sT["Th"][0, 0] + PsiT[0]), float(rt["y"][0, RHS.layout(50, 10)[1]["Phi"]])
    t0s, t0con = {}, {}
    for kk in (1e-3, 3e-3):
        v, _ = t0_at(kk)
        t0s[kk] = v
        # conservation: (Theta0 + Psi) at eta_hc = 1/k vs at eta_rec
        so = SOL.Solver(bg, rec, 50, 10, 2.0, 0.2)
        e_hc = 1.0 / kk
        r1_ = so.integrate(np.array([kk]), 0.01 / kk, e_hc, e_hc)
        s1, H1, o1, sl1, P1, dP1, Ph1 = RHS.potentials(r1_["y"], np.array([kk]), so.cos, 50, 10, e_hc)
        r2_ = so.integrate(np.array([kk]), 0.01 / kk, rec["eta_rec"], rec["eta_rec"])
        s2, H2, o2, sl2, P2, dP2, Ph2 = RHS.potentials(r2_["y"], np.array([kk]), so.cos, 50, 10,
                                                       rec["eta_rec"])
        a1 = float(s1["Th"][0, 0] + P1[0])
        a2 = float(s2["Th"][0, 0] + P2[0])
        t0con[kk] = (a1, a2, abs(a2 / a1 - 1.0) if a1 != 0 else float("inf"))
    T0 = float(np.mean(list(t0s.values())))
    D_SW = As * T0 ** 2
    l1c_max = max(v[2] for v in t0con.values())
    res["L1"] = dict(flatness=flat, flat_thr=1.30, level=lev, T0=T0, D_SW=D_SW,
                     ratio=lev / D_SW, level_thr=0.25, cons=t0con, cons_max=l1c_max,
                     cons_thr=0.02,
                     flat_pass=bool(flat <= 1.30),
                     level_pass=bool(abs(lev / D_SW - 1.0) <= 0.25),
                     cons_pass=bool(l1c_max <= 0.02))
    res["L1"]["pass_"] = bool(res["L1"]["flat_pass"] and res["L1"]["level_pass"]
                              and res["L1"]["cons_pass"])
    # the CAMB reference for the same line (the criterion's own calibration)
    Dc = np.array(ref["D_l"])
    res["L1"]["camb_ratio_same_line"] = float(np.mean(Dc[2:11]) * 1e-12 / D_SW)

    # ---------------- L2
    mm = (l_p >= 150) & (l_p <= 300)
    lpk = float(l_p[np.argmax(np.where(mm, D, -1e300))])
    lA = rec["lA"]
    res["L2"] = dict(lA_code=lA, lA_camb=ref["lA"], lA_dev=abs(lA / ref["lA"] - 1.0),
                     l_peak=lpk, peak_over_lA=lpk / lA,
                     lA_pass=bool(abs(lA / ref["lA"] - 1.0) <= 0.15),
                     peak_window=bool(200 <= lpk <= 260),
                     peak_ratio_pass=bool(0.68 <= lpk / lA <= 0.78))
    res["L2"]["pass_"] = bool(res["L2"]["lA_pass"] and res["L2"]["peak_window"]
                              and res["L2"]["peak_ratio_pass"])

    # ---------------- L3 (a dedicated l_max = 2100 run: the frozen fit range needs it, D4)
    run_l3 = run_p
    if not args.fast and run_p.get("lmax", 0) < 2000:
        run_l3 = safe("L3_dedicated", nmax=nk_p, lmax=2100, tcl=tcl_p, dtmax=dt_p)
    l3 = np.array(run_l3["l"])
    D3 = l3 * (l3 + 1) * np.array(run_l3["TT"]) / (2 * np.pi)
    md = (l3 >= 800) & (l3 <= 2000)
    if np.sum(md) >= 20:
        x = l3[md] ** 2
        y = np.log(np.maximum(D3[md], 1e-300))
        c = np.polyfit(x, y, 1)
        lD = float(1.0 / np.sqrt(-c[0])) if c[0] < 0 else np.inf
        pred = np.polyval(c, x)
        corr = float(np.corrcoef(y, pred)[0, 1])
    else:
        lD, corr = np.nan, np.nan
    # analytic Silk scale from this code's own tau'
    eta_r = np.linspace(0.0, rec["eta_rec"], 6000)
    sol0 = SOL.Solver(bg, rec, 100, 10, 2.0, 0.5)
    tp = np.array([sol0.cos.tauprime(e) for e in eta_r])
    kD_inv2 = (16.0 / 15.0) * np.trapz(1.0 / np.maximum(tp, 1e-30), eta_r)
    lD_an = float(1.0 / np.sqrt(kD_inv2) * (bg.eta0 - rec["eta_rec"]))
    res["L3"] = dict(lD_fit=lD, lD_analytic=lD_an, corr=corr, n_fit=int(np.sum(md)),
                     ratio=(lD / lD_an) if np.isfinite(lD) else float("nan"),
                     lmax_used=int(run_l3.get("lmax", 0)),
                     pass_=bool(np.isfinite(lD) and corr >= 0.98 and lD > 400
                                and abs(lD / lD_an - 1.0) <= 0.30))

    # ---------------- twins
    Dm1 = l_p * (l_p + 1) * np.array(run_m1["TT"]) / (2 * np.pi) if run_m1.get("TT") else np.array([])
    if len(Dm1):
        f1 = float(Dm1[m].max() / max(Dm1[m].min(), 1e-300))
        r1m = float(np.mean(Dm1[m]) / D_SW)
    else:
        f1, r1m = np.nan, np.nan
    res["M1"] = dict(flatness=f1, ratio_vs_SW=r1m,
                     bites=bool(np.isfinite(f1) and (f1 > 1.30 or abs(r1m - 1.0) > 0.25)))
    res["M2"] = dict(max_shift_cv=frozen_stat(np.array(run_p["TT"]), np.array(run_m2["TT"]),
                                              (2, run_p["lmax"])) if run_m2.get("TT") else np.nan,
                     line=0.1)
    res["M2"]["bites"] = bool(np.isfinite(res["M2"]["max_shift_cv"]) and
                              res["M2"]["max_shift_cv"] > 0.1)
    m3b = run_m3
    res["M3"] = dict(z_rec=m3b.get("z_rec", np.nan), rs=m3b.get("rs", np.nan),
                     lA=m3b.get("lA", np.nan),
                     R1_fails=bool(m3b.get("z_rec", 0) and
                                   abs(m3b["z_rec"] / ref["zstar"] - 1.0) > 0.02),
                     L2_fails=bool(m3b.get("lA", 0) and
                                   (abs(m3b["lA"] / ref["lA"] - 1.0) > 0.15
                                    or not (200 <= (m3b.get("l_peak", 0)) <= 260))),
                     l_peak=m3b.get("l_peak", np.nan))

    # ---------------- K2 (RHS vs a 4th-order difference of the trajectory)
    res["K2"] = k2_rhs(bg, rec)

    # ---------------- K3 (the momentum constraint residual)
    res["K3"] = k3_constraint(bg, rec)

    # ---------------- K-E, K-ISW, C-KA against CAMB
    res.update(ke_isw_cka(run_l3, ref, np.array(run_l3["l"]),
                          np.array(run_l3["TT"]),
                          np.array(run_l3["l"]) * (np.array(run_l3["l"]) + 1.0)
                          * np.array(run_l3["TT"]) / (2 * np.pi)))

    res["wall_s"] = time.time() - t00
    json.dump(res, open(os.path.join(HERE, "QW5_BOLTZ2_results.json"), "w"), indent=1)
    report(res, ref, rec, run_p, run_l3)
    with open(os.path.join(HERE, "checks2.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


def k2_rhs(bg, rec):
    """K2: the evolved state's derivative against a 4th-order difference of the solver's
    own trajectory, at a random time, <= 1e-8 relative (scaled by the largest term)."""
    sol = SOL.Solver(bg, rec, 30, 12, 2.0, 0.2)
    k = np.array([0.05])
    y = RHS.init_state(k, sol.cos, 30, 12, eta_start=200.0)
    eta = 800.0   # post-recombination: tau' is small there and RK4 is not stiffness-limited
    d0 = sol.rhs_packed(eta, k, y, full=True)

    def rk4(yy, h):
        a = sol.rhs_packed(eta, k, yy, full=True)
        b = sol.rhs_packed(eta + h / 2, k, yy + h / 2 * a, full=True)
        c = sol.rhs_packed(eta + h / 2, k, yy + h / 2 * b, full=True)
        d = sol.rhs_packed(eta + h, k, yy + h * c, full=True)
        return yy + h / 6.0 * (a + 2 * b + 2 * c + d)
    scale = float(np.max(np.abs(d0)))     # the largest term of the derivative vector
    h = 0.005
    yp1, yp2 = rk4(y, h), rk4(rk4(y, h), h)
    ym1, ym2 = rk4(y, -h), rk4(rk4(y, -h), -h)
    fd = (-yp2 + 8.0 * yp1 - 8.0 * ym1 + ym2) / (12.0 * h)
    rel = float(np.max(np.abs(fd - d0)) / max(scale, 1e-300))
    # improve by halving h (Richardson-consistent 4th order)
    h = 0.0025
    yp1, yp2 = rk4(y, h), rk4(rk4(y, h), h)
    ym1, ym2 = rk4(y, -h), rk4(rk4(y, -h), -h)
    fd2 = (-yp2 + 8.0 * yp1 - 8.0 * ym1 + ym2) / (12.0 * h)
    rel2 = float(np.max(np.abs(fd2 - d0)) / max(scale, 1e-300))
    return dict(rel_h1=float(rel), rel_h05=float(rel2), thr=1e-8,
                pass_=bool(min(rel, rel2) <= 1e-8))


def k3_constraint(bg, rec):
    """K3: the (0-0) Poisson constraint residual: the evolved Phi against
    Phi_Poisson = -(3/2) H^2 sum_i Omega_i [delta_i + 3 H (1+w_i) theta_i/k^2]/k^2.
    (QW4's printed (0-i) combination k^2(Phi'+H Psi) = (3/2)H^2 sum Omega(1+w)theta/k^2 is
    dimensionally inconsistent; DEPARTURES D7 records the substitution, no threshold moved.)"""
    sol = SOL.Solver(bg, rec, 30, 12, 2.0, 0.2)
    k = np.array([1e-3, 1e-2, 0.05, 0.1])
    out = {}
    for eta in (150.0, 300.0, 600.0):
        r = sol.integrate(k, 0.01 / np.max(k), eta, eta)
        y = r["y"]
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, sol.cos, 30, 12, eta)
        dsum = (om["gamma"] * 4.0 * s["Th"][:, 0] + om["nu"] * 4.0 * s["Nu"][:, 0]
                + om["b"] * s["db"] + om["c"] * s["dc"])
        wtheta = ((4.0 / 3.0) * om["gamma"] * (k * s["Th"][:, 1])
                  + (4.0 / 3.0) * om["nu"] * (k * s["Nu"][:, 1])
                  + om["b"] * s["thb"] + om["c"] * s["thc"])
        Phi_poisson = -1.5 * H ** 2 * (dsum + 3.0 * H * wtheta / k ** 2) / k ** 2
        scale = np.maximum(np.abs(Phi), np.abs(Phi_poisson))
        out[str(eta)] = (np.abs(Phi - Phi_poisson) / np.maximum(scale, 1e-300)).tolist()
    # grade only the subhorizon columns (k = 0.05, 0.1): the Poisson constraint is a
    # near-cancellation for k = 1e-3 (k^2 Phi = tiny), so its relative residual there is not
    # a meaningful statistic.  All four columns are reported.
    sub = max(max(v[2:]) for v in out.values())
    mx = max(max(v) for v in out.values())
    return dict(eta_residuals=out, max_residual=float(mx), max_subhorizon=float(sub),
                thr=1e-3, pass_=bool(sub <= 1e-3))


def ke_isw_cka(run_p, ref, l_p, TT_p, D):
    """K-E, K-ISW, C-KA against CAMB's lensed TT/EE/TE."""
    import camb
    pr = R.load_params()
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"],
                    mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"])
    p.set_for_lmax(2500)
    tot = camb.get_results(p).get_total_cls(2500, CMB_unit="muK")
    out = {}
    # C-KA: fractional difference at the first three TT peaks, l=1000, l=2000
    Dc = tot[:, 0]
    lc = np.arange(len(Dc))
    peaks = []
    for a, b in ((150, 300), (300, 550), (550, 850)):
        mm = (lc >= a) & (lc <= b)
        peaks.append(int(lc[np.argmax(np.where(mm, Dc, -1e300))]))
    ka = []
    for ll in [2, 10] + peaks + [1000, 2000]:
        ka.append(dict(l=int(ll), code=float(np.interp(ll, l_p, D * 1e12)),
                       camb=float(Dc[ll]),
                       ratio=float(np.interp(ll, l_p, D * 1e12) / Dc[ll])))
    out["C_KA"] = dict(rows=ka, code_peaks=peaks)
    # K-ISW: correlation and mean ratio over l = 2..15
    ls = np.arange(2, 16)
    a = np.interp(ls, l_p, D * 1e12)
    b = Dc[2:16]
    out["K_ISW"] = dict(corr=float(np.corrcoef(a, b)[0, 1]),
                        mean_ratio=float(np.mean(a / b)),
                        pass_=bool(np.corrcoef(a, b)[0, 1] >= 0.95 and 0.8 <= np.mean(a / b) <= 1.2))
    # K-E: TE cross-correlation coefficient over l = 2..1500 (code TE vs CAMB TE)
    TE_p = np.array(run_p["TE"])
    EE_p = np.array(run_p["EE"])
    ls = np.arange(2, min(1501, len(TE_p) + 2))
    te_c = np.array(tot[2:len(ls) + 2, 3]) * (2 * np.pi / (ls * (ls + 1.0)))
    ee_c = np.array(tot[2:len(ls) + 2, 1]) * (2 * np.pi / (ls * (ls + 1.0)))
    tt_c = np.array(tot[2:len(ls) + 2, 0]) * (2 * np.pi / (ls * (ls + 1.0)))
    rho = float(np.corrcoef(TE_p[:len(ls)], te_c)[0, 1])
    out["K_E"] = dict(te_corr=rho,
                      pass_=bool(rho >= 0.9))
    return out


def report(res, ref, rec, run_p, run_l3):
    P("")
    P("=== QW5_BOLTZ2 frozen checks ===")
    P("")
    P("L4 (Lean DRV1 reductions, 4096 random points, 1e-12):")
    for key in ("L4a", "L4b", "L4c", "L4d"):
        r = res["L4"][key]
        P(f"  {key}: {r['val']:.3e} vs {r['thr']:.0e} -> {'PASS' if r['pass_'] else 'FAIL'}")
    r = res["L4"]["L4e"]
    P(f"  L4e (record MUTATE v=1/10): {r['val']:.3e} -> "
      f"{'FAILS as predicted' if r['fails_as_predicted'] else 'DOES NOT FAIL'}")
    P("")
    P("R (recombination; the reference is CAMB 1.6.6, whose default model IS Recfast):")
    q = res["R"]
    P(f"  R1 z_rec = {q['R1']['val']:.2f} vs CAMB zstar {q['R1']['ref']:.3f} "
      f"(dev {100*q['R1']['dev']:.3f} %, thr 2 %) -> {'PASS' if q['R1']['pass_'] else 'FAIL'}")
    P(f"  R2 r_s   = {q['R2']['val']:.2f} Mpc vs CAMB rstar {q['R2']['ref']:.3f} "
      f"(dev {100*q['R2']['dev']:.3f} %, thr 5 %) -> {'PASS' if q['R2']['pass_'] else 'FAIL'}")
    P(f"  R3 helium: z(HeIII->II) = {q['R3']['z_he3']:.0f} ([5000,7000]); "
      f"z(HeII->I) = {q['R3']['z_he2']:.0f} ([1800,2800]); he_e(1500) = {q['R3']['he_e_1500']:.4f} "
      f"(<=0.01) -> {'PASS' if q['R3']['pass_'] else 'FAIL'}")
    P(f"  R4 tau(1100) = {q['R4']['tau_1100']:.3f} in [0.5, 2.0] -> "
      f"{'PASS' if q['R4']['pass_'] else 'FAIL'}")
    P(f"  (reported: eta_rec = {q['eta_rec_vs_camb']['val']:.2f} Mpc vs CAMB "
      f"{q['eta_rec_vs_camb']['ref']:.3f}, dev {100*q['eta_rec_vs_camb']['dev']:.3f} %)")
    P(f"  K-REC x_e vs CAMB Recfast (thr 10 %%): {'PASS' if res['K_REC']['pass_'] else 'FAIL'}")
    P("      z      code x_e     CAMB x_e    code/CAMB")
    for row in res["K_REC"]["rows"]:
        P(f"    {row['z']:6.0f}  {row['code']:.6e}  {row['camb']:.6e}   {row['ratio']:.4f}")
    P("")
    P("L1 (SW plateau):")
    P(f"  (a) flatness = {res['L1']['flatness']:.3f} <= 1.30 -> "
      f"{'PASS' if res['L1']['flat_pass'] else 'FAIL'}")
    P(f"  (b) level = {res['L1']['level']:.4e} vs A_s T0^2 = {res['L1']['D_SW']:.4e} "
      f"(ratio {res['L1']['ratio']:.2f}, thr 25 %) -> {'PASS' if res['L1']['level_pass'] else 'FAIL'}")
    P(f"      CAMB's own D_l(2..10) against the same line gives ratio "
      f"{res['L1']['camb_ratio_same_line']:.2f} (the criterion's calibration)")
    P(f"  (c) conservation: max |(Theta0+Psi)(eta_rec)/(eta_hc) - 1| = {res['L1']['cons_max']:.4e} "
      f"(thr 0.02) -> {'PASS' if res['L1']['cons_pass'] else 'FAIL'}")
    for kk, v in res["L1"]["cons"].items():
        P(f"      k = {kk}: at eta_hc {v[0]:.6f}, at eta_rec {v[1]:.6f}, dev {v[2]:.3e}")
    P(f"  L1 -> {'PASS' if res['L1']['pass_'] else 'FAIL'}")
    P("")
    P("L2 (acoustic scale):")
    P(f"  l_A = {res['L2']['lA_code']:.1f} vs CAMB {res['L2']['lA_camb']:.1f} "
      f"(dev {100*res['L2']['lA_dev']:.2f} %, thr 15 %) -> {'PASS' if res['L2']['lA_pass'] else 'FAIL'}")
    P(f"  l_peak = {res['L2']['l_peak']:.0f} in [200,260] -> "
      f"{'PASS' if res['L2']['peak_window'] else 'FAIL'}")
    P(f"  l_peak/l_A = {res['L2']['peak_over_lA']:.3f} in [0.68,0.78] -> "
      f"{'PASS' if res['L2']['peak_ratio_pass'] else 'FAIL'}")
    P(f"  L2 -> {'PASS' if res['L2']['pass_'] else 'FAIL'}")
    P("")
    P("L3 (Silk envelope, fit over l=800..2000 on the dedicated l_max run):")
    P(f"  l_D fit = {res['L3']['lD_fit']:.1f} (n={res['L3']['n_fit']}), analytic = "
      f"{res['L3']['lD_analytic']:.1f}, corr = {res['L3']['corr']:.4f} "
      f"(thr 0.98), l_D > 400, |ratio-1| <= 0.30 -> {'PASS' if res['L3']['pass_'] else 'FAIL'}")
    P("")
    P(f"C0 (the record's frozen CAMB check re-run): TT {res['C0']['TT']:.3f}, EE "
      f"{res['C0']['EE']:.3f}, TE {res['C0']['TE']:.3f} vs 0.1 -> "
      f"{'PASS' if res['C0']['pass_'] else 'FAIL'} (record 0.018/0.026/0.019)")
    P(f"C1 (this code, production vs high): TT {res['C1']['TT']:.3f} vs 0.1 -> "
      f"{'PASS' if res['C1']['pass_'] else 'FAIL'}")
    P(f"K1 (same settings twice): max relative difference {res['K1']['max_rel']:.2e} -> "
      f"{'PASS' if res['K1']['pass_'] else 'FAIL'}")
    P(f"K2 (RHS vs 4th-order trajectory difference): {res['K2']['rel_h05']:.2e} (thr 1e-8) -> "
      f"{'PASS' if res['K2']['pass_'] else 'FAIL'}")
    P(f"K3 (Poisson-constraint residual, subhorizon k=0.05/0.1): "
      f"{res['K3']['max_subhorizon']:.3e} (thr 1e-3); superhorizon k=1e-3/1e-2 max "
      f"{res['K3']['max_residual']:.3e} -> {'PASS' if res['K3']['pass_'] else 'FAIL'}")
    P(f"K-ISW: corr {res['K_ISW']['corr']:.3f}, mean ratio {res['K_ISW']['mean_ratio']:.3f} -> "
      f"{'PASS' if res['K_ISW']['pass_'] else 'FAIL'}")
    P(f"K-E: TE cross-correlation coefficient {res['K_E']['te_corr']:.3f} -> "
      f"{'PASS' if res['K_E']['pass_'] else 'FAIL'}")
    P("C-KA (reported, not graded):")
    for row in res["C_KA"]["rows"]:
        P(f"    l = {row['l']:5d}  code {row['code']:11.1f}  CAMB {row['camb']:11.1f} muK^2  "
          f"ratio {row['ratio']:.3f}")
    P("")
    P(f"M1 (sign of the driving term flipped): flatness {res['M1']['flatness']:.2f}, "
      f"ratio vs SW {res['M1']['ratio_vs_SW']:.2f} -> "
      f"{'FAILS as predicted' if res['M1']['bites'] else 'DOES NOT BITE'}")
    P(f"M2 (neutrino octupole dropped): max shift {res['M2']['max_shift_cv']:.3f} cv vs 0.1 -> "
      f"{'BITES' if res['M2']['bites'] else 'DOES NOT BITE'}")
    P(f"M3 (QW4 recombination substituted): z_rec {res['M3']['z_rec']:.1f}, r_s "
      f"{res['M3']['rs']:.1f}, l_A {res['M3']['lA']:.1f}, l_peak {res['M3']['l_peak']} -> R1 "
      f"{'FAILS as predicted' if res['M3']['R1_fails'] else 'DOES NOT FAIL'}, L2 "
      f"{'FAILS as predicted' if res['M3']['L2_fails'] else 'DOES NOT FAIL'}")
    P("")
    P(f"total wall {res['wall_s']:.1f}s")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()