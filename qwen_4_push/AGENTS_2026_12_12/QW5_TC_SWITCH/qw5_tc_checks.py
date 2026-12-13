#!/usr/bin/env python3
"""QW5_TC_SWITCH part 2: the frozen check battery, inherited verbatim from QW5_BOLTZ2
(FROZEN_CRITERIA.md sections 2-5) plus this lane's T3 (superhorizon) and T4 (low-l).

R1-R4, L1-L4, C0, C1, K-REC, K1, K2, K3, K-E, K-ISW, C-KA, M1, M2, M3, T3, T4.
Writes checks.out and QW5_TC_SWITCH_results.json.

Run:  python3 qw5_tc_checks.py [--fresh]
kappa = 1/2 FITTED; no a0 enters; footings never pooled; adopts nothing.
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
import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_solve_core as S
import qw5_tc_scheme as T

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def cam_verify():
    """C0: the record's frozen CAMB check (DRV1 A10 section 2)."""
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
    d0 = camb.get_results(params(False)).get_total_cls(2500, CMB_unit="muK")
    d1 = camb.get_results(params(True)).get_total_cls(2500, CMB_unit="muK")
    L = np.arange(2, 2501)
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


def frozen_stat(cl_a, cl_b):
    a, b = np.asarray(cl_a), np.asarray(cl_b)
    n = min(len(a), len(b))
    a, b = a[:n], b[:n]
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b - a) / (np.maximum(np.abs(a), 1e-300) * cv)))


def k2_rhs(bg, rec):
    sol = T.SolverTC(bg, rec, 30, 12, 2.0, 0.2, store="auto")
    k = np.array([0.05])
    y = RHS.init_state(k, sol.cos, 30, 12, eta_start=200.0)
    eta = 800.0
    d0 = sol.rhs_packed(eta, k, y, full=True)

    def rk4(yy, h):
        a = sol.rhs_packed(eta, k, yy, full=True)
        b = sol.rhs_packed(eta + h / 2, k, yy + h / 2 * a, full=True)
        c = sol.rhs_packed(eta + h / 2, k, yy + h / 2 * b, full=True)
        d = sol.rhs_packed(eta + h, k, yy + h * c, full=True)
        return yy + h / 6.0 * (a + 2 * b + 2 * c + d)
    scale = float(np.max(np.abs(d0)))
    o = {}
    for h in (0.005, 0.0025):
        yp1, yp2 = rk4(y, h), rk4(rk4(y, h), h)
        ym1, ym2 = rk4(y, -h), rk4(rk4(y, -h), -h)
        fd = (-yp2 + 8.0 * yp1 - 8.0 * ym1 + ym2) / (12.0 * h)
        o[f"rel_h{h}"] = float(np.max(np.abs(fd - d0)) / max(scale, 1e-300))
    o["thr"] = 1e-8
    o["pass_"] = bool(min(o["rel_h0.005"], o["rel_h0.0025"]) <= 1e-8)
    return o


def k3_constraint(bg, rec):
    sol = T.SolverTC(bg, rec, 30, 12, 2.0, 0.2, store="auto")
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
    sub = max(max(v[2:]) for v in out.values())
    mx = max(max(v) for v in out.values())
    return dict(eta_residuals=out, max_residual=float(mx), max_subhorizon=float(sub),
                thr=1e-3, pass_=bool(sub <= 1e-3))


def ke_isw_cka(run_p, l_p, TT_p, D):
    import camb
    pr = R.load_params()
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"],
                    mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"])
    p.set_for_lmax(2500)
    tot = camb.get_results(p).get_total_cls(2500, CMB_unit="muK")
    out = {}
    Dc = tot[:, 0]
    lc = np.arange(len(Dc))
    peaks = []
    for a, b in ((150, 300), (300, 550), (550, 850)):
        mm = (lc >= a) & (lc <= b)
        peaks.append(int(lc[np.argmax(np.where(mm, Dc, -1e300))]))
    ka = []
    for ll in [2, 10] + peaks + [1000, 2000]:
        ka.append(dict(l=int(ll), code=float(np.interp(ll, l_p, D * 1e12)), camb=float(Dc[ll]),
                       ratio=float(np.interp(ll, l_p, D * 1e12) / Dc[ll])))
    out["C_KA"] = dict(rows=ka, code_peaks=peaks)
    ls = np.arange(2, 16)
    a = np.interp(ls, l_p, D * 1e12)
    b = Dc[2:16]
    out["K_ISW"] = dict(corr=float(np.corrcoef(a, b)[0, 1]),
                        mean_ratio=float(np.mean(a / b)),
                        pass_=bool(np.corrcoef(a, b)[0, 1] >= 0.95 and 0.8 <= np.mean(a / b) <= 1.2))
    TP = np.array(run_p["TE"])
    ls = np.arange(2, min(1501, len(TP) + 2))
    te_c = np.array(tot[2:len(ls) + 2, 3]) * (2 * np.pi / (ls * (ls + 1.0)))
    rho = float(np.corrcoef(TP[:len(ls)], te_c)[0, 1])
    out["K_E"] = dict(te_corr=rho, pass_=bool(rho >= 0.9))
    out["T4"] = dict(D2_ratio=float(np.interp(2, l_p, D * 1e12) / Dc[2]),
                     D10_ratio=float(np.interp(10, l_p, D * 1e12) / Dc[10]),
                     mean_2_10_ratio=float(np.mean(np.interp(np.arange(2, 11), l_p, D * 1e12) / Dc[2:11])))
    return out


def superhorizon(bg, rec):
    """T3: (Theta_0+Psi)/zeta at k eta = 0.3, 0.6, 1.0 and eta_rec; the frozen L1(c) ratio."""
    rows = {}
    for kk in (1e-3, 3e-3, 1e-2):
        sol = T.SolverTC(bg, rec, 50, 10, 2.0, 0.2, store="auto")
        vals = {}
        for tag, e in (("keta0.3", 0.3 / kk), ("keta0.6", 0.6 / kk), ("keta1.0", 1.0 / kk),
                       ("eta_hc", 1.0 / kk), ("eta_rec", rec["eta_rec"])):
            r = sol.integrate(np.array([kk]), 0.01 / kk, e, e)
            s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(r["y"], np.array([kk]), sol.cos,
                                                            50, 10, e)
            vals[tag] = dict(eta=float(e), val=float(s["Th"][0, 0] + Psi[0]),
                             Th0=float(s["Th"][0, 0]), Psi=float(Psi[0]))
        drift = vals["keta1.0"]["val"] / vals["keta0.3"]["val"] - 1.0
        l1c = abs(vals["eta_rec"]["val"] / vals["eta_hc"]["val"] - 1.0)
        # analytic tight-coupling superhorizon expectation exp(-(k eta)^2/2), R -> 0 limit
        ana = math.exp(-0.5 * (1.0 ** 2 - 0.3 ** 2)) - 1.0
        rows[str(kk)] = dict(vals=vals, drift=float(drift), l1c=float(l1c),
                             analytic_drift=float(ana),
                             drift_over_analytic=float(drift / ana))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fresh", action="store_true")
    args = ap.parse_args()
    t00 = time.time()
    res = dict(lane="QW5_TC_SWITCH", note="no a0 enters; both footings bit-identical; "
               "kappa = 1/2, 5.41 and L* FITTED")
    pr = R.load_params()
    As = math.exp(pr["lnA"]) * 1e-10
    res["L4"] = RHS.lean_reduction_checks()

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
        R1=dict(val=rec["z_rec"], ref=ref["zstar"], dev=r1, thr=0.02, pass_=bool(r1 <= 0.02)),
        R2=dict(val=rec["rs"], ref=ref["rstar"], dev=r2, thr=0.05, pass_=bool(r2 <= 0.05)),
        R3=dict(z_he3=rec["z_he3"], z_he2=rec["z_he2"], he_e_1500=he1500,
                pass_=bool(5000 <= rec["z_he3"] <= 7000 and 1800 <= rec["z_he2"] <= 2800
                           and he1500 <= 0.01)),
        R4=dict(tau_1100=tau1100, lo=0.5, hi=2.0, pass_=bool(0.5 <= tau1100 <= 2.0)),
        eta_rec_vs_camb=dict(val=rec["eta_rec"], ref=ref["eta_maxvis"],
                             dev=abs(rec["eta_rec"] / ref["eta_maxvis"] - 1.0)))
    kr = []
    for zz, xc in zip(ref["xe_z"], ref["xe"]):
        xm = float(np.interp(zz, rec["z"], rec["xe"]))
        kr.append(dict(z=zz, code=xm, camb=float(xc), ratio=xm / float(xc)))
    res["K_REC"] = dict(rows=kr, lo=0.90, hi=1.10,
                        pass_=bool(all(0.90 <= q["ratio"] <= 1.10 for q in kr)))

    nk_p, L_p, tcl_p, dt_p = 120, 500, 2.0, 0.2
    nk_h, L_h, tcl_h, dt_h = 240, 700, 6.0, 0.1

    def safe(tag, **kw):
        fn = os.path.join(HERE, f"qw5_tc_{tag}.json")
        if not args.fresh and os.path.exists(fn):
            with open(fn) as f:
                return json.load(f)
        try:
            return T.run_one(tag=tag, verbose=False, **kw)
        except Exception as e:
            P(f"  run {tag} raised {type(e).__name__}: {e}")
            return dict(l=[], TT=[], TE=[], EE=[], lmax=kw.get("lmax", 0), error=str(e))

    P(f"QW5_TC_SWITCH checks: scheme runs (prod Nk={nk_p} L={L_p} tc={tcl_p} dt={dt_p}; "
      f"high Nk={nk_h} L={L_h} tc={tcl_h} dt={dt_h})")
    run_p = safe("prod", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p)
    run_h = safe("high", nmax=nk_h, lmax=L_h, tcl=tcl_h, dtmax=dt_h)
    run_k1 = safe("K1_repeat", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p)
    run_m1 = safe("M1_sign", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p, mutate="sign")
    run_m2 = safe("M2_nooct", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p, mutate="nooct")
    from twins import m3_legacy_recomb
    run_m3 = safe("M3_legacy", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p,
                  rec_override=m3_legacy_recomb.legacy_recomb(bg))
    run_l3 = run_p
    if run_p.get("lmax", 0) < 2000:
        run_l3 = safe("L3_dedicated", nmax=nk_p, lmax=2100, tcl=tcl_p, dtmax=dt_p)

    l_p = np.array(run_p["l"]); TT_p = np.array(run_p["TT"])
    D = l_p * (l_p + 1) * TT_p / (2 * np.pi)
    if not len(TT_p):
        P("  production run produced no C_l: OPEN")
        return

    res["C1"] = dict(TT=frozen_stat(TT_p, np.array(run_h["TT"]), ), line=0.1,
                     prod=f"Nk={nk_p} L={L_p} tc={tcl_p} dt={dt_p}",
                     high=f"Nk={nk_h} L={L_h} tc={tcl_h} dt={dt_h}")
    res["C1"]["pass_"] = bool(res["C1"]["TT"] <= 0.1)
    res["C0"] = cam_verify()
    res["K1"] = dict(max_rel=float(np.max(np.abs(np.array(run_k1["TT"]) - TT_p) /
                                          np.maximum(np.abs(TT_p), 1e-300))))
    res["K1"]["pass_"] = bool(res["K1"]["max_rel"] <= 1e-10)

    m = (l_p >= 2) & (l_p <= 10)
    flat = float(D[m].max() / max(D[m].min(), 1e-300))
    lev = float(np.mean(D[m]))

    def t0_at(kk):
        so = T.SolverTC(bg, rec, 50, 10, 2.0, 0.2, store="auto")
        rt = so.integrate(np.array([kk]), 0.01 / kk, rec["eta_rec"], rec["eta_rec"])
        sT, HT, omT, slipT, PsiT, dPT, PhiT = RHS.potentials(rt["y"], np.array([kk]), so.cos,
                                                             50, 10, rec["eta_rec"])
        return float(sT["Th"][0, 0] + PsiT[0])
    T0 = float(np.mean([t0_at(1e-3), t0_at(3e-3)]))
    D_SW = float(As * T0 ** 2)
    sh = superhorizon(bg, rec)
    l1c_max = max(v["l1c"] for v in sh.values() if np.isfinite(v["l1c"]))
    res["L1"] = dict(flatness=flat, flat_thr=1.30, level=lev, T0=T0, D_SW=D_SW,
                     ratio=lev / D_SW, level_thr=0.25,
                     cons={k: (v["vals"]["eta_hc"]["val"], v["vals"]["eta_rec"]["val"],
                               v["l1c"]) for k, v in sh.items()},
                     cons_max=l1c_max, cons_thr=0.02,
                     flat_pass=bool(flat <= 1.30),
                     level_pass=bool(abs(lev / D_SW - 1.0) <= 0.25),
                     cons_pass=bool(l1c_max <= 0.02))
    res["L1"]["pass_"] = bool(res["L1"]["flat_pass"] and res["L1"]["level_pass"]
                              and res["L1"]["cons_pass"])
    Dc = np.array(ref["D_l"])
    res["L1"]["camb_ratio_same_line"] = float(np.mean(Dc[2:11]) * 1e-12 / D_SW)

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

    l3 = np.array(run_l3["l"]); D3 = l3 * (l3 + 1) * np.array(run_l3["TT"]) / (2 * np.pi)
    md = (l3 >= 800) & (l3 <= 2000)
    if np.sum(md) >= 20:
        x = l3[md] ** 2; y = np.log(np.maximum(D3[md], 1e-300))
        c = np.polyfit(x, y, 1)
        lD = float(1.0 / np.sqrt(-c[0])) if c[0] < 0 else np.inf
        corr = float(np.corrcoef(y, np.polyval(c, x))[0, 1])
    else:
        lD, corr = np.nan, np.nan
    eta_r = np.linspace(0.0, rec["eta_rec"], 6000)
    sol0 = T.SolverTC(bg, rec, 100, 10, 2.0, 0.5, store="auto")
    tp = np.array([sol0.cos.tauprime(e) for e in eta_r])
    kD_inv2 = (16.0 / 15.0) * np.trapz(1.0 / np.maximum(tp, 1e-30), eta_r)
    lD_an = float(1.0 / np.sqrt(kD_inv2) * (bg.eta0 - rec["eta_rec"]))
    res["L3"] = dict(lD_fit=lD, lD_analytic=lD_an, corr=corr, n_fit=int(np.sum(md)),
                     ratio=(lD / lD_an) if np.isfinite(lD) else float("nan"),
                     lmax_used=int(run_l3.get("lmax", 0)),
                     pass_=bool(np.isfinite(lD) and corr >= 0.98 and lD > 400
                                and abs(lD / lD_an - 1.0) <= 0.30))

    Dm1 = l_p * (l_p + 1) * np.array(run_m1["TT"]) / (2 * np.pi) if run_m1.get("TT") else np.array([])
    if len(Dm1):
        f1 = float(Dm1[m].max() / max(Dm1[m].min(), 1e-300))
        r1m = float(np.mean(Dm1[m]) / D_SW)
        sh1 = frozen_stat(TT_p, np.array(run_m1["TT"]))
    else:
        f1, r1m, sh1 = np.nan, np.nan, np.nan
    res["M1"] = dict(flatness=f1, ratio_vs_SW=r1m, shift_cv=sh1,
                     bites=bool(np.isfinite(f1) and (f1 > 1.30 or abs(r1m - 1.0) > 0.25)))
    res["M2"] = dict(max_shift_cv=frozen_stat(TT_p, np.array(run_m2["TT"]))
                     if run_m2.get("TT") else np.nan, line=0.1)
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
    res["K2"] = k2_rhs(bg, rec)
    res["K3"] = k3_constraint(bg, rec)
    res.update(ke_isw_cka(run_p, l_p, TT_p, D))
    res["T3"] = sh
    res["wall_s"] = time.time() - t00
    json.dump(res, open(os.path.join(HERE, "QW5_TC_SWITCH_results.json"), "w"), indent=1)
    report(res, ref, rec, run_p, run_l3)
    with open(os.path.join(HERE, "checks.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


def report(res, ref, rec, run_p, run_l3):
    P("")
    P("=== QW5_TC_SWITCH frozen checks (inherited verbatim from QW5_BOLTZ2) ===")
    P("")
    P("L4 (Lean DRV1 reductions, 4096 random points, 1e-12):")
    for key in ("L4a", "L4b", "L4c", "L4d"):
        r = res["L4"][key]
        P(f"  {key}: {r['val']:.3e} vs {r['thr']:.0e} -> {'PASS' if r['pass_'] else 'FAIL'}")
    r = res["L4"]["L4e"]
    P(f"  L4e (record MUTATE v=1/10): {r['val']:.3e} -> "
      f"{'FAILS as predicted' if r['fails_as_predicted'] else 'DOES NOT FAIL'}")
    P("")
    P("R (recombination; reference CAMB 1.6.6, whose default model IS Recfast):")
    q = res["R"]
    P(f"  R1 z_rec = {q['R1']['val']:.2f} vs CAMB zstar {q['R1']['ref']:.3f} "
      f"(dev {100*q['R1']['dev']:.3f} %, thr 2 %) -> {'PASS' if q['R1']['pass_'] else 'FAIL'}")
    P(f"  R2 r_s   = {q['R2']['val']:.2f} Mpc vs CAMB rstar {q['R2']['ref']:.3f} "
      f"(dev {100*q['R2']['dev']:.3f} %, thr 5 %) -> {'PASS' if q['R2']['pass_'] else 'FAIL'}")
    P(f"  R3 helium: z(HeIII->II) = {q['R3']['z_he3']:.0f}; z(HeII->I) = {q['R3']['z_he2']:.0f}; "
      f"he_e(1500) = {q['R3']['he_e_1500']:.4f} -> {'PASS' if q['R3']['pass_'] else 'FAIL'}")
    P(f"  R4 tau(1100) = {q['R4']['tau_1100']:.3f} in [0.5, 2.0] -> "
      f"{'PASS' if q['R4']['pass_'] else 'FAIL'}")
    P(f"  (reported: eta_rec = {q['eta_rec_vs_camb']['val']:.2f} Mpc vs CAMB "
      f"{q['eta_rec_vs_camb']['ref']:.3f}, dev {100*q['eta_rec_vs_camb']['dev']:.3f} %)")
    P(f"  K-REC x_e vs CAMB Recfast: {'PASS' if res['K_REC']['pass_'] else 'FAIL'}")
    P("")
    P("L1 (SW plateau):")
    P(f"  (a) flatness = {res['L1']['flatness']:.3f} <= 1.30 -> "
      f"{'PASS' if res['L1']['flat_pass'] else 'FAIL'}")
    P(f"  (b) level = {res['L1']['level']:.4e} vs A_s T0^2 = {res['L1']['D_SW']:.4e} "
      f"(ratio {res['L1']['ratio']:.2f}, thr 25 %) -> {'PASS' if res['L1']['level_pass'] else 'FAIL'}")
    P(f"      CAMB's own D_l(2..10) against the same line: {res['L1']['camb_ratio_same_line']:.2f}"
      f"  (the predecessor's D6 calibration)")
    P(f"  (c) conservation: max |ratio-1| = {res['L1']['cons_max']:.4e} (thr 0.02) -> "
      f"{'PASS' if res['L1']['cons_pass'] else 'FAIL'}")
    for kk, v in res["L1"]["cons"].items():
        P(f"      k = {kk}: at eta_hc {v[0]:+.6f}, at eta_rec {v[1]:+.6f}, dev {v[2]:.3e}")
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
    P(f"L3 (Silk envelope, l_max = {res['L3']['lmax_used']}): l_D fit = {res['L3']['lD_fit']:.1f} "
      f"(n={res['L3']['n_fit']}), analytic = {res['L3']['lD_analytic']:.1f}, "
      f"corr = {res['L3']['corr']:.4f} (thr 0.98), |ratio-1| <= 0.30 -> "
      f"{'PASS' if res['L3']['pass_'] else 'FAIL'}")
    P("")
    P(f"C0 (record's frozen CAMB check): TT {res['C0']['TT']:.3f}, EE {res['C0']['EE']:.3f}, "
      f"TE {res['C0']['TE']:.3f} vs 0.1 -> {'PASS' if res['C0']['pass_'] else 'FAIL'} "
      f"(record 0.018/0.026/0.019)")
    P(f"C1 (production vs high): TT {res['C1']['TT']:.3f} vs 0.1 -> "
      f"{'PASS' if res['C1']['pass_'] else 'FAIL'}")
    P(f"K1 (same settings twice): {res['K1']['max_rel']:.2e} -> "
      f"{'PASS' if res['K1']['pass_'] else 'FAIL'}")
    P(f"K2 (RHS vs 4th-order trajectory): {res['K2']['rel_h0.0025']:.2e} (thr 1e-8) -> "
      f"{'PASS' if res['K2']['pass_'] else 'FAIL'}")
    P(f"K3 (Poisson residual, subhorizon k=0.05/0.1): {res['K3']['max_subhorizon']:.3e} "
      f"(thr 1e-3); superhorizon max {res['K3']['max_residual']:.3e} -> "
      f"{'PASS' if res['K3']['pass_'] else 'FAIL'}")
    P(f"K-ISW: corr {res['K_ISW']['corr']:.3f}, mean ratio {res['K_ISW']['mean_ratio']:.3f} -> "
      f"{'PASS' if res['K_ISW']['pass_'] else 'FAIL'}")
    P(f"K-E: TE cross-correlation {res['K_E']['te_corr']:.3f} -> "
      f"{'PASS' if res['K_E']['pass_'] else 'FAIL'}")
    P("C-KA (reported, not graded):")
    for row in res["C_KA"]["rows"]:
        P(f"    l = {row['l']:5d}  code {row['code']:11.1f}  CAMB {row['camb']:11.1f} muK^2  "
          f"ratio {row['ratio']:.3f}")
    P(f"T4 (low-l): D_2 ratio {res['T4']['D2_ratio']:.3f}, D_10 ratio {res['T4']['D10_ratio']:.3f}, "
      f"mean 2..10 {res['T4']['mean_2_10_ratio']:.3f}")
    P("")
    P(f"M1 (driving-term sign flipped): flatness {res['M1']['flatness']:.2f}, ratio vs SW "
      f"{res['M1']['ratio_vs_SW']:.2f}, shift {res['M1']['shift_cv']:.3f} cv -> "
      f"{'BITES' if res['M1']['bites'] else 'DOES NOT BITE'}")
    P(f"M2 (neutrino octupole dropped): max shift {res['M2']['max_shift_cv']:.3f} cv -> "
      f"{'BITES' if res['M2']['bites'] else 'DOES NOT BITE'}")
    P(f"M3 (QW4 recombination): z_rec {res['M3']['z_rec']:.1f}, r_s {res['M3']['rs']:.1f}, "
      f"l_A {res['M3']['lA']:.1f}, l_peak {res['M3']['l_peak']} -> R1 "
      f"{'FAILS as predicted' if res['M3']['R1_fails'] else 'DOES NOT FAIL'}, L2 "
      f"{'FAILS as predicted' if res['M3']['L2_fails'] else 'DOES NOT FAIL'}")
    P("")
    P("T3 (superhorizon evolution of (Theta_0+Psi)/zeta; the same instrument as the")
    P("    predecessor's sw_cons.out, plus the analytic tight-coupling reading):")
    for kk, v in res["T3"].items():
        P(f"    k={kk}: keta0.3 {v['vals']['keta0.3']['val']:+.6f}  "
          f"0.6 {v['vals']['keta0.6']['val']:+.6f}  1.0 {v['vals']['keta1.0']['val']:+.6f}  "
          f"eta_rec {v['vals']['eta_rec']['val']:+.6f}")
        P(f"      drift 0.3->1.0 = {v['drift']:+.4f} (analytic {v['analytic_drift']:+.4f}; "
          f"ratio to analytic {v['drift_over_analytic']:.3f}); frozen L1(c) |ratio-1| = "
          f"{v['l1c']:.3e}")
    P("")
    P(f"total wall {res['wall_s']:.1f}s")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
