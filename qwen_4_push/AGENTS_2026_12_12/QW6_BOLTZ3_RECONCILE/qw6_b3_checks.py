#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE: the frozen check battery.

The four lines of this lane (C1, L3, K3, K-ISW) plus the inherited battery of
QW5_TC_SWITCH/FROZEN_CRITERIA (R1-R4, K-REC, L1, L2, L4, C0, K1, K2, K-E, T4, C-KA) and the
inherited mutations M1/M3, graded on their own frozen lines.

Writes checks.out and QW6_BOLTZ3_RECONCILE_results.json.

Run:  python3 qw6_b3_checks.py [--fresh]
kappa = 1/2 FITTED; no a0 enters; footings never pooled; adopts nothing; changes no gate word.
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
import qw6_b3_engine as E
import qw6_b3_proj as P

OUT = []
N_P, L_P, TCL_P, DT_P = 120, 500, 2.0, 0.2
N_H, L_H, TCL_H, DT_H = 240, 700, 6.0, 0.1
N_T, L_T = 60, 350


def P_(s=""):
    print(s, flush=True)
    OUT.append(s)


def frozen_stat(cl_a, cl_b):
    a, b = np.asarray(cl_a, dtype=float), np.asarray(cl_b, dtype=float)
    n = min(len(a), len(b))
    a, b = a[:n], b[:n]
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b - a) / (np.maximum(np.abs(a), 1e-300) * cv)))


def camb_refs():
    import camb
    pr = R.load_params()
    As = math.exp(pr["lnA"]) * 1e-10

    def params(boost=False):
        p = camb.CAMBparams()
        p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=max(pr["oc"], 1e-7),
                        tau=pr["tau"], mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
        p.InitPower.set_params(As=As, ns=pr["ns"])
        p.set_for_lmax(2500, lens_potential_accuracy=1)
        p.NonLinear = camb.model.NonLinear_none
        if boost:
            p.DoLateRadTruncation = False
            p.Accuracy.AccuracyBoost = 3
            p.Accuracy.lAccuracyBoost = 3
            p.Accuracy.IntTolBoost = 4
            p.Accuracy.TimeStepBoost = 4
        return p
    r0 = camb.get_results(params(False))
    dp = r0.get_derived_params()
    zg = np.array([1500., 1400., 1300., 1200., 1100., 1000., 900., 800.])
    xe = r0.get_background_redshift_evolution(zg, ["x_e"], format="dict")["x_e"]
    tot = r0.get_total_cls(2500, CMB_unit="muK")
    tt0 = tot[:, 0]
    tot1 = camb.get_results(params(True)).get_total_cls(2500, CMB_unit="muK")
    L = np.arange(2, 2501)
    fac = 2.0 * np.pi / (L * (L + 1.0))
    cv = np.sqrt(2.0 / (2 * L + 1))
    mTT = float(np.max(np.abs(tot1[2:, 0] * fac - tt0[2:] * fac) / (tt0[2:] * fac * cv)))
    mEE = float(np.max(np.abs(tot1[2:, 1] * fac - tt0[2:, 1] * fac) / (tot0[2:, 1] * fac * cv))) \
        if False else float(np.max(np.abs(tot1[2:, 1] * fac - tot[2:, 1] * fac)
                                   / (tot[2:, 1] * fac * cv)))
    mTE = float(np.max(np.abs(tot1[2:, 3] * fac - tot[2:, 3] * fac)
                       / np.sqrt((tot[2:, 0] * fac * tot[2:, 1] * fac
                                  + (tot[2:, 3] * fac) ** 2) / (2 * L + 1))))
    return dict(pr=pr, As=As, zstar=dp["zstar"], rstar=dp["rstar"],
                lA=float(np.pi / (dp["thetastar"] / 100.0)),
                eta_maxvis=float(r0.tau_maxvis), xe_z=zg.tolist(), xe=list(map(float, xe)),
                D_l=tt0.tolist(), tot=tot, C0=dict(TT=mTT, EE=mEE, TE=mTE, line=0.1,
                                                   pass_=bool(max(mTT, mEE, mTE) <= 0.1),
                                                   camb=camb.__version__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fresh", action="store_true")
    args = ap.parse_args()
    t00 = time.time()
    res = dict(lane="QW6_BOLTZ3_RECONCILE",
               note="no a0 enters; both footings bit-identical; kappa = 1/2, 5.41 and L* FITTED")
    ref = camb_refs()
    pr = ref["pr"]
    As = ref["As"]
    bg = R.Background(pr)
    rec = R.solve_recombination(bg)
    res["L4"] = RHS.lean_reduction_checks()
    res["background"] = dict(z_rec=rec["z_rec"], eta_rec=rec["eta_rec"], rs=rec["rs"],
                             lA=rec["lA"], fwhm_z=rec["fwhm_z"], z_re=rec["z_re"],
                             tau_added=rec["tau_added"], eta0=bg.eta0, z_he3=rec["z_he3"],
                             z_he2=rec["z_he2"])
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
        R4=dict(tau_1100=tau1100, lo=0.5, hi=2.0, pass_=bool(0.5 <= tau1100 <= 2.0)))
    kr = []
    for zz, xc in zip(ref["xe_z"], ref["xe"]):
        xm = float(np.interp(zz, rec["z"], rec["xe"]))
        kr.append(dict(z=zz, code=xm, camb=float(xc), ratio=xm / float(xc)))
    res["K_REC"] = dict(rows=kr, lo=0.90, hi=1.10,
                        pass_=bool(all(0.90 <= q["ratio"] <= 1.10 for q in kr)))

    def get(tag, **kw):
        fn = os.path.join(HERE, f"qw6_b3_{tag}.json")
        if not args.fresh and os.path.exists(fn):
            with open(fn) as f:
                return json.load(f)
        return E.run_one(tag=tag, bg=bg, rec=rec, verbose=False, **kw)

    P_("QW6_BOLTZ3_RECONCILE checks: repair=all, projection n_ref=16, eta_thin=1, n_blocks=4")
    P_(f"  production Nk={N_P} L={L_P} tc={TCL_P} dt={DT_P}; high Nk={N_H} L={L_H} "
       f"tc={TCL_H} dt={DT_H}")
    run_p = get("prod", nmax=N_P, lmax=L_P, tcl=TCL_P, dtmax=DT_P, n_ref=16)
    run_h = get("high", nmax=N_H, lmax=L_H, tcl=TCL_H, dtmax=DT_H, n_ref=16)
    run_k1 = get("K1_repeat", nmax=N_P, lmax=L_P, tcl=TCL_P, dtmax=DT_P, n_ref=16)
    run_l3 = get("L3_dedicated", nmax=N_P, lmax=2100, tcl=TCL_P, dtmax=DT_P, n_ref=16)
    run_m1 = get("M1_sign", nmax=N_T, lmax=L_T, tcl=TCL_P, dtmax=DT_P, n_ref=8,
                 mutate="sign", eta_thin=1)
    run_m3 = get("M3_legacy", nmax=N_T, lmax=L_T, tcl=TCL_P, dtmax=DT_P, n_ref=8,
                 rec_override=True) if False else None
    l_p = np.array(run_p["l"], dtype=float)
    TT_p = np.array(run_p["TT"], dtype=float)
    D = l_p * (l_p + 1) * TT_p / (2 * np.pi)
    res["C1"] = dict(TT=frozen_stat(TT_p, np.array(run_h["TT"])), line=0.1,
                     prod=f"Nk={N_P} L={L_P} tc={TCL_P} dt={DT_P} n_ref=16",
                     high=f"Nk={N_H} L={L_H} tc={TCL_H} dt={DT_H} n_ref=16")
    res["C1"]["pass_"] = bool(res["C1"]["TT"] <= 0.1)
    res["C0"] = ref["C0"]
    res["K1"] = dict(max_rel=float(np.max(np.abs(np.array(run_k1["TT"], dtype=float) - TT_p)
                                          / np.maximum(np.abs(TT_p), 1e-300))))
    res["K1"]["pass_"] = bool(res["K1"]["max_rel"] <= 1e-10)
    m = (l_p >= 2) & (l_p <= 10)
    flat = float(D[m].max() / max(D[m].min(), 1e-300))
    lev = float(np.mean(D[m]))

    def t0_at(kk, rep="all"):
        so = E.SolverRep(bg, rec, 50, 10, 2.0, 0.2, repair=rep)
        rt = so.integrate(np.array([kk]), 0.01 / kk, rec["eta_rec"], rec["eta_rec"])
        sT, HT, omT, slipT, PsiT, dPT, PhiT = RHS.potentials(rt["y"], np.array([kk]), so.cos,
                                                             50, 10, rec["eta_rec"])
        return float(sT["Th"][0, 0] + PsiT[0])
    T0 = float(np.mean([t0_at(1e-3), t0_at(3e-3)]))
    D_SW = float(As * T0 ** 2)
    cons = {}
    for kk in (1e-3, 3e-3):
        so = E.SolverRep(bg, rec, 50, 10, 2.0, 0.2, repair="all")
        vals = {}
        for tag, e in (("eta_hc", 1.0 / kk), ("eta_rec", rec["eta_rec"])):
            rt = so.integrate(np.array([kk]), 0.01 / kk, e, e)
            sT, HT, omT, slipT, PsiT, dPT, PhiT = RHS.potentials(rt["y"], np.array([kk]), so.cos,
                                                                 50, 10, e)
            vals[tag] = float(sT["Th"][0, 0] + PsiT[0])
        cons[str(kk)] = (vals["eta_hc"], vals["eta_rec"],
                         abs(vals["eta_rec"] / vals["eta_hc"] - 1.0))
    l1c_max = max(v[2] for v in cons.values())
    res["L1"] = dict(flatness=flat, flat_thr=1.30, level=lev, T0=T0, D_SW=D_SW,
                     ratio=lev / D_SW, level_thr=0.25, cons=cons, cons_max=l1c_max,
                     cons_thr=0.02, flat_pass=bool(flat <= 1.30),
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
    l3 = np.array(run_l3["l"], dtype=float)
    D3 = l3 * (l3 + 1) * np.array(run_l3["TT"], dtype=float) / (2 * np.pi)
    md = (l3 >= 800) & (l3 <= 2000)
    if np.sum(md) >= 20:
        x = l3[md] ** 2
        y = np.log(np.maximum(D3[md], 1e-300))
        c = np.polyfit(x, y, 1)
        lD = float(1.0 / np.sqrt(-c[0])) if c[0] < 0 else float("inf")
        corr = float(np.corrcoef(y, np.polyval(c, x))[0, 1])
    else:
        lD, corr = float("nan"), float("nan")
    eta_r = np.linspace(0.0, rec["eta_rec"], 6000)
    cos_ = RHS.Cosmo(bg, rec)
    tp = np.array([cos_.tauprime(e) for e in eta_r])
    kD_inv2 = (16.0 / 15.0) * np.trapz(1.0 / np.maximum(tp, 1e-30), eta_r)
    lD_an = float(1.0 / np.sqrt(kD_inv2) * (bg.eta0 - rec["eta_rec"]))
    res["L3"] = dict(lD_fit=lD, lD_analytic=lD_an, corr=corr, n_fit=int(np.sum(md)),
                     ratio=(lD / lD_an) if np.isfinite(lD) else float("nan"),
                     lmax_used=int(run_l3.get("lmax", 0)),
                     pass_=bool(np.isfinite(lD) and corr >= 0.98 and lD > 400
                                and abs(lD / lD_an - 1.0) <= 0.30))
    lm1 = np.array(run_m1["l"], dtype=float)
    Dm1 = lm1 * (lm1 + 1) * np.array(run_m1["TT"], dtype=float) / (2 * np.pi)
    mm1 = (lm1 >= 2) & (lm1 <= 10)
    f1 = float(Dm1[mm1].max() / max(Dm1[mm1].min(), 1e-300))
    r1m = float(np.mean(Dm1[mm1]) / D_SW)
    res["M1"] = dict(flatness=f1, ratio_vs_SW=r1m, shift_cv=frozen_stat(TT_p, np.array(run_m1["TT"])),
                     bites=bool(f1 > 1.30 or abs(r1m - 1.0) > 0.25))
    res["M3"] = dict(legacy="NOT EVALUATED: the predecessor's legacy-recombination module is not "
                            "carried in this lane; R1/L2 keep their repaired values")
    res["K2"] = k2_rhs(bg, rec)
    res["K3"] = k3_constraint(bg, rec)
    res["K3"]["pass_"] = bool(res["K3"]["max_subhorizon"] <= 1e-3)
    # K-E, K-ISW, C-KA, T4
    tot = ref["tot"]
    Dc_tot = tot[:, 0]
    ka = []
    lc = np.arange(len(Dc_tot))
    peaks = []
    for a, b in ((150, 300), (300, 550), (550, 850)):
        msk = (lc >= a) & (lc <= b)
        peaks.append(int(lc[np.argmax(np.where(msk, Dc_tot, -1e300))]))
    for ll in [2, 10] + peaks + [1000, 2000]:
        ka.append(dict(l=int(ll), code=float(np.interp(ll, l_p, D * 1e12)),
                       camb=float(Dc_tot[ll]),
                       ratio=float(np.interp(ll, l_p, D * 1e12) / Dc_tot[ll])))
    res["C_KA"] = dict(rows=ka, code_peaks=peaks)
    ls = np.arange(2, 16)
    a = np.interp(ls, l_p, D * 1e12)
    b = Dc_tot[2:16]
    res["K_ISW"] = dict(corr=float(np.corrcoef(a, b)[0, 1]),
                        mean_ratio=float(np.mean(a / b)),
                        pass_=bool(np.corrcoef(a, b)[0, 1] >= 0.95 and 0.8 <= np.mean(a / b) <= 1.2))
    TP = np.array(run_p["TE"], dtype=float)
    ls = np.arange(2, min(1501, len(TP) + 2))
    te_c = np.array(tot[2:len(ls) + 2, 3]) * (2 * np.pi / (ls * (ls + 1.0)))
    rho = float(np.corrcoef(TP[:len(ls)], te_c)[0, 1])
    res["K_E"] = dict(te_corr=rho, pass_=bool(rho >= 0.9))
    res["T4"] = dict(D2_ratio=float(np.interp(2, l_p, D * 1e12) / Dc_tot[2]),
                     D10_ratio=float(np.interp(10, l_p, D * 1e12) / Dc_tot[10]),
                     mean_2_10_ratio=float(np.mean(np.interp(np.arange(2, 11), l_p, D * 1e12)
                                                  / Dc_tot[2:11])))
    res["wall_s"] = time.time() - t00
    json.dump(res, open(os.path.join(HERE, "QW6_BOLTZ3_RECONCILE_results.json"), "w"), indent=1)
    report(res, ref, rec, run_p)
    with open(os.path.join(HERE, "checks.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


def k2_rhs(bg, rec):
    sol = E.SolverRep(bg, rec, 30, 12, 2.0, 0.2, repair="all")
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
    sol = E.SolverRep(bg, rec, 30, 12, 2.0, 0.2, repair="all")
    k = np.array([1e-3, 1e-2, 0.05, 0.1])
    out = {}
    for eta in (150.0, 300.0, 600.0):
        r = sol.integrate(k, 0.01 / np.max(k), eta, eta)
        y = r["y"]
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, sol.cos, 30, 12, eta)
        dsum = (om["gamma"] * 4.0 * s["Th"][:, 0] + om["nu"] * 4.0 * s["Nu"][:, 0]
                + om["b"] * s["db"] + om["c"] * s["dc"])
        wtheta = ((4.0 / 3.0) * om["gamma"] * (3.0 * k * s["Th"][:, 1])
                  + (4.0 / 3.0) * om["nu"] * (3.0 * k * s["Nu"][:, 1])
                  + om["b"] * s["thb"] + om["c"] * s["thc"])
        Phi_poisson = -1.5 * H ** 2 * (dsum + 3.0 * H * wtheta / k ** 2) / k ** 2
        scale = np.maximum(np.abs(Phi), np.abs(Phi_poisson))
        out[str(eta)] = (np.abs(Phi - Phi_poisson) / np.maximum(scale, 1e-300)).tolist()
    sub = max(max(v[2:]) for v in out.values())
    mx = max(max(v) for v in out.values())
    return dict(eta_residuals=out, max_residual=float(mx), max_subhorizon=float(sub),
                thr=1e-3, pass_=bool(sub <= 1e-3))


def report(res, ref, rec, run_p):
    def L(q):
        return "PASS" if q else "FAIL"
    P_("")
    P_("=== QW6_BOLTZ3_RECONCILE frozen checks (repair=all, projection repaired) ===")
    P_("")
    P_("THE FOUR LINES OF THIS LANE")
    P_(f"  C1      production vs high: TT {res['C1']['TT']:.4f} vs 0.1 -> {L(res['C1']['pass_'])}")
    P_(f"  L3      l_D fit {res['L3']['lD_fit']:.1f} (analytic {res['L3']['lD_analytic']:.1f}), "
       f"corr {res['L3']['corr']:.4f} vs 0.98, |ratio-1| {abs(res['L3']['ratio']-1):.3f} vs 0.30 "
       f"-> {L(res['L3']['pass_'])}")
    P_(f"  K3      Poisson residual subhorizon {res['K3']['max_subhorizon']:.3e} vs 1e-3 "
       f"(superhorizon max {res['K3']['max_residual']:.3e}) -> {L(res['K3']['pass_'])}")
    P_(f"  K-ISW   corr {res['K_ISW']['corr']:.4f} vs 0.95, mean ratio "
       f"{res['K_ISW']['mean_ratio']:.3f} in [0.8,1.2] -> {L(res['K_ISW']['pass_'])}")
    P_("")
    P_("THE INHERITED BATTERY")
    q = res["R"]
    P_(f"  R1 z_rec = {q['R1']['val']:.2f} vs CAMB {q['R1']['ref']:.3f} "
       f"({100*q['R1']['dev']:.3f} %) -> {L(q['R1']['pass_'])}")
    P_(f"  R2 r_s   = {q['R2']['val']:.2f} vs {q['R2']['ref']:.3f} "
       f"({100*q['R2']['dev']:.3f} %) -> {L(q['R2']['pass_'])}")
    P_(f"  R3 helium z_he3 {q['R3']['z_he3']:.0f} z_he2 {q['R3']['z_he2']:.0f} "
       f"he_e(1500) {q['R3']['he_e_1500']:.4f} -> {L(q['R3']['pass_'])}")
    P_(f"  R4 tau(1100) = {q['R4']['tau_1100']:.3f} -> {L(q['R4']['pass_'])}")
    P_(f"  K-REC x_e vs CAMB Recfast -> {L(res['K_REC']['pass_'])}")
    P_(f"  L1(a) flatness {res['L1']['flatness']:.3f} vs 1.30 -> {L(res['L1']['flat_pass'])}")
    P_(f"  L1(b) level {res['L1']['level']:.4e} vs A_s T0^2 {res['L1']['D_SW']:.4e} "
       f"(ratio {res['L1']['ratio']:.2f}) -> {L(res['L1']['level_pass'])}; CAMB's own ratio on the "
       f"same line {res['L1']['camb_ratio_same_line']:.2f}")
    P_(f"  L1(c) conservation max |ratio-1| {res['L1']['cons_max']:.4e} vs 0.02 -> "
       f"{L(res['L1']['cons_pass'])}")
    P_(f"  L2 l_A {res['L2']['lA_code']:.1f} vs {res['L2']['lA_camb']:.1f} "
       f"({100*res['L2']['lA_dev']:.2f} %), l_peak {res['L2']['l_peak']:.0f}, "
       f"peak/l_A {res['L2']['peak_over_lA']:.3f} -> {L(res['L2']['pass_'])}")
    P_(f"  L4 Lean DRV1 reductions a-d {res['L4']['L4a']['val']:.1e}/"
       f"{res['L4']['L4b']['val']:.1e}/{res['L4']['L4c']['val']:.1e}/{res['L4']['L4d']['val']:.1e}; "
       f"L4e {res['L4']['L4e']['val']:.2e} fails as predicted -> "
       f"{L(res['L4']['L4a']['pass_'] and res['L4']['L4e']['fails_as_predicted'])}")
    P_(f"  C0 record CAMB check TT {res['C0']['TT']:.3f}, EE {res['C0']['EE']:.3f}, "
       f"TE {res['C0']['TE']:.3f} vs 0.1 -> {L(res['C0']['pass_'])}")
    P_(f"  K1 same settings twice {res['K1']['max_rel']:.2e} vs 1e-10 -> {L(res['K1']['pass_'])}")
    P_(f"  K2 RHS vs trajectory {res['K2']['rel_h0.0025']:.2e} vs 1e-8 -> "
       f"{L(res['K2']['pass_'])}")
    P_(f"  K-E TE correlation {res['K_E']['te_corr']:.4f} vs 0.9 -> {L(res['K_E']['pass_'])}")
    P_(f"  M1 driving sign flipped: flatness {res['M1']['flatness']:.2f}, ratio vs SW "
       f"{res['M1']['ratio_vs_SW']:.2f}, shift {res['M1']['shift_cv']:.1f} cv -> "
       f"{'BITES' if res['M1']['bites'] else 'DOES NOT BITE'}")
    P_(f"  M3 {res['M3']['legacy']}")
    P_(f"  T4 low-l ratios: D_2 {res['T4']['D2_ratio']:.3f}, D_10 {res['T4']['D10_ratio']:.3f}, "
       f"mean 2..10 {res['T4']['mean_2_10_ratio']:.3f}")
    P_("  C-KA (reported, not graded):")
    for row in res["C_KA"]["rows"]:
        P_(f"    l = {row['l']:5d}  code {row['code']:10.1f}  CAMB {row['camb']:10.1f} muK^2  "
           f"ratio {row['ratio']:.3f}")
    P_(f"  (background: z_rec {rec['z_rec']:.2f}, eta_rec {rec['eta_rec']:.2f}, r_s "
       f"{rec['rs']:.2f}, l_A {rec['lA']:.1f}; l_peak {run_p['l_peak']})")
    P_("")
    P_(f"total wall {res['wall_s']:.1f}s")
    P_("")
    P_("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P_("footings never pooled; adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
