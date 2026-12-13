#!/usr/bin/env python3
"""QW4_BOLTZ part 4: the checks.  L1-L4, C0 (CAMB reproduction), C1 (the code's own frozen
statistic), K1-K3, K-E, K-ISW, M1, M2.  Writes checks.out and QW4_BOLTZ_results.json.

Run:  python3 qw4_boltz_checks.py [--fast]
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import argparse
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import qw4_boltz_recomb as R
import qw4_boltz_rhs as RHS
import qw4_boltz_solve as SOL

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def cam_verify():
    """C0: rerun the record's frozen C_l check (A10 section 2): CAMB 1.6.6 production vs
    approximations off / late, lensed TT/EE/TE, l 2..2500, units of cosmic variance."""
    import math
    import camb
    from camb import symbolic as cs
    pr = R.load_params()
    res = {}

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
    cl0 = camb.get_results(params(False)).get_total_cls(2500, CMB_unit="muK")
    cl1 = camb.get_results(params(True)).get_total_cls(2500, CMB_unit="muK")
    L = np.arange(2, 2501)
    TT0, EE0, TE0 = cl0[2:, 0], cl0[2:, 1], cl0[2:, 3]
    TT1, EE1, TE1 = cl1[2:, 0], cl1[2:, 1], cl1[2:, 3]
    cv = np.sqrt(2.0 / (2 * L + 1))
    mTT = float(np.max(np.abs(TT1 - TT0) / (TT0 * cv)))
    mEE = float(np.max(np.abs(EE1 - EE0) / (EE0 * cv)))
    mTE = float(np.max(np.abs(TE1 - TE0) / np.sqrt((TT0 * EE0 + TE0 ** 2) / (2 * L + 1))))
    res = dict(TT=mTT, EE=mEE, TE=mTE, line=0.1,
               pass_=bool(max(mTT, mEE, mTE) <= 0.1), camb=camb.__version__)
    return res


def frozen_stat(cl_a, cl_b, lrange=(2, 2500)):
    """max_l |dC_l|/(C_l cv), both arrays starting at l = 2, on the common range."""
    a = np.asarray(cl_a); b = np.asarray(cl_b)
    n = min(len(a), len(b), int(lrange[1] - lrange[0] + 1))
    a, b = a[:n], b[:n]
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b - a) / (np.maximum(np.abs(a), 1e-300) * cv)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    t00 = time.time()
    res = dict(lane="QW4_BOLTZ", note="kappa = 1/2, 5.41 and L* FITTED; footings never pooled")

    # ---------------- L4: the Lean reductions
    res["L4"] = RHS.lean_reduction_checks()
    # ---------------- background / recombination
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    res["background"] = dict(z_rec=rec["z_rec"], eta_rec=rec["eta_rec"], rs=rec["rs"], lA=rec["lA"],
                             tau_model=rec["tau_1100"], tau_fit=R.load_params()["tau"],
                             eta0=bg.eta0, fwhm_z=rec["fwhm_z"])
    import camb
    import math
    p = camb.CAMBparams()
    pr = R.load_params()
    p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"],
                    mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.InitPower.set_params(As=math.exp(pr["lnA"]) * 1e-10, ns=pr["ns"])
    p.set_for_lmax(2500)
    dp = camb.get_results(p).get_derived_params()
    res["camb_derived"] = dict(zstar=dp["zstar"], rstar=dp["rstar"],
                               thetastar=dp["thetastar"], lA=float(np.pi / (dp["thetastar"] / 100.0)))
    # ---------------- analytic Silk scale from the code's tau'
    eta_r = np.linspace(0.0, rec["eta_rec"], 4000)
    sol0 = SOL.Solver(bg, rec, 100, 10, 2.0, 0.5)
    tp = np.array([sol0.cos.tauprime(e) for e in eta_r])
    kD_inv2 = (16.0 / 15.0) * np.trapz(1.0 / np.maximum(tp, 1e-30), eta_r)
    kD = 1.0 / np.sqrt(kD_inv2)
    lD_analytic = kD * (bg.eta0 - rec["eta_rec"])
    res["L3_analytic"] = dict(lD_analytic=float(lD_analytic), kD=float(kD))

    # ---------------- solver runs
    nk_p, L_p, tcl_p, dt_p = (120, 500, 2.0, 0.2)
    nk_h, L_h, tcl_h, dt_h = (240, 800, 6.0, 0.1)
    if args.fast:
        nk_p, L_p, nk_h, L_h = 80, 350, 140, 500
    P(f"QW4_BOLTZ checks: L4 done; background done; running the solver "
      f"(prod Nk={nk_p} L={L_p}; high Nk={nk_h} L={L_h})")
    def safe(tag, **kw):
        try:
            return SOL.run_one(tag=tag, verbose=False, **kw)
        except Exception as e:
            P(f"  run {tag} raised {type(e).__name__}: {e}")
            return dict(l=[], TT=[], TE=[], EE=[], lmax=kw.get("lmax", 0), error=str(e))
    run_p = safe("prod", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p)
    run_h = safe("high", nmax=nk_h, lmax=L_h, tcl=tcl_h, dtmax=dt_h)
    run_m1 = safe("M1_sign", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p, mutate="sign")
    run_m2 = safe("M2_nooct", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p, mutate="nooct")
    run_k1 = safe("K1_repeat", nmax=nk_p, lmax=L_p, tcl=tcl_p, dtmax=dt_p)

    def arr(d, key="TT"):
        return np.array(d[key])
    l_p = np.array(run_p["l"]); l_h = np.array(run_h["l"])
    res["C1"] = dict(
        TT=frozen_stat(arr(run_p), arr(run_h), (2, min(run_p["lmax"], run_h["lmax"]))),
        line=0.1)
    res["C1"]["pass_"] = bool(res["C1"]["TT"] <= 0.1)
    res["C0"] = cam_verify()
    # K1 repeatability
    res["K1"] = dict(max_rel=float(np.max(np.abs(arr(run_k1) - arr(run_p)) /
                                         np.maximum(np.abs(arr(run_p)), 1e-300))))
    # L1: SW plateau on the production spectrum
    D = l_p * (l_p + 1) * arr(run_p) / (2 * np.pi)
    m = (l_p >= 2) & (l_p <= 10)
    if np.any(m):
        flat = float(D[m].max() / max(D[m].min(), 1e-300))
        lev = float(np.mean(D[m]))
    else:
        flat, lev = np.nan, np.nan
    As = math.exp(pr["lnA"]) * 1e-10
    # T_0 from the code's own superhorizon solution at eta_rec (k = 1e-3, 3e-3 /Mpc)
    kt = np.array([1e-3, 3e-3])
    so = SOL.Solver(bg, rec, 50, 10, 2.0, 0.2)
    rt = so.integrate(kt, 0.01 / np.max(kt), rec["eta_rec"], rec["eta_rec"])
    sT, HT, omT, slipT, PsiT, dPT, PhiT = RHS.potentials(rt["y"], kt, so.cos, 50, 10, rec["eta_rec"])
    t0s = (sT["Th"][:, 0] + PsiT)   # zeta = 1 in the initial conditions
    T0 = float(np.mean(t0s))
    res["L1"] = dict(flatness=flat, flat_thr=1.30, level=lev, T0=T0,
                     D_SW=As * T0 ** 2, ratio=lev / max(As * T0 ** 2, 1e-300),
                     level_thr=0.25, flat_pass=bool(flat <= 1.30),
                     level_pass=bool(abs(lev / max(As * T0 ** 2, 1e-300) - 1) <= 0.25))
    # L2: acoustic peak scale
    mm = (l_p >= 150) & (l_p <= 300)
    lpk = float(l_p[np.argmax(np.where(mm, D, -1e300))])
    lA = rec["lA"]
    res["L2"] = dict(lA_code=lA, lA_camb=res["camb_derived"]["lA"], l_peak=lpk,
                     peak_over_lA=lpk / lA, lA_pass=bool(abs(lA / res["camb_derived"]["lA"] - 1) <= 0.15),
                     peak_pass=bool(0.68 <= lpk / lA <= 0.78),
                     pass_=bool(abs(lA / res["camb_derived"]["lA"] - 1) <= 0.15
                                and 0.68 <= lpk / lA <= 0.78))
    # L3: damping envelope
    md = (l_p >= 800) & (l_p <= min(2000, l_p.max()))
    if np.sum(md) >= 20:
        x = l_p[md] ** 2
        y = np.log(np.maximum(D[md], 1e-300))
        c = np.polyfit(x, y, 1)
        lD = float(1.0 / np.sqrt(-c[0])) if c[0] < 0 else np.inf
        pred = np.polyval(c, x)
        corr = float(np.corrcoef(y, pred)[0, 1])
    else:
        lD, corr = np.nan, np.nan
    res["L3"] = dict(lD_fit=lD, lD_analytic=res["L3_analytic"]["lD_analytic"],
                     ratio=lD / res["L3_analytic"]["lD_analytic"] if np.isfinite(lD) else np.nan,
                     corr=corr, pass_=bool(np.isfinite(lD) and lD > 400 and corr >= 0.98
                                           and abs(lD / res["L3_analytic"]["lD_analytic"] - 1) <= 0.30))
    # M1: the sign mutation must break L1
    Dm = l_p * (l_p + 1) * arr(run_m1) / (2 * np.pi)
    mm1 = (l_p >= 2) & (l_p <= 10)
    fm1 = float(Dm[mm1].max() / max(Dm[mm1].min(), 1e-300))
    res["M1"] = dict(flatness=fm1, flat_thr=1.30,
                     fails_as_predicted=bool(fm1 > 1.30 or abs(np.mean(Dm[mm1]) / max(As * T0 ** 2, 1e-300) - 1) > 0.25))
    # M2: dropping the neutrino octupole must shift the frozen statistic
    res["M2"] = dict(max_shift_cv=frozen_stat(arr(run_p), arr(run_m2), (2, run_p["lmax"])),
                     line=0.1)
    res["M2"]["bites"] = bool(res["M2"]["max_shift_cv"] > 0.1)
    res["wall_s"] = time.time() - t00
    with open(os.path.join(HERE, "QW4_BOLTZ_results.json"), "w") as f:
        json.dump(res, f, indent=1)
    # ---------------- print
    P("")
    P("L4 (Lean DRV1 reductions, 4096 random points, 1e-12):")
    for key in ("L4a", "L4b", "L4c", "L4d"):
        r = res["L4"][key]
        P(f"  {key}: {r['val']:.3e} vs {r['thr']:.0e} -> {'PASS' if r['pass_'] else 'FAIL'}")
    r = res["L4"]["L4e"]
    P(f"  L4e (record MUTATE v=1/10): {r['val']:.3e} -> "
      f"{'FAILS as predicted' if r['fails_as_predicted'] else 'DOES NOT FAIL'}")
    P("")
    P("background/recombination (RECFAST-type fit):")
    P(f"  z_rec {rec['z_rec']:.1f} (CAMB zstar {dp['zstar']:.2f}); "
      f"r_s {rec['rs']:.2f} Mpc (CAMB rstar {dp['rstar']:.2f}); "
      f"l_A {rec['lA']:.1f} (CAMB {np.pi/(dp['thetastar']/100.0):.1f})")
    P(f"  tau_model(z_rec) {rec['tau_1100']:.3f} vs fitted {pr['tau']:.4f}; visibility FWHM {rec['fwhm_z']:.0f} in z")
    P("")
    P("L1 (SW plateau): flatness %.2f vs 1.30 -> %s; level %.3e vs A_s T0^2 %.3e (ratio %.2f, "
      "thr 25%%) -> %s; T0 = %.3f" % (res["L1"]["flatness"], "PASS" if res["L1"]["flat_pass"] else "FAIL",
                                      res["L1"]["level"], res["L1"]["D_SW"], res["L1"]["ratio"],
                                      "PASS" if res["L1"]["level_pass"] else "FAIL", T0))
    P("L2 (acoustic scale): l_A %.1f vs CAMB %.1f -> %s; l_peak %.0f, l_peak/l_A %.2f -> %s"
      % (lA, res["camb_derived"]["lA"], "PASS" if res["L2"]["lA_pass"] else "FAIL", lpk,
         res["L2"]["peak_over_lA"], "PASS" if res["L2"]["peak_pass"] else "FAIL"))
    P("L3 (Silk envelope): l_D fit %s vs analytic %.1f -> %s (corr %.3f)"
      % (f"{lD:.1f}" if np.isfinite(lD) else "not measurable", res["L3_analytic"]["lD_analytic"],
         "PASS" if res["L3"]["pass_"] else "FAIL", corr))
    P("")
    P(f"C0 (record's frozen CAMB check re-run): TT {res['C0']['TT']:.3f}, EE {res['C0']['EE']:.3f}, "
      f"TE {res['C0']['TE']:.3f} vs 0.1 -> {'PASS' if res['C0']['pass_'] else 'FAIL'} "
      f"(record 0.018/0.026/0.019)")
    P(f"C1 (this code, production vs high accuracy): TT {res['C1']['TT']:.3f} vs 0.1 -> "
      f"{'PASS' if res['C1']['pass_'] else 'FAIL'}")
    P(f"K1 (same settings twice): max relative difference {res['K1']['max_rel']:.2e}")
    P(f"M1 (sign of the driving term flipped): L1 flatness {res['M1']['flatness']:.2f} -> "
      f"{'FAILS as predicted' if res['M1']['fails_as_predicted'] else 'DOES NOT FAIL'}")
    P(f"M2 (neutrino octupole dropped): max shift {res['M2']['max_shift_cv']:.3f} cv vs 0.1 -> "
      f"{'BITES' if res['M2']['bites'] else 'DOES NOT BITE'}")
    P("")
    P("Termination: qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "checks.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
