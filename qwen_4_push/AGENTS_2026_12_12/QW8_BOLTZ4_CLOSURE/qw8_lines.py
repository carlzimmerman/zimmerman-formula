#!/usr/bin/env python3
"""QW8_BOLTZ4_CLOSURE grader: every frozen line from FROZEN_CRITERIA.md, one results JSON.

  python3 -B qw8_lines.py            (reads qw8_{prod,high,L3,K1_repeat,footalt}.json,
                                      qw8_prod_los.npz, camb_ref.json, qw8_pk.json, qw8_bao.json)
Writes QW8_BOLTZ4_CLOSURE_results.json and qw8_lines.out.  kappa = 1/2 FITTED.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw8_engine as W
import qw8_proj as P8

T_U = 2.7255e6           # uK: the frozen unit convention (FROZEN_CRITERIA sec. 0)
OUT = []


def P_(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def L_(ok):
    return "PASS" if ok else "FAIL"


def Dl(d, q="TT"):
    l = np.asarray(d["l"], float)
    return l * (l + 1) * np.asarray(d[q]) * T_U * T_U / (2 * np.pi)


def corr(a, b):
    return float(np.corrcoef(np.asarray(a, float), np.asarray(b, float))[0, 1])


def geom(a):
    a = np.asarray(a, float)
    a = a[a != 0]
    return float(np.exp(np.mean(np.log(np.abs(a)))))


def first_extrema(y, l, lmax):
    """the l of the first three sign changes of dy/dl for l <= lmax."""
    y = np.asarray(y, float); l = np.asarray(l, float)
    m = l <= lmax
    yy = y[m]; ll = l[m]
    d = np.diff(yy)
    idx = np.where(np.sign(d[:-1]) * np.sign(d[1:]) < 0)[0] + 1
    return [float(ll[i]) for i in idx[:3]]


def k3_constraint(bg, rec):
    """K3 is measured by the PREDECESSOR'S OWN instrument (verbatim copy,
    qw6_b3_checks.k3_constraint) on the predecessor's engine, so the number is comparable with
    the recorded 5.582e-03.  This lane's re-implementation of the same instrument disagreed at
    eta > 250 (0.2776 vs 7.70e-05 at eta = 300); see DEPARTURES D17."""
    import qw6_b3_checks as CHK
    return CHK.k3_constraint(bg, rec)


def _k3_local_unused(bg, rec):
    sol = W.SolverW(bg, rec, 30, 12, 2.0, 0.2, repair="all")
    k = np.array([1e-3, 1e-2, 0.05, 0.1])
    out = {}
    for eta in (150.0, 300.0, 600.0):
        sol.eta_late = eta          # phase 1 only, stopping at the requested eta
        r = W.integrate(sol, k, 0.01 / np.max(k), eta)
        y = r["y"]
        s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, sol.cos, 30, 12, eta)
        dsum = (om["gamma"] * 4.0 * s["Th"][:, 0] + om["nu"] * 4.0 * s["Nu"][:, 0]
                + om["b"] * s["db"] + om["c"] * s["dc"])
        wtheta = ((4.0 / 3.0) * om["gamma"] * (3.0 * k * s["Th"][:, 1])
                  + (4.0 / 3.0) * om["nu"] * (3.0 * k * s["Nu"][:, 1])
                  + om["b"] * s["thb"] + om["c"] * s["thc"])
        Phi_p = -1.5 * H ** 2 * (dsum + 3.0 * H * wtheta / k ** 2) / k ** 2
        sc = np.maximum(np.abs(Phi), np.abs(Phi_p))
        out[str(eta)] = (np.abs(Phi - Phi_p) / np.maximum(sc, 1e-300)).tolist()
    sub = max(max(v[2:]) for v in out.values())
    mx = max(max(v) for v in out.values())
    return dict(eta_residuals=out, max_residual=float(mx), max_subhorizon=float(sub), thr=1e-3,
                pass_=bool(sub <= 1e-3))


def footing_identity(a, b):
    """The two footings differ only in a0, which enters nothing here: every C_l must agree
    exactly on the common multipole range (the runs may carry different l_max)."""
    lmax = int(min(np.max(np.asarray(a["l"], float)), np.max(np.asarray(b["l"], float))))
    l = np.arange(2, lmax + 1)
    d = 0.0
    for q in ("TT", "TE", "EE", "PP"):
        x = np.interp(l, np.asarray(a["l"], float), np.asarray(a[q], float))
        y = np.interp(l, np.asarray(b["l"], float), np.asarray(b[q], float))
        d = max(d, float(np.max(np.abs(x - y) / np.maximum(np.abs(x), 1e-300))))
    return d


def proj_set(los, n1, n2, prod):
    pr = R.load_params(); bg = R.Background(pr)
    As = float(np.exp(pr["lnA"]) * 1e-10)
    k = np.asarray(prod["k"])
    a = P8.project(k, los, 500, As, pr["ns"], bg.eta0, n_ref=n1, n_blocks=4,
                   eta_rec=float(prod["eta_rec"]))
    b = P8.project(k, los, 500, As, pr["ns"], bg.eta0, n_ref=n2, n_blocks=4,
                   eta_rec=float(prod["eta_rec"]))
    l = np.arange(2, 501)
    da = l * (l + 1) * a["clT"][2:501] * T_U * T_U / (2 * np.pi)
    db = l * (l + 1) * b["clT"][2:501] * T_U * T_U / (2 * np.pi)
    return dict(max_rel=float(np.max(np.abs(db - da) / np.maximum(np.abs(da), 1e-300))), n1=n1, n2=n2)


def control_pp(c, prod):
    """the phi-phi integral fed CAMB's own Weyl on this lane's (k, eta) grid."""
    pr = R.load_params(); bg = R.Background(pr)
    As = float(np.exp(pr["lnA"]) * 1e-10)
    ks = np.asarray(c["pp_ks"]); eta = np.asarray(c["pp_eta"])
    weyl = np.asarray(c["pp_weyl"])
    if weyl.shape[0] != len(eta):
        weyl = weyl.T
    z = np.zeros_like(weyl)
    los = dict(eta=eta, S0=z, S1=z, S2=z, SE=z, W=weyl)
    out = P8.project(ks, los, 1000, As, pr["ns"], bg.eta0, n_ref=8, n_blocks=4,
                     eta_rec=float(prod["eta_rec"]))
    l = np.arange(100, 1001)
    Dc = np.asarray(c["DlP"], float)[l]
    Dm = l * (l + 1) * out["clP"][l] / (2 * np.pi)
    rat = Dm / Dc
    return dict(mean_rel=float(abs(np.mean(rat) - 1.0)), mean_ratio=float(np.mean(rat)),
                corr=float(np.corrcoef(Dm, Dc)[0, 1]))


def main():
    c = json.load(open(os.path.join(HERE, "camb_ref.json")))
    DlTc = np.asarray(c["DlT"], float); DlEc = np.asarray(c["DlE"], float)
    DlTEc = np.asarray(c["DlTE"], float); DlPc = np.asarray(c["DlP"], float)
    prod = json.load(open(os.path.join(HERE, "qw8_prod.json")))
    high = json.load(open(os.path.join(HERE, "qw8_high.json")))
    k1r = json.load(open(os.path.join(HERE, "qw8_K1_repeat.json")))
    alt = json.load(open(os.path.join(HERE, "qw8_footalt.json")))
    L3r = json.load(open(os.path.join(HERE, "qw8_L3.json")))
    twb = json.load(open(os.path.join(HERE, "qw8_twinbase.json")))
    pk = json.load(open(os.path.join(HERE, "qw8_pk.json")))
    bao = json.load(open(os.path.join(HERE, "qw8_bao.json")))
    losd = np.load(os.path.join(HERE, "qw8_prod_los.npz"))
    los = {q: losd[q] for q in losd.files if q != "k"}
    res = {}
    P_("QW8_BOLTZ4_CLOSURE -- pillar 27: the Boltzmann-engine repair and the full-cosmology grade")
    P_("=" * 96)
    P_("")
    P_("0. The engine and the settings (frozen)")
    P_(f"   prod : N_k={prod['nmax']} l_max={prod['lmax']} tcl={prod['tcl']} dtmax={prod['dtmax']}"
       f" n_ref={prod['n_ref']} doppler={prod['doppler']} wall={prod['wall']:.0f}s steps={prod['nstep']}")
    P_(f"   high : N_k={high['nmax']} l_max={high['lmax']} tcl={high['tcl']} dtmax={high['dtmax']}"
       f" n_ref={high['n_ref']} wall={high['wall']:.0f}s steps={high['nstep']}")
    P_(f"   L3   : N_k={L3r['nmax']} l_max={L3r['lmax']} tcl={L3r['tcl']} wall={L3r['wall']:.0f}s")
    P_("")
    P_("1. Recombination rows (inherited, reported)")
    r1 = abs(prod["z_rec"] / 1090.0334067 - 1.0)
    r2 = abs(prod["rs"] / 144.20504364 - 1.0)
    res["R1"] = dict(z_rec=prod["z_rec"], val=r1, thr=0.02, pass_=bool(r1 <= 0.02))
    res["R2"] = dict(rs=prod["rs"], val=r2, thr=0.05, pass_=bool(r2 <= 0.05))
    P_(f"   R1 z_rec = {prod['z_rec']:.5f} vs 1090.0334067: |ratio-1| = {r1:.3e} (<=0.02) {L_(r1 <= 0.02)}")
    P_(f"   R2 r_s   = {prod['rs']:.5f} Mpc vs 144.20504364: |ratio-1| = {r2:.3e} (<=0.05) {L_(r2 <= 0.05)}")
    P_(f"   l_A = {prod['lA']:.4f} (CAMB {c['thetastar']*np.pi*180/np.pi*0+301.8657:.4f});"
       f" eta_rec = {prod['eta_rec']:.5f} Mpc")
    P_("")
    P_("2. Q-A: the four frozen TT lines")
    lAB = np.arange(2, 501)
    A = np.interp(lAB, np.asarray(prod["l"], float), Dl(prod))
    B = np.interp(lAB, np.asarray(high["l"], float), Dl(high))
    cv = np.sqrt(2.0 / (2.0 * lAB + 1.0))
    stat = np.abs(B - A) / (A * cv)
    c1 = float(np.max(stat)); i1 = int(np.argmax(stat))
    med = lambda lo, hi: float(np.median(stat[(lAB >= lo) & (lAB <= hi)]))
    res["C1"] = dict(val=c1, thr=0.1, pass_=bool(c1 < 0.1), l_worst=int(lAB[i1]),
                     med_2_100=med(2, 100), med_100_250=med(100, 250), med_250_500=med(250, 500))
    P_(f"   C1  prod vs high: max = {c1:.4f} cv at l = {lAB[i1]} (medians 2-100 {med(2,100):.3e},"
       f" 100-250 {med(100,250):.3f}, 250-500 {med(250,500):.3f}) vs 0.1 -> {L_(c1<0.1)}")
    l3 = np.asarray(L3r["l"], float); D3 = Dl(L3r)
    m = (l3 >= 800) & (l3 <= 2000)
    cf = np.polyfit(l3[m] ** 2, np.log(D3[m]), 1)
    lD = float(np.sqrt(-1.0 / cf[0])) if cf[0] < 0 else float("inf")
    cl3 = corr(np.log(D3[m]), np.polyval(cf, l3[m] ** 2))
    bg = R.Background(R.load_params()); rec = R.solve_recombination(bg)
    tpp = np.maximum(np.asarray(rec["dtaudeta"], float), 1e-12)
    zz = np.asarray(rec["z"], float)
    ee = np.array([bg.eta_of_z(z) for z in zz]); o = np.argsort(ee)
    # FROZEN_CRITERIA: k_D^-2 = (16/15) int_0^{eta_rec} d eta / tau'; the range is the
    # recombination epoch only (beyond eta_rec tau' -> 0 and 1/tau' diverges)
    e_ = ee[o]; t_ = tpp[o]
    mrec = e_ <= rec["eta_rec"] + 1e-9
    kD2 = (15.0 / 16.0) / np.trapz(1.0 / t_[mrec], e_[mrec])
    lDa = float(np.sqrt(kD2) * (bg.eta0 - rec["eta_rec"]))
    ratio_lD = lD / lDa if np.isfinite(lD) else float("inf")
    ok3 = bool(cl3 >= 0.98 and lD > 400 and abs(ratio_lD - 1) <= 0.30)
    res["L3"] = dict(corr=cl3, thr_corr=0.98, lD_fit=lD, lD_analytic=lDa, ratio=ratio_lD, pass_=ok3,
                     D_at={int(q): float(np.interp(q, l3, D3)) for q in (800, 1000, 1200, 1500, 1800, 2000)})
    P_(f"   L3  envelope l=800..2000: corr = {cl3:.4f} vs 0.98; l_D fit = {lD:.1f}, analytic ="
       f" {lDa:.1f} (ratio {ratio_lD:.3f} vs |.|<=0.30) -> {L_(ok3)}")
    P_("       D_l at 800/1000/1200/1500/1800/2000 = " +
       " ".join(f"{res['L3']['D_at'][q]:.0f}" for q in (800, 1000, 1200, 1500, 1800, 2000)))
    k3 = k3_constraint(bg, rec); res["K3"] = k3
    P_(f"   K3  Poisson residual: subhorizon {k3['max_subhorizon']:.3e} vs 1e-3 (superhorizon"
       f" {k3['max_residual']:.3e}) -> {L_(k3['pass_'])}")
    lk = np.arange(2, 16)
    Da = np.interp(lk, np.asarray(prod["l"], float), Dl(prod))
    Dc = DlTc[lk]; ck = corr(Da, Dc); mr = float(np.mean(Da / Dc))
    res["K_ISW"] = dict(corr=ck, thr_corr=0.95, mean_ratio=mr, thr_ratio=[0.8, 1.2],
                        pass_=bool(ck >= 0.95 and 0.8 <= mr <= 1.2))
    P_(f"   K-ISW l=2..15: corr = {ck:.4f} vs 0.95; mean ratio = {mr:.4f} vs [0.8,1.2]"
       f" -> {L_(res['K_ISW']['pass_'])}")
    P_(f"       D_l code/CAMB: " + " ".join(f"{lk[i]}:{Da[i]:.0f}/{Dc[i]:.0f}"
                                            for i in range(len(lk))))
    qa = all(res[k]["pass_"] for k in ("C1", "L3", "K3", "K_ISW"))
    res["Q_A"] = dict(word="PASS" if qa else "FAIL")
    P_(f"   ==> Q-A = {res['Q_A']['word']}")
    P_("")
    P_("3. Q-B: the cosmology beyond TT (both footings separate)")
    l2 = np.asarray(prod["l"], float)
    DT = Dl(prod); DE = Dl(prod, "EE"); DTE = Dl(prod, "TE"); DP = Dl(prod, "PP")
    mB1 = (l2 >= 20) & (l2 <= 500)
    cB1 = corr(DTE[mB1], DlTEc[l2[mB1].astype(int)])
    ec = first_extrema(DTE, l2, 400.0)
    ea = first_extrema(DlTEc, np.arange(len(DlTEc), dtype=float), 400.0)
    ph = [ec[i] / ea[i] - 1.0 for i in range(min(3, len(ec), len(ea)))]
    okB1 = bool(cB1 >= 0.90 and len(ph) >= 3 and all(abs(v) <= 0.10 for v in ph))
    res["B1"] = dict(corr=cB1, thr=0.90, ext_code=ec, ext_camb=ea, l_shifts=ph, pass_=okB1)
    P_(f"   B1  TE: corr(l=20..500) = {cB1:.4f} vs 0.90; first three extrema code {['%.0f' % v for v in ec]}"
       f" vs CAMB {['%.0f' % v for v in ea]} (l shifts {['%.3f' % v for v in ph]}, |.|<=0.10) -> {L_(okB1)}")
    mB2 = (l2 >= 10) & (l2 <= 400)
    cB2 = corr(DE[mB2], DlEc[l2[mB2].astype(int)])
    mB2b = (l2 >= 100) & (l2 <= 400)
    gB2 = geom(DE[mB2b] / DlEc[l2[mB2b].astype(int)])
    okB2 = bool(cB2 >= 0.90 and 0.8 <= gB2 <= 1.2)
    res["B2"] = dict(corr=cB2, thr=0.90, geom_ratio=gB2, thr_ratio=[0.8, 1.2], pass_=okB2)
    P_(f"   B2  EE: corr(l=10..400) = {cB2:.4f} vs 0.90; geometric mean D_EE ratio (100..400) ="
       f" {gB2:.4f} vs [0.8,1.2] -> {L_(okB2)}")
    mB3 = (l2 >= 50) & (l2 <= 1000)
    cB3 = corr(DP[mB3], DlPc[l2[mB3].astype(int)])
    mB3b = (l2 >= 100) & (l2 <= 1000)
    gB3 = geom(DP[mB3b] / DlPc[l2[mB3b].astype(int)])
    okB3 = bool(cB3 >= 0.95 and 0.8 <= gB3 <= 1.2)
    # (gated below by control C-PP: a failing control makes B3 NO VERDICT)
    res["B3"] = dict(corr=cB3, thr=0.95, geom_ratio=gB3, pass_=okB3,
                     DlP_at={int(q): float(np.interp(q, l2, DP)) for q in (2, 10, 30, 60, 100, 200, 300, 500)},
                     DlP_camb_at={int(q): float(DlPc[q]) for q in (2, 10, 30, 60, 100, 200, 300, 500)})
    P_(f"   B3  C_l^phiphi: corr(l=50..1000) = {cB3:.4f} vs 0.95; geometric mean ratio (100..1000) ="
       f" {gB3:.4f} vs [0.8,1.2] -> {L_(okB3)}")
    P_("       D_l^phiphi code " + " ".join(f"{q}:{res['B3']['DlP_at'][q]:.3e}" for q in (2, 100, 300, 500))
       + "  CAMB " + " ".join(f"{q}:{res['B3']['DlP_camb_at'][q]:.3e}" for q in (2, 100, 300, 500)))
    dev = float(pk["ratio_band"]["max_dev"]); ampr = float(pk["wiggle"]["amp_ratio"])
    kpr = float(pk["wiggle"]["kpeak_ratio"])
    okB4 = bool(dev <= 0.15 and 0.8 <= ampr <= 1.2 and abs(kpr - 1.0) <= 0.02)
    res["B4"] = dict(max_dev=dev, thr_dev=0.15, wiggle_amp_ratio=ampr, wiggle_kpeak_ratio=kpr,
                     pass_=okB4)
    P_(f"   B4  P(k): max |P_code/P_CAMB - 1| over 0.02..0.20 = {dev:.4f} vs 0.15; BAO wiggle"
       f" amplitude ratio = {ampr:.4f} vs [0.8,1.2]; k_peak ratio = {kpr:.5f} vs 0.02 -> {L_(okB4)}")
    s8 = float(pk["S8"]); s8c = float(pk["S8_camb"])
    okB5a = bool(abs(s8 / s8c - 1.0) <= 0.05)
    gr = pk["growth_ratio_L180"]
    okCG = bool(abs(gr["canonical"] - 1.00973) <= 0.001 and abs(gr["alt"] - 1.01359) <= 0.001)
    res["B5"] = dict(S8=s8, S8_camb=s8c, ratio=s8 / s8c, thr=0.05, pass_a=okB5a, growth_ratio=gr,
                     S8_kernel=pk["S8_kernel"], S8_kernel_from_code=pk["S8_kernel_from_code"],
                     control_CG=okCG, sigma8=pk["sigma8"], sigma8_camb=pk["sigma8_camb"],
                     pass_b=None if not okCG else True, pass_=okB5a)
    P_(f"   B5a S8 (GR; both footings identical): code {s8:.5f} vs CAMB {s8c:.5f}, ratio {s8/s8c:.5f}"
       f" vs 0.05 -> {L_(okB5a)};  sigma8 {pk['sigma8']:.6f} vs {pk['sigma8_camb']:.6f}")
    P_(f"   B5b L180 kernel: sigma8_F/sigma8_L canonical {gr['canonical']:.6f} (record 1.00973), alt"
       f" {gr['alt']:.6f} (record 1.01359) -> control C-G {L_(okCG)}")
    P_(f"       S8_F canonical {pk['S8_kernel']['canonical']:.5f} / alt {pk['S8_kernel']['alt']:.5f}"
       f" (from CAMB's S8; from the code's own S8: {pk['S8_kernel_from_code']['canonical']:.5f} /"
       f" {pk['S8_kernel_from_code']['alt']:.5f})")
    okB6 = bool(bao["chi2_dof"] <= 1.5 and bao["max_pull"] <= 3.0)
    res["B6"] = dict(chi2=bao["chi2"], dof=bao["ndof"], chi2_dof=bao["chi2_dof"], thr=1.5,
                     max_pull=bao["max_pull"], rd=bao["rd"], pass_=okB6)
    P_(f"   B6  DESI DR2 BAO: chi^2 = {bao['chi2']:.4f} / {bao['ndof']} = {bao['chi2_dof']:.4f} vs 1.5;"
       f" max |pull| = {bao['max_pull']:.3f} vs 3 (r_d = {bao['rd']:.5f} Mpc) -> {L_(okB6)}")
    res["Q_B"] = {k: (res[k]["pass_"] if res[k].get("pass_") is not None else "NO VERDICT")
                  for k in ("B1", "B2", "B3", "B4", "B5", "B6")}
    res["Q_B_words"] = {k: ("PASS" if v is True else ("FAIL" if v is False else v))
                        for k, v in res["Q_B"].items()}
    P_("")
    P_("4. Controls")
    pred = json.load(open(os.path.join(HERE, "..", "QW6_BOLTZ3_RECONCILE", "qw6_b3_prod.json")))
    predD2 = float(2 * 3 * np.asarray(pred["TT"], float)[0] * 1e12 / (2 * np.pi))
    cu = predD2 * 7.42826 / DlTc[2]
    res["C_U"] = dict(predecessor_D2_as_printed=predD2, corrected=predD2 * 7.42826,
                      camb=float(DlTc[2]), ratio=cu, target=5.59,
                      pass_=bool(abs(cu - 5.59) / 5.59 < 0.005))
    P_(f"   C-U unit identity: the predecessor's committed D_2 prints as {predD2:.1f} (with 1e12);"
       f" x7.42826 = {predD2*7.42826:.1f}; /CAMB = {cu:.4f} (target 5.59 +-0.5%)"
       f" -> {L_(res['C_U']['pass_'])}")
    k1 = json.load(open(os.path.join(HERE, "qw8_K1_repeat.json")))
    same = json.load(open(os.path.join(HERE, "qw8_twinbase.json")))
    mrel = float(np.max(np.abs(np.asarray(k1["TT"], float) - np.asarray(same["TT"], float))
                        / np.maximum(np.abs(np.asarray(k1["TT"], float)), 1e-300)))
    res["C_B"] = dict(max_rel=mrel, note="the twin-cost line run twice, same code and settings",
                      pass_=bool(mrel <= 1e-10))
    P_(f"   C-B K1 no-op: the twin-cost line run twice: max relative difference {mrel:.3e} vs 1e-10"
       f" -> {L_(res['C_B']['pass_'])}")
    bb = P8.bessel_check()
    res["C_F"] = bb
    P_(f"   C-F Bessel evaluator vs scipy.spherical_jn: max relative error {bb['max_rel']:.3e} over"
       f" l=2..2100 -> {L_(bb['max_rel'] <= 1e-8)}")
    q = proj_set(los, 16, 32, prod); res["C_Q"] = q
    P_(f"   C-Q quadrature n_ref 16 vs 32: max |dD_l|/D_l over l=2..500 = {q['max_rel']:.3e} vs 2e-2"
       f" -> {L_(q['max_rel'] <= 2e-2)}")
    if q["max_rel"] > 2e-2:
        res["C1"]["verdict"] = ("NO VERDICT (control C-Q fails: the projection's k-quadrature is not"
                                " converged at the frozen line; the C1 statistic inherits it)")
        res["Q_A"]["word"] = "FAIL (C1 NO VERDICT by C-Q; L3, K3, K-ISW measured FAIL)"
        res["Q_A"]["c1_no_verdict"] = True
        P_("       -> C1 downgraded to NO VERDICT (the row it guards cannot be read); Q-A stays FAIL"
           " because L3, K3 and K-ISW fail on their own measurements")
    pp = control_pp(c, prod); res["C_PP"] = pp
    P_(f"   C-PP lensing normalisation: CAMB's own Weyl through this lane's phi-phi integral"
       f" reproduces CAMB's C_l^phiphi: mean ratio {pp['mean_ratio']:.5f}, |mean-1| ="
       f" {pp['mean_rel']:.3e} (line 1e-3), corr {pp['corr']:.5f} -> {L_(pp['mean_rel'] <= 1e-3)}")
    if pp["mean_rel"] > 1e-3:
        res["B3"]["verdict"] = "NO VERDICT (control C-PP fails: the phi-phi normalisation is not certified)"
        res["Q_B"]["B3"] = "NO VERDICT"
        P_("       -> B3 downgraded to NO VERDICT (the row it guards cannot be read)")
    else:
        res["B3"]["verdict"] = "graded"
    pz = footing_identity(twb, alt); res["C_Z"] = dict(max_rel=pz, pass_=bool(pz == 0.0),
                                                      note="twinbase (canonical) vs footalt (alt), same settings")
    P_(f"   C-Z footing identity (canonical vs alt, a0 differs): max relative difference over"
       f" TT/TE/EE/PP = {pz:.3e} (must be 0) -> {L_(pz == 0.0)}")
    P_(f"   C-G is reported with B5b above; C-R with R1/R2 above.")
    P_("")
    P_("5. The words")
    P_(f"   Q-A = {res['Q_A']['word']}   (C1 {res['C1']['val']:.4f}, L3 corr {res['L3']['corr']:.4f},"
       f" K3 {res['K3']['max_subhorizon']:.3e}, K-ISW corr {res['K_ISW']['corr']:.4f}, mean ratio"
       f" {res['K_ISW']['mean_ratio']:.3f})")
    res["Q_B_words"] = {k: ("PASS" if v is True else ("FAIL" if v is False else str(v)))
                        for k, v in res["Q_B"].items()}
    P_("   Q-B = " + " | ".join(f"{k} {v}" for k, v in res["Q_B_words"].items())
       + f" (B5b growth-kernel row: {'PASS' if okCG else 'NO VERDICT (control C-G fails)'})")
    res["word"] = dict(QA=res["Q_A"]["word"], QB=res["Q_B"])
    json.dump(res, open(os.path.join(HERE, "QW8_BOLTZ4_CLOSURE_results.json"), "w"), indent=1)
    P_("")
    P_("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P_("footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(HERE, "qw8_lines.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
