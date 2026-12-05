#!/usr/bin/env python3
"""DR4FM1 data stages (criteria sections 7-9, 11).  The ONLY script that forms data velocities.
  --stage train : TRAINING-half statistics only; diagnosis, fit, components, R-flat.  (runs whatever the calibration says)
  --stage valid : HELD-OUT-half statistics; V1, V2 (only if the calibration passed); PIT information from REPD skies.
  --stage wide  : wide statistics; prediction, A per template, second path, words (only if calibration and V1/V2 passed).
POST HOC (earlier lanes saw these velocities), information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on
both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os
import numpy as np
from scipy import stats as sst
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fm1_lib as F  # noqa: E402
import fm1_emu as M  # noqa: E402

TL = list(F.TEMPLATES)
FIT_STATE = os.path.join(F.WORK, "fit_train_data.json")


def data_arrays():
    vt, rw = {}, {}
    for t in F.TAGS:
        vt[t], rw[t] = F.data_vt(t)
    return vt, rw


def restore_fit(E):
    st = json.load(open(FIT_STATE))
    ft = M.Fit(E, np.array(st["s_train"]))
    ft.uhat = np.array(st["uhat"]); ft.Su = np.array(st["Su"]); ft.chi2 = st["chi2"]
    ft.Sth = np.array(st["Sth"])
    return ft, st


def stage_train():
    cf = F.load_config()
    vt, rw = data_arrays()
    s = F.close_stats(cf, vt, rw, "train")
    del vt
    E = M.Emu()
    L = [F.HDR, "DR4FM1 step 3: TRAINING half (12,745 window pairs). Held-out and wide velocities not used.", ""]
    out = {"hdr": F.HDR, "s_train": s.tolist()}
    names = F.close_names()
    # diagnosis at the prior centre
    uc = F.to_unit(F.theta_of(F.CENTRE))
    sd = np.sqrt(np.diag(E.block(M.IT)))
    z0 = (s - E.mu(uc)[M.IT]) / sd
    out["diag_z_centre"] = dict(zip(names, z0.tolist()))
    L.append("Diagnosis: training statistics vs the model at the prior centre (z = (data - model) / sigma_sky):")
    for n_, z_, v_ in zip(names, z0, s):
        L.append(f"  {n_:22s} data {v_:+.4f}  model {E.mu(uc)[M.IT][names.index(n_)]:+.4f}  z {z_:+.2f}")
    r = s - E.mu(uc)[M.IT]
    c2c = float(r @ np.linalg.inv(E.block(M.IT)) @ r) * M.hartlap(E.N, E.nf, M.NC)
    L.append(f"  chi2 at the prior centre: {c2c:.1f} on 41 statistics")
    out["chi2_centre"] = c2c
    # main fit
    ft = M.Fit(E, s).run().hessian()
    th = ft.theta(); sth = np.sqrt(np.diag(ft.Sth))
    prior_part = M.prior_chi2(th)
    out.update(uhat=ft.uhat.tolist(), Su=ft.Su.tolist(), Sth=ft.Sth.tolist(), chi2=ft.chi2,
               theta_hat=dict(zip(F.PNAMES, th.tolist())), sig_theta=dict(zip(F.PNAMES, sth.tolist())),
               chi2_data_part=ft.chi2 - prior_part, p_train=float(sst.chi2.sf(ft.chi2 - prior_part, 41 - 9)))
    L.append("")
    L.append(f"Fit: chi2_min {ft.chi2:.2f} (statistics part {ft.chi2 - prior_part:.2f} on 41 - 9 dof, p {out['p_train']:.3g}; "
             f"prior part {prior_part:.2f})")
    corr = ft.Sth / np.outer(sth, sth)
    for j, k in enumerate(F.PNAMES):
        L.append(f"  {k:6s} = {th[j]:.4f} +- {sth[j]:.4f}")
    out["corr"] = corr.tolist()
    rz = (s - E.mu(ft.uhat)[M.IT]) / sd
    out["z_fit"] = dict(zip(names, rz.tolist()))
    big = ", ".join(f"{n_} {z_:+.1f}" for n_, z_ in zip(names, rz) if abs(z_) > 2)
    L.append("  residual z at the fit beyond 2: " + (big if big else "none"))
    # components asked for
    L.append("")
    L.append("Which components the data ask for (Delta chi2 with the component fixed at its off value; ASKED FOR >= 9, NOT ASKED FOR < 4):")
    offv = dict(f=0.0, muP=5.03, gq=0.0, bbl=0.0, ms=0.958, zp=0.036, alpha=1.39, es=1.0, nd=0.0)
    comp = {}
    for j, k in enumerate(F.PNAMES):
        uo = F.to_unit(np.where(np.arange(F.NPAR) == j, offv[k], th))[j]
        f2 = M.Fit(E, s, fixed={j: float(uo)}).run(starts=[ft.uhat, F.to_unit(F.theta_of(F.CENTRE))])
        dc = f2.chi2 - ft.chi2
        w = "ASKED FOR" if dc >= 9 else ("NOT ASKED FOR" if dc < 4 else "WEAK")
        pull = None
        pr = F.PAR[j][3]
        if pr[0] == "gauss":
            pull = (th[j] - pr[1]) / pr[2]
        comp[k] = dict(off=offv[k], dchi2=dc, word=w, pull=pull)
        L.append(f"  {k:6s} off {offv[k]}: Delta chi2 {dc:7.2f} -> {w}" + (f"  (pull {pull:+.2f} prior sd)" if pull is not None else ""))
    out["components"] = comp
    # R-flat
    fr = M.Fit(E, s, priors=False).run().hessian()
    thr = fr.theta(); sr = np.sqrt(np.diag(fr.Sth))
    out["Rflat"] = dict(theta=dict(zip(F.PNAMES, thr.tolist())), sig=dict(zip(F.PNAMES, sr.tolist())), chi2=fr.chi2)
    L.append("")
    L.append("R-flat (Gaussian priors replaced by the flat box; information): " +
             ", ".join(f"{k} {a:.4f} +- {b:.4f}" for k, a, b in zip(F.PNAMES, thr, sr)) + f"; chi2 {fr.chi2:.2f}")
    jm, jz = F.PNAMES.index("ms"), F.PNAMES.index("zp")
    ms_d = abs(thr[jm] - 1) / sr[jm]; zp_d = abs(thr[jz] - 0.036) / sr[jz]
    if ms_d >= 3 and zp_d < 2:
        scale = "a mass scale"
    elif zp_d >= 3 and ms_d < 2:
        scale = "a distance scale"
    elif ms_d < 2 and zp_d < 2:
        scale = "neither (absorbed by other components)"
    else:
        scale = "not separable"
    out["flat_scale_word"] = dict(word=scale, ms_dist_sigma=ms_d, zp_dist_sigma=zp_d)
    L.append(f"The flat ~4 % scale (section 7 rule on R-flat): {scale} (ms {ms_d:.1f} sigma from 1; zp {zp_d:.1f} sigma from 0.036)")
    L.append("")
    L.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    json.dump(json.loads(M.jdump(out)), open(FIT_STATE, "w"))
    open(os.path.join(F.HERE, "fm1_train.json"), "w").write(M.jdump(out))
    open(os.path.join(F.HERE, "fm1_train.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def cal_ok():
    c = json.load(open(os.path.join(F.HERE, "fm1_cal.json")))
    return bool(c["all_pass"]), c


def stage_valid():
    ok, cal = cal_ok()
    if not ok:
        print("Calibration failed: no held-out data step (criteria section 10).")
        return
    cf = F.load_config()
    vt, rw = data_arrays()
    s = F.close_stats(cf, vt, rw, "held")
    E = M.Emu()
    ft, st = restore_fit(E)
    v = M.validate(E, ft, s)
    N95 = cal["N95"]
    v1 = v["p"] >= 0.05; v2 = v["n2"] <= N95 and v["zmax"] <= 4
    names = F.close_names()
    L = [F.HDR, "DR4FM1 step 4: HELD-OUT half (13,098 window pairs), once.", "",
         f"V1: chi2 {v['chi2']:.2f} on {v['dof']} dof, p {v['p']:.4f} -> {'PASS' if v1 else 'FAIL'}",
         f"V2: {v['n2']} statistics with |z| > 2 (N95 = {N95}), max |z| {v['zmax']:.2f} -> {'PASS' if v2 else 'FAIL'}", ""]
    for n_, z_, x_ in zip(names, v["z"], s):
        L.append(f"  {n_:22s} held {x_:+.4f}  z {z_:+.2f}" + ("  <--" if abs(z_) > 2 else ""))
    out = {"hdr": F.HDR, "s_held": s.tolist(), "valid": v, "N95": N95, "V1": bool(v1), "V2": bool(v2), "pass": bool(v1 and v2)}
    # PIT information (REPD skies at theta-hat)
    import glob
    fs = sorted(glob.glob(os.path.join(F.WORK, "stats", "REPD_*.npz")))
    if fs:
        cnt = {t: np.zeros(cf[t]["n"]) for t in F.TAGS}; nn = 0
        for f in fs:
            z = np.load(f)
            for t in F.TAGS:
                cnt[t] += (z["vt_" + t] < vt[t])
            nn += 1
        uu = np.concatenate([(cnt[t] / nn)[cf[t]["held"] & (vt[t] < F.VTCAP)] for t in F.TAGS])
        h, _ = np.histogram(uu, bins=10, range=(0, 1.0000001))
        e = len(uu) / 10
        c2 = float(np.sum((h - e) ** 2 / e))
        out["PIT"] = dict(nsky=nn, hist=h.tolist(), chi2=c2, p=float(sst.chi2.sf(c2, 9)))
        L.append("")
        L.append(f"PIT information ({nn} REPD skies at theta-hat; held-out pairs): histogram {h.tolist()}, chi2 {c2:.1f} / 9 "
                 f"(p {out['PIT']['p']:.3g}; with {nn} draws per pair the PIT is discrete in steps of 1/{nn}; information only)")
    L.append("")
    L.append("VALIDATION " + ("PASSES" if out["pass"] else "FAILS: NO WORD (MODEL DOES NOT FIT THE NEWTONIAN WINDOW); step 5 not run"))
    L.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    open(os.path.join(F.HERE, "fm1_valid.json"), "w").write(M.jdump(out))
    open(os.path.join(F.HERE, "fm1_valid.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def stage_wide():
    ok, cal = cal_ok()
    va = json.load(open(os.path.join(F.HERE, "fm1_valid.json")))
    if not ok or not va["pass"]:
        print("Calibration or validation failed: wide pairs not run (criteria sections 8, 10).")
        return
    import fm1_second as S2
    cf = F.load_config()
    vt, rw = data_arrays()
    sw = F.wide_stats(cf, vt)
    E = M.Emu()
    ft, st = restore_fit(E)
    w = M.wide(E, ft, sw, TL)
    sec = S2.Second()
    S = np.concatenate([np.array(st["s_train"]), np.array(va["s_held"]), sw])
    a2 = sec.chain(S, TL)
    L = [F.HDR, "DR4FM1 step 5: the wide pairs (2-30 kAU, 23,769 pairs), once, with theta-hat frozen and no gravity parameter.", "",
         "| sample | bin kAU | measured excess | predicted (companions + nuisances) | residual | sigma |", "|---|---|---|---|---|---|"]
    for i, nm in enumerate(F.wide_names()):
        t = nm[0]; j = int(nm.split("_w")[1].split("_")[0])
        L.append(f"| {t} | {F.SEP_WIDE[j]}-{F.SEP_WIDE[j + 1]} | {w['meas_exc'][i]:+.4f} | {w['pred_exc'][i]:+.4f} | "
                 f"{w['resid_exc'][i]:+.4f} | {w['sig'][i]:.4f} |")
    L.append("")
    L.append(f"GOF0 (companion-only prediction): chi2 {w['chi2_0']:.2f} / 14, p {w['p0']:.4f}")
    L.append("")
    words = {}
    for foot, Ts in F.FOOT_T.items():
        nw_reason = []
        for T in Ts:
            a = w["A"][T]; A2, s2 = a2[T]
            sp = abs(a["A"] - A2) <= 0.3 * a["sA"]
            a["second"] = dict(A2=A2, sA2=s2, pass_=bool(sp))
            if not sp:
                nw_reason.append(f"second implementation {T}")
            L.append(f"{foot} {T}: A = {a['A']:+.3f} +- {a['sA']:.3f} (z {a['z']:+.2f}); GOF_T chi2 {a['chi2']:.2f}/13 p {a['p']:.4f}; "
                     f"95 % UL {a['ul95']:.3f}; second path A2 {A2:+.3f} +- {s2:.3f} -> {'PASS' if sp else 'FAIL'}")
        if nw_reason:
            wd = "NO WORD (" + "; ".join(nw_reason) + ")"
        elif any(w["A"][T]["z"] >= 3 and w["A"][T]["p"] >= 0.05 for T in Ts):
            wd = "RESIDUAL PRESENT"
        elif all(abs(w["A"][T]["z"]) < 2 for T in Ts) and w["p0"] >= 0.05:
            wd = "NO RESIDUAL"
        elif w["p0"] < 0.05 and not any(w["A"][T]["z"] >= 3 for T in Ts):
            wd = "UNDECIDED (RESIDUAL NOT OF TEMPLATE SHAPE)"
        else:
            wd = "UNDECIDED"
        words[foot] = wd
        L.append(f"WORD {foot}: {wd}")
        L.append("")
    out = {"hdr": F.HDR, "s_wide": sw.tolist(), "wide": w, "words": words}
    L.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    open(os.path.join(F.HERE, "fm1_wide.json"), "w").write(M.jdump(out))
    open(os.path.join(F.HERE, "fm1_wide.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["train", "valid", "wide"])
    a = ap.parse_args()
    {"train": stage_train, "valid": stage_valid, "wide": stage_wide}[a.stage]()
