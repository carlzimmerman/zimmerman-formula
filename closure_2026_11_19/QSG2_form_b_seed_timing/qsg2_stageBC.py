#!/usr/bin/env python3
"""QSG2 stages B + C: Sheth-Tormen first-halo timing in V = 1/n_LRD, seed growth to z_obs, TIMING labels at the cold
reference (top-hat, primary), TIED / SEPARATED vs Planck 2018 LCDM, and the mu_K coldness scan (sharp-k, cut spectra).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage: nice -n 15 python3 qsg2_stageBC.py            -> qsg2_results.json, qsg2_stageBC.out
       QSG2_MUTATE=1 nice -n 15 python3 qsg2_stageBC.py -> planted TPA1 mu_K = 1e3 in the primary path;
                                                          qsg2_results_MUTATE.json, qsg2_stageBC_MUTATE.out"""
import os, json, math
import numpy as np
import qsg2_lib as L

MUTATE = os.environ.get("QSG2_MUTATE", "0") == "1"; SUF = "_MUTATE" if MUTATE else ""
log = L.Log(L.HERE / f"qsg2_stageBC{SUF}.out"); log(f"QSG2 stages B+C{SUF}. {L.NOTE}")
ka = json.load(open(L.HERE / "qsg2_ka.json")); kaA = json.load(open(L.HERE / "qsg2_stageA.json"))
CH = {"LIGHT": (1e2, 2e3), "HEAVY-4": (1e4, 1e4), "HEAVY-5": (1e5, 1e4)}       # seed mass, T_vir threshold


def ctx(name):
    s = L.camb_spectra(name); c = L.cosmo(name)
    return dict(name=name, spec=s, Pg=L.P_on_grid(s), z=list(s["z"]), h=c["h"], Om=float(s["omega_m_tot"]),
                OL=float(s["OL"]), rho=L.RHO_CRIT_H2 * float(s["omega_cb"]))


def n_curve(ncum, T, cx):
    Mmin = np.array([L.M_of_T(T, z, cx["h"], cx["Om"], cx["OL"]) for z in L.Z_FINE])
    lnc = np.log(np.maximum(ncum, 1e-300))
    return np.exp(np.array([np.interp(math.log(m), L.LNM, row) for m, row in zip(Mmin, lnc)])), Mmin


def zfirst(ncurve, nlrd):
    idx = np.where(ncurve >= nlrd)[0]
    return float(L.Z_FINE[idx[0]]) if len(idx) else None


def timing(cx, Pg, filt):
    sig = L.sigma_tophat(Pg, cx["rho"]) if filt == "tophat" else L.sigma_sharpk(Pg, cx["rho"])
    ncum = L.n_cum_fine(sig, cx["z"], cx["rho"])
    curves = {T: n_curve(ncum, T, cx) for T in (2e3, 1e4)}
    out = {}
    for ch, (Ms, T) in CH.items():
        for nl in L.NLRD:
            zf = zfirst(curves[T][0], nl)
            cell = dict(z_first=zf, M_halo=(float(curves[T][1][list(L.Z_FINE).index(zf)]) if zf is not None else None))
            for D in L.DUTIES:
                lm = L.log_M_reached(Ms, zf, cx["spec"], D); cell[f"logM_D{D}"] = lm
                cell[f"met_D{D}"] = {str(t): (lm is not None and lm >= t) for t in L.TARGETS}
            for lam in (2.0, 5.0):
                cell[f"logM_superEdd{lam}"] = L.log_M_reached(Ms, zf, cx["spec"], 1.0, lam)
            out[f"{ch}|{nl:g}"] = cell
    host = {f"{nl:g}": L.n_above(ncum, L.Z_OBS, 1e10) / nl for nl in L.NLRD}
    return out, host


def label(t, ch, D=1.0, target=L.HEADLINE):
    m = [t[f"{ch}|{nl:g}"][f"met_D{D}"][str(target)] for nl in L.NLRD]
    return "MET" if all(m) else ("NOT MET" if not any(m) else ("SPLIT" if m[0] else "SPLIT (reversed)"))


res = {"note": L.NOTE, "mutate": MUTATE, "KA_gates": {}, "cold": {}, "lcdm": {}, "labels": {}, "scan": {}}
gates = dict(KA1_ratio=all(v["pass_"] for v in kaA["KA1_ratio"].values()), KA2=ka["KA2"]["pass_"],
             KA3=ka["KA3"]["pass_"], KA4=ka["KA4"]["pass_"])
lc = ctx("lcdm"); tl, hl = timing(lc, lc["Pg"], "tophat"); res["lcdm"] = dict(timing=tl, host_N=hl)
log("LCDM (Planck 2018, top-hat): " + "; ".join(f"{k} z {v['z_first']} logM(D1) {v['logM_D1.0'] and round(v['logM_D1.0'], 2)}" for k, v in tl.items()))
log(f"LCDM host N(>1e10, z_obs) in V: {hl}")

for foot in ("canonical", "alt"):
    cx = ctx(foot); rt = np.load(L.PARTS / f"ratio_{foot}.npz"); zode = list(rt["z"])
    Pprim = cx["Pg"]
    if MUTATE:
        Pprim = L.apply_ratio(cx["Pg"], rt[f"tpa1|{1e3:.6e}"], zode, cx["z"])
        log(f"MUTATE: {foot} cold reference replaced by TPA1 mu_K = 1e3 in the primary path")
    t, host = timing(cx, Pprim, "tophat")
    res["cold"][foot] = dict(timing=t, host_N=host)
    log(f"{foot} cold reference (top-hat): " + "; ".join(f"{k} z {v['z_first']} logM(D1) {v['logM_D1.0'] and round(v['logM_D1.0'], 2)} (D0.5) {v['logM_D0.5'] and round(v['logM_D0.5'], 2)}" for k, v in t.items()))
    log(f"{foot} host N(>1e10, z_obs) in V: {host}")
    labs = {}
    for ch in CH:
        lab = label(t, ch)
        grid = {f"D{D}|{tg}": label(t, ch, D, tg) for D in L.DUTIES for tg in L.TARGETS}
        dz = [abs(math.log1p(t[f"{ch}|{nl:g}"]["z_first"] or 0) - math.log1p(tl[f"{ch}|{nl:g}"]["z_first"] or 0)) for nl in L.NLRD]
        dm = [abs((t[f"{ch}|{nl:g}"]["logM_D1.0"] or -99) - (tl[f"{ch}|{nl:g}"]["logM_D1.0"] or -99)) for nl in L.NLRD]
        tied = all(x <= 0.05 for x in dz) and all(x <= 0.30 for x in dm) and lab == label(tl, ch)
        labs[ch] = dict(TIMING=lab, grid=grid, vs_LCDM="TIED" if tied else "SEPARATED", dlnz=dz, dlogM=dm,
                        LCDM_TIMING=label(tl, ch))
        log(f"  LABEL {foot} {ch}: TIMING {lab}; vs LCDM {labs[ch]['vs_LCDM']} (|dln(1+z)| {max(dz):.3f}, |dlogM| {max(dm):.3f}); grid {grid}")
    res["labels"][foot] = labs
    if MUTATE: continue
    # ---------------- mu_K scan (sharp-k), KA1 z_first part, filter caveat, nonlinear line
    tref_sk, _ = timing(cx, cx["Pg"], "sharpk")
    sc = {"ref_sharpk": tref_sk, "inf": {}, "cells": {}, "mu_min": {}, "mu_tie": {}}
    ka1 = True
    for br in ("poly", "tpa1", "tpa1all"):
        ti, _ = timing(cx, L.apply_ratio(cx["Pg"], rt[f"{br}|inf"], zode, cx["z"]), "sharpk"); sc["inf"][br] = ti
        for key in ti:
            a_, b_ = ti[key]["z_first"], tref_sk[key]["z_first"]
            if (a_ is None) != (b_ is None) or (a_ is not None and abs(a_ - b_) > 0.01 + 1e-9): ka1 = False
    sc["KA1_zfirst_pass"] = ka1
    log(f"KA1 z_first {foot}: mu_K 1e14 reproduces the sharp-k reference to 0.01 in every channel: {'PASS' if ka1 else 'FAIL'}")
    for br in ("poly", "tpa1", "tpa1all"):
        for mu in L.MU_GRID:
            tm, _ = timing(cx, L.apply_ratio(cx["Pg"], rt[f"{br}|{mu:.6e}"], zode, cx["z"]), "sharpk")
            sc["cells"][f"{br}|{mu:.6e}"] = {k: dict(z_first=v["z_first"], logM_D1=v["logM_D1.0"], met=v["met_D1.0"]) for k, v in tm.items()}
        for ch in CH:
            for nl in L.NLRD:
                key = f"{ch}|{nl:g}"
                if not tref_sk[key]["met_D1.0"][str(L.HEADLINE)]:
                    sc["mu_min"][f"{br}|{key}"] = dict(mu_min=None, word="N/A (not met at reference)"); continue
                met = [sc["cells"][f"{br}|{mu:.6e}"][key]["met"][str(L.HEADLINE)] for mu in L.MU_GRID]
                mmin = None
                for i in range(len(L.MU_GRID)):
                    if all(met[i:]): mmin = L.MU_GRID[i]; break
                if mmin is None: word = "NONE IN GRID (> 1e8)"
                elif mmin < L.LINES["cmb_lensing_jeans"]: word = "BELOW CMB-LENSING LINE" if i > 0 else "<= 1e2, BELOW CMB-LENSING LINE"
                elif mmin <= L.LINES["bbn"]: word = "BETWEEN CMB AND BBN LINES"
                else: word = "ABOVE BBN LINE"
                sc["mu_min"][f"{br}|{key}"] = dict(mu_min=mmin, word=word)
                zr = tref_sk[key]["z_first"]
                tie = [mu for mu in L.MU_GRID if all(
                    sc["cells"][f"{br}|{m2:.6e}"][key]["z_first"] is not None and
                    abs(math.log1p(sc["cells"][f"{br}|{m2:.6e}"][key]["z_first"]) - math.log1p(zr)) <= 0.05
                    for m2 in L.MU_GRID if m2 >= mu)]
                sc["mu_tie"][f"{br}|{key}"] = min(tie) if tie else None
                log(f"  mu_K,min {foot} {br} {key}: {mmin if mmin is None else f'{mmin:.3e}'} -> {word}; tie with reference at mu_K >= {sc['mu_tie'][f'{br}|{key}']}")
    # filter caveat and nonlinear line
    sc["filter_caveat"] = {k: dict(tophat=t[k]["z_first"], sharpk=tref_sk[k]["z_first"]) for k in t}
    nl_line = {}
    for k, v in t.items():
        if v["z_first"] is None: continue
        r = L.r_vir_phys_kpc(v["M_halo"], v["z_first"], cx["h"], cx["Om"], cx["OL"])
        nl_line[k] = dict(M_halo=v["M_halo"], r_vir_pc=r * 1e3, mu_vir_per_Mpc=1e3 / r)
    sc["nonlinear_line"] = nl_line
    log(f"  filter caveat {foot} (z_first top-hat / sharp-k): " + "; ".join(f"{k} {v['tophat']}/{v['sharpk']}" for k, v in sc["filter_caveat"].items()))
    log(f"  nonlinear line {foot} (mu_K = 1/r_vir,phys): " + "; ".join(f"{k} {v['mu_vir_per_Mpc']:.2e}" for k, v in nl_line.items()))
    res["scan"][foot] = sc
    gates[f"KA1_zfirst_{foot}"] = ka1

res["KA_gates"] = gates; res["all_KA_pass"] = all(gates.values())
log(f"KA gates: {gates} -> {'ALL PASS' if res['all_KA_pass'] else 'NOT ALL PASS: labels void'}")
if MUTATE:
    base = json.load(open(L.HERE / "qsg2_results.json"))["labels"]
    flips = {foot: [ch for ch in CH if base[foot][ch]["TIMING"] != res["labels"][foot][ch]["TIMING"]] for foot in ("canonical", "alt")}
    res["mutate_flips"] = flips; res["MUTATE_pass"] = all(len(v) >= 1 for v in flips.values())
    log(f"MUTATE: flipped headline labels {flips} -> {'PASS' if res['MUTATE_pass'] else 'FAIL'}")
json.dump(res, open(L.HERE / f"qsg2_results{SUF}.json", "w"), indent=1, default=float)
log.close()
