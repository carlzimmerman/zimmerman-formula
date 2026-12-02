#!/usr/bin/env python3
"""DR4NZ1 aggregation: reads the scratch nz1_raw.json written by nz1_run.py and the K2 file nz1_k2.json; applies the frozen
checks and words (FROZEN_CRITERIA.md, 9f3058983f); writes nz1_results.json / nz1_results.out here.
POST HOC, information only; statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/nz1")
FOOT = ("canonical", "alt")
REG_GAMMA = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
REG_NEWTON = {"canonical": 0.9919, "alt": 0.9794}
BINS = ["2-3", "3-5", "5-7", "7-10", "10-15", "15-20", "20-30"]
OUT = []


def P(s=""):
    print(s); OUT.append(s)


def main():
    raw = json.load(open(os.path.join(SCR, "nz1_raw.json")))
    k2 = json.load(open(os.path.join(HERE, "nz1_k2.json")))
    R = raw["R"]; RS = raw["realisations"]; D = raw["data"]; pre = raw["pre"]
    variants = list(RS[0].keys()); subsets = list(D["rb"].keys())
    rb = {v: {s: np.array([x[v]["rb"][s] for x in RS]) for s in subsets} for v in variants}          # R x 7
    sig = {s: np.array(D["sig"][s]) for s in subsets}
    meas = {s: np.array(D["rb"][s]) for s in subsets}
    w = {s: 1 / sig[s] ** 2 for s in subsets}
    def wm(a, s):
        return (a * w[s]).sum(-1) / w[s].sum()
    def mstat(a):
        return float(np.mean(a, 0)) if a.ndim == 1 else np.mean(a, 0), (np.std(a, 0, ddof=1) / math.sqrt(R))
    res = dict(R=R, pre=pre, K2=k2, K3=raw["K3"], n_subsets=raw["n_subsets"], sig_vt_terciles=raw["sig_vt_terciles"],
               sig_vt_median=raw["sig_vt_median"], G_faint_median=raw["G_faint_median"], noise_scale=raw["noise_scale"], vr_frac_available=raw.get("vr_frac_available"), data=D)
    P("noise scale: " + json.dumps(raw["noise_scale"]))
    P("DR4NZ1 -- Gaia measurement-noise bias of the DR4 wide-binary r_b and gamma_inf. POST HOC, INFORMATION ONLY; statistical errors only;")
    P("no registered label changes; a property of the estimator, not of gravity. kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
    P(f"R = {R} mock skies on the catalogue's own {raw['n_subsets']['all']} pairs.")
    # ---------------- checks
    P("\n[checks]")
    P(f"  copy identity (make_population lines): {pre['copy_identity']}; DP8 population identity: {pre['dp8_population_identity']}")
    P(f"  K0 conditional sampler vs brute force: " + "; ".join(f"{x['window'][0]}-{x['window'][1]} kAU {x['median_conditional']:.4f} vs {x['median_brute']:.4f} (z {x['z']:+.2f})" for x in pre["K0"]) + f" -> {'PASS' if pre['K0_PASS'] else 'FAIL'}")
    P(f"  K2 builder sigma(vtilde): idx2 {k2['n_idx2']} pairs (8769 candidates - {k2['n_flagged']} cones-literal flags); catalogue pairs failing the cut {k2['n_catalogue_fail']}; "
      f"set passing A_V + vtilde cut == catalogue: {k2['k2_ii_set_equal']} ({k2['n_pass_av_and_vt']}) -> {'PASS' if k2['K2_PASS'] else 'FAIL'}")
    P(f"  K3 measured r_b: {[round(x, 4) for x in D['rb']['all']]} -> {'PASS' if raw['K3'] else 'FAIL'}")
    dm = np.array(pre["delta_model"])
    n0m, n0e = mstat(rb["N0"]["all"])
    k1a = bool(np.all(np.abs(n0m) <= 3 * n0e + np.abs(dm)))
    P(f"  delta_model (DP8 model's own built-in noise term per bin): {np.round(dm, 4).tolist()}")
    P(f"  K1(a)/T1 noiseless r_b: {np.round(n0m, 4).tolist()} +- {np.round(n0e, 4).tolist()} -> {'PASS' if k1a else 'FAIL'}")
    gam = {f: {v: np.array([x[v]["gamma"][f]["all"][0] for x in RS]) for v in variants} for f in FOOT}
    k1b = {}
    for f in FOOT:
        g0 = gam[f]["N0"]
        k1b[f] = bool(abs(g0.mean() - REG_NEWTON[f]) <= 0.02)
        P(f"  K1(b) [{f}] noiseless gamma {g0.mean():.4f} +- {g0.std(ddof=1) / math.sqrt(R):.4f} (SD {g0.std(ddof=1):.4f}) vs record {REG_NEWTON[f]} -> {'PASS' if k1b[f] else 'FAIL'}")
    t2d = rb["T2"]["all"] - rb["f1.0"]["all"]
    t2 = bool(np.all(t2d.mean(0) > 0))
    P(f"  T2 noise doubled, paired r_b rise: {np.round(t2d.mean(0), 4).tolist()} -> {'PASS' if t2 else 'FAIL'}")
    t3d = rb["T3"]["all"] - rb["f1.0"]["all"]
    t3 = bool(np.all((t3d.mean(0) >= 0.045) & (t3d.mean(0) <= 0.060)))
    P(f"  T3 planted 5 % boost, paired r_b shift: {np.round(t3d.mean(0), 4).tolist()} -> {'PASS' if t3 else 'FAIL'}")
    for f in FOOT:
        P(f"     T3 information [{f}]: gamma shift of the 5 % boost {np.mean(gam[f]['T3'] - gam[f]['f1.0']):+.4f}")
    mcq = bool(np.all(mstat(rb["f1.0"]["all"])[1] <= sig["all"] / 4))
    mcg = {f: float(gam[f]["f1.0"].std(ddof=1) / math.sqrt(R)) for f in FOOT}
    mcqg = all(mcg[f] <= REG_GAMMA[f][1] / 4 for f in FOOT)
    P(f"  Monte Carlo error <= 1/4 measured error: bins {mcq} (max ratio {np.max(mstat(rb['f1.0']['all'])[1] / sig['all']):.3f}); gamma {mcqg} ({mcg})")
    checks_ok = bool(pre["K0_PASS"] and k2["K2_PASS"] and raw["K3"] and k1a and all(k1b.values()) and t2 and t3 and pre["copy_identity"]
                     and pre["dp8_population_identity"])
    res["checks"] = dict(K0=pre["K0_PASS"], K1a=k1a, K1b=k1b, K2=k2["K2_PASS"], K3=raw["K3"], T2=t2, T3=t3, mc_bins=mcq, mc_gamma=mcqg,
                         all=checks_ok, T2_paired=t2d.mean(0).tolist(), T3_paired=t3d.mean(0).tolist(), noiseless_rb=n0m.tolist(), noiseless_rb_mc=n0e.tolist())
    # ---------------- Q2 / Q3 table, all pairs and splits
    P("\n[Q2/Q3] r_b per bin: measured | Newton noiseless | Newton + noise (f = 1.0) | noise-only bias (paired) | pull (meas - N+noise)/sigma")
    tab = {}
    for s in subsets:
        pm, pe = mstat(rb["f1.0"][s]); nm_, ne_ = mstat(rb["N0"][s])
        bias = rb["f1.0"][s] - rb["N0"][s]; bm, be = mstat(bias)
        pull = (meas[s] - pm) / np.sqrt(sig[s] ** 2 + pe ** 2)
        c2 = float(np.sum(pull ** 2)); p = float(CHI2.sf(c2, 7))
        wmd = float(wm(meas[s], s)); wme = float(1 / math.sqrt(w[s].sum()))
        wpn = wm(rb["f1.0"][s], s); wp0 = wm(rb["N0"][s], s)
        tab[s] = dict(measured=meas[s].tolist(), sigma=sig[s].tolist(), n=D["n"][s], newton0=nm_.tolist(), newton0_mc=ne_.tolist(),
                      newton_noise=pm.tolist(), newton_noise_mc=pe.tolist(), noise_bias=bm.tolist(), noise_bias_mc=be.tolist(),
                      pull=pull.tolist(), chi2=c2, p=p, wmean_measured=wmd, wmean_err=wme, wmean_newton0=float(wp0.mean()),
                      wmean_newton_noise=float(wpn.mean()), wmean_newton_noise_mc=float(wpn.std(ddof=1) / math.sqrt(R)),
                      wmean_bias=float((wpn - wp0).mean()), wmean_pull=float((wmd - wpn.mean()) / math.hypot(wme, wpn.std(ddof=1) / math.sqrt(R))))
        if s in ("all", "mass_low", "mass_high", "G_bright", "G_faint", "sig_low", "sig_high", "sig_t1", "sig_t2", "sig_t3", "eta_t1", "eta_t2", "eta_t3"):
            P(f"  --- {s} (n {raw['n_subsets'][s]}): chi2(7 bins, no free parameter) vs Newton + noise {c2:.1f}, p {p:.2g}; weighted mean r_b measured "
              f"{wmd:+.4f} +- {wme:.4f} | N0 {wp0.mean():+.4f} | N+noise {wpn.mean():+.4f} | noise bias {(wpn - wp0).mean():+.4f} | pull {tab[s]['wmean_pull']:+.2f}")
            for i, b in enumerate(BINS):
                P(f"      {b:>6s} kAU n {D['n'][s][i]:5d}: {meas[s][i]:+.4f} +- {sig[s][i]:.4f} | {nm_[i]:+.4f} | {pm[i]:+.4f} +- {pe[i]:.4f} | {bm[i]:+.5f} | {pull[i]:+.2f}")
    res["table"] = tab
    dlo = tab["mass_low"]["wmean_measured"] - tab["mass_high"]["wmean_measured"]
    dloe = math.hypot(tab["mass_low"]["wmean_err"], tab["mass_high"]["wmean_err"])
    dlp = wm(rb["f1.0"]["mass_low"], "mass_low") - wm(rb["f1.0"]["mass_high"], "mass_high")
    P(f"\n  low-minus-high mass (weighted mean r_b): measured {dlo:+.4f} +- {dloe:.4f}; Newton + noise predicts {dlp.mean():+.4f} +- {dlp.std(ddof=1) / math.sqrt(R):.4f}")
    res["mass_low_minus_high"] = dict(measured=dlo, err=dloe, predicted=float(dlp.mean()), predicted_mc=float(dlp.std(ddof=1) / math.sqrt(R)))
    # ---------------- gamma
    P("\n[Q2/Q3] gamma_inf through the frozen fit (pipeline model rebuilt as main() builds it)")
    gres = {}
    for f in FOOT:
        gm, gs = REG_GAMMA[f]
        g0, g1 = gam[f]["N0"], gam[f]["f1.0"]
        bias = g1 - g0
        excess = gm - g0.mean()
        resid = gm - bias.mean()
        gres[f] = dict(newton0=float(g0.mean()), newton0_sd=float(g0.std(ddof=1)), newton_noise=float(g1.mean()), newton_noise_sd=float(g1.std(ddof=1)),
                       bias=float(bias.mean()), bias_mc=float(bias.std(ddof=1) / math.sqrt(R)), excess=float(excess), residual=float(resid),
                       residual_minus_newton0_sigma=float((resid - g0.mean()) / gs), data_rebuilt_model=D["gamma"][f]["all"])
        P(f"  [{f}] registered gamma-hat {gm:.4f} +- {gs:.4f} (rebuilt-model refit of the data: {D['gamma'][f]['all'][0]:.4f} +- {D['gamma'][f]['all'][1]:.4f}, kappa {D['gamma'][f]['all'][2]:.4f})")
        P(f"  [{f}] Newton noiseless {g0.mean():.4f} (SD {g0.std(ddof=1):.4f}); Newton + noise {g1.mean():.4f} (SD {g1.std(ddof=1):.4f}); paired noise bias {bias.mean():+.4f} +- {bias.std(ddof=1) / math.sqrt(R):.4f}")
        P(f"  [{f}] excess over noiseless Newton {excess:+.4f}; residual gamma {resid:.4f} = {(resid - g0.mean()) / gs:+.2f} sigma_fit above noiseless Newton")
        for v in ("f1.1", "f1.3", "f1.5", "f2", "f3", "f5", "MV"):
            P(f"      {v}: gamma {gam[f][v].mean():.4f} (bias vs N0 {np.mean(gam[f][v] - g0):+.4f})")
        for s in subsets:
            if s == "all":
                continue
            a0 = np.array([x["N0"]["gamma"][f][s][0] for x in RS]); a1 = np.array([x["f1.0"]["gamma"][f][s][0] for x in RS])
            dg = D["gamma"][f][s]
            gres[f][s] = dict(data=dg, newton0=float(a0.mean()), newton_noise=float(a1.mean()), sd=float(a1.std(ddof=1)), bias=float((a1 - a0).mean()))
            P(f"      split {s:9s}: data gamma-hat {dg[0]:.4f} +- {dg[1]:.4f} | Newton noiseless {a0.mean():.4f} | Newton + noise {a1.mean():.4f} (SD {a1.std(ddof=1):.4f}) | bias {(a1 - a0).mean():+.4f}")
    res["gamma"] = gres
    # ---------------- Q4
    P("\n[Q4] proper-motion error inflation (frozen set 1.0 / 1.1 / 1.3; information 1.5 / 2 / 3 / 5)")
    q4 = {}
    for v in ("f1.0", "f1.1", "f1.3", "f1.5", "f2", "f3", "f5"):
        pm, pe = mstat(rb[v]["all"])
        c2 = float(np.sum((meas["all"] - pm) ** 2 / (sig["all"] ** 2 + pe ** 2))); p = float(CHI2.sf(c2, 7))
        halves = {}
        for s in ("mass_low", "mass_high"):
            wp = wm(rb[v][s], s)
            halves[s] = float((tab[s]["wmean_measured"] - wp.mean()) / math.hypot(tab[s]["wmean_err"], wp.std(ddof=1) / math.sqrt(R)))
        rep = bool(p > 0.05 and all(abs(x) <= 2 for x in halves.values()))
        q4[v] = dict(pred=pm.tolist(), chi2=c2, p=p, half_pulls=halves, reproduces=rep, wmean=float(wm(rb[v]["all"], "all").mean()))
        P(f"  {v:5s}: r_b {np.round(pm, 4).tolist()}  weighted mean {q4[v]['wmean']:+.4f}; chi2 {c2:.1f} p {p:.2g}; half pulls {halves} -> {'REPRODUCES' if rep else 'does not reproduce'}")
    res["Q4"] = q4
    mv = mstat(rb["MV"]["all"])[0]
    P(f"  MV (5.5 % mass scatter added, information): r_b {np.round(mv, 4).tolist()}")
    P("\n[D3, post result, information] perspective terms (systemic proper motion x line-of-sight offset; RV x separation angle); "
      f"RV available for {100 * raw['vr_frac_available']:.1f} % of pairs (0 used otherwise)")
    d3 = {}
    for v, base in (("PERSP_N0", "N0"), ("PERSP", "f1.0")):
        dd = rb[v]["all"] - rb[base]["all"]; pm, pe = mstat(rb[v]["all"])
        c2 = float(np.sum((meas["all"] - pm) ** 2 / (sig["all"] ** 2 + pe ** 2)))
        halves = {s_: float(wm(rb[v][s_], s_).mean()) for s_ in ("mass_low", "mass_high", "eta_t1", "eta_t2", "eta_t3", "G_bright", "G_faint")}
        g = {f: (float(gam[f][v].mean()), float(np.mean(gam[f][v] - gam[f][base]))) for f in FOOT}
        d3[v] = dict(rb=pm.tolist(), shift_vs_base=dd.mean(0).tolist(), chi2=c2, p=float(CHI2.sf(c2, 7)), split_wmeans=halves, gamma=g,
                     wmean=float(wm(rb[v]["all"], "all").mean()))
        P(f"  {v}: r_b {np.round(pm, 4).tolist()}; shift vs {base} {np.round(dd.mean(0), 4).tolist()}; weighted mean {d3[v]['wmean']:+.4f}; "
          f"chi2 vs data {c2:.1f} (p {d3[v]['p']:.2g}); split weighted means {{{', '.join(f'{k}: {x:+.4f}' for k, x in halves.items())}}}; gamma (value, shift) {g}")
    res["D3_perspective"] = d3
    # ---------------- words
    P("\n[words]")
    words = {}
    br = tab["all"]["wmean_bias"]; er = tab["all"]["wmean_measured"] - tab["all"]["wmean_newton0"]
    for f in FOOT:
        if not checks_ok:
            words[f] = ("NO WORD", "a frozen check failed")
            P(f"  [{f}] NO WORD: a frozen check failed"); continue
        g = gres[f]
        explains = (all(abs(x) <= 2 for x in tab["all"]["pull"]) and abs(tab["mass_low"]["wmean_pull"]) <= 2 and abs(tab["mass_high"]["wmean_pull"]) <= 2
                    and abs(g["residual_minus_newton0_sigma"]) <= 2)
        if explains:
            wd = "NOISE EXPLAINS THE EXCESS"
        elif g["bias"] < g["excess"] / 5 and br < er / 5:
            wd = "NOISE NEGLIGIBLE"
        else:
            wd = "NOISE EXPLAINS PART"
        why = f"bias_g {g['bias']:+.4f} / excess_g {g['excess']:+.4f} = {g['bias'] / g['excess']:.3f}; bias_r {br:+.4f} / excess_r {er:+.4f} = {br / er:.3f}"
        words[f] = (wd, why)
        P(f"  [{f}] {wd}: {why}")
    res["words"] = words
    json.dump(res, open(os.path.join(HERE, "nz1_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "nz1_results.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
