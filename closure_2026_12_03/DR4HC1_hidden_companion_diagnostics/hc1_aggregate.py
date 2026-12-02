#!/usr/bin/env python3
"""DR4HC1 aggregation: reads the scratch hc1_raw.json written by hc1_run.py; applies the frozen statistics, checks, twins and
word (FROZEN_CRITERIA.md); writes hc1_results.json / hc1_results.out here.
POST HOC, information only; statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/hc1")
FOOT = ("canonical", "alt")
BINS = ["2-3", "3-5", "5-7", "7-10", "10-15", "15-20", "20-30"]
SIG8 = [0.05, 0.10, 0.15, 0.20, 0.30]
F8 = [0.2, 0.5, 1.0]
OUT = []


def P(s=""):
    print(s); OUT.append(s)


def wm_rows(A, sig):
    """weighted mean per row of A (R x 7) with weights 1/sig^2, skipping non-finite entries"""
    w = 1 / np.asarray(sig) ** 2
    A = np.atleast_2d(np.asarray(A, float))
    ok = np.isfinite(A) & np.isfinite(w)
    return np.sum(np.where(ok, A * w, 0), 1) / np.sum(np.where(ok, w, 0), 1)


def main():
    raw = json.load(open(os.path.join(SCR, "hc1_raw.json")))
    D, RS, meta, ck = raw["data"], raw["res"], raw["meta"], raw["checks"]
    R = len(RS); R8 = meta["R8"]
    res = dict(R=R, R8=R8, checks=ck, meta={k: v for k, v in meta.items() if k not in ("h7_occ",)})
    P("DR4HC1 -- hidden-companion diagnostics of the DR4 wide-binary excess. POST HOC, INFORMATION ONLY; statistical errors only; no")
    P("registered label changes. kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
    P(f"R = {R} Newton + noise mock skies (H8: {R8} per setting). Checks: " + ", ".join(f"{k} {v}" for k, v in ck.items()))
    checks_ok = all(ck.values())

    def stat(sn, A=None):
        d = D[sn]
        A = np.array([x["rb"][sn] for x in RS]) if A is None else np.asarray(A)
        pw = wm_rows(A, d["sig"])
        pm, mc = float(np.mean(pw)), float(np.std(pw, ddof=1) / math.sqrt(len(pw)))
        mwm, merr = d["wm"]
        delta = mwm - pm; sd = math.hypot(merr, mc)
        pb = np.nanmean(A, 0); pbe = np.nanstd(A, 0, ddof=1) / math.sqrt(len(A))
        return dict(n=d["n"], meas=mwm, err=merr, pred=pm, mc=mc, delta=delta, sig=sd, pull=delta / sd,
                    bins_meas=d["rb"], bins_sig=d["sig"], bins_n=d["nb"], bins_pred=pb.tolist(), bins_pred_mc=pbe.tolist(), wpred=pw)

    def gam(sn, key="gamma"):
        if "gamma" not in D[sn]:
            return None
        out = {}
        for f in FOOT:
            g, sg, kap = D[sn]["gamma"][f]
            if sn == "h4_A":
                mk = np.array([x["h4"]["gamma"][f] for x in RS])
            else:
                mk = np.array([x["gamma"][f][sn] for x in RS])
            out[f] = dict(data=g, sig_fit=sg, kappa=kap, pred=float(mk.mean()), pred_sd=float(mk.std(ddof=1)),
                          delta=g - float(mk.mean()), pull=(g - float(mk.mean())) / math.hypot(sg, mk.std(ddof=1) / math.sqrt(len(mk))))
        return out

    T = {}
    for sn in D:
        if sn in ("h4_A", "h4_listed"):
            continue
        T[sn] = stat(sn)
    T["h4_A"] = stat("h4_A", [x["h4"]["rb"] for x in RS])
    T["h4_listed"] = stat("h4_listed", [x["h4"]["rb_listed"] for x in RS])

    def show(sn, label):
        t = T[sn]
        g = gam(sn)
        gs = "" if g is None else " | gamma data / Newton+noise: " + "; ".join(f"{f} {g[f]['data']:.4f} +- {g[f]['sig_fit']:.4f} / {g[f]['pred']:.4f} ({g[f]['pull']:+.2f} s)" for f in FOOT)
        P(f"  {label:34s} n {t['n']:5d}: r_b wm {t['meas']:+.4f} +- {t['err']:.4f} | pred {t['pred']:+.4f} | meas-pred {t['delta']:+.4f} ({t['pull']:+.2f} s){gs}")
        P("      bins meas: " + " ".join(f"{x:+.3f}" for x in t["bins_meas"]) + " | pred: " + " ".join(f"{x:+.3f}" for x in t["bins_pred"])
          + " | n: " + " ".join(str(x) for x in t["bins_n"]))
        t["gamma"] = g

    def dd(a, b):
        A, B = T[a], T[b]
        v = A["delta"] - B["delta"]; s = math.hypot(A["sig"], B["sig"])
        return dict(A=a, B=b, DD=v, sigma=s, z=v / s)

    P("\n[per sub-sample] weighted mean r_b over the 7 registered bins; prediction = Newton + Gaia noise (NZ1 machinery, f1.0)")
    labels = [("all", "all"), ("mass_low", "mass low (< 1.2535)"), ("mass_high", "mass high"), ("eta_t1", "eta tercile 1"), ("eta_t2", "eta tercile 2"),
              ("eta_t3", "eta tercile 3"), ("h1_A", "H1 >=1 over-luminous (A)"), ("h1_B", "H1 none over-luminous (B)"),
              ("h2_t1", "H2 RUWE_max tercile 1 (B)"), ("h2_t2", "H2 RUWE_max tercile 2"), ("h2_t3", "H2 RUWE_max tercile 3 (A)"),
              ("h3_A", "H3 ipd_multi_peak >= 1 (A)"), ("h3_B", "H3 both 0 (B)"), ("h5_A", "H5 farther half (A)"), ("h5_B", "H5 nearer half (B)"),
              ("h4_A", "H4 NSS-removed pairs (A)"), ("h4_listed", "H4 info: those with a listed id"),
              ("h7_low_s7", "H7 matched low mass (seed 7)"), ("h7_high_s7", "H7 matched high mass (seed 7)"),
              ("h7b_bothM", "H7b low half, both bp_rp >= 1.8"), ("h7b_notbothM", "H7b low half, not both")]
    for sn, lb in labels:
        if sn in T:
            show(sn, lb)
    P(f"  (NULL RUWE pairs: {meta['n_subsets'].get('h2_null', 0)}; NULL ipd pairs: {meta['n_subsets'].get('h3_null', 0)}; "
      f"H1 eligible {meta['h1_elig']}; RUWE tercile edges {meta['ruwe_terciles']})")
    tests = {"H1": dd("h1_A", "h1_B"), "H2": dd("h2_t3", "h2_t1"), "H3": dd("h3_A", "h3_B"), "H5": dd("h5_A", "h5_B"), "H4": dd("h4_A", "all"),
             "H4_listed_info": dd("h4_listed", "all"), "mass_low_minus_high": dd("mass_low", "mass_high"), "H7_matched_s7": dd("h7_low_s7", "h7_high_s7"),
             "H7b_bothM_minus_not": dd("h7b_bothM", "h7b_notbothM"), "eta_t3_minus_t1": dd("eta_t3", "eta_t1")}
    h7s = [dd(f"h7_low_s{s}", f"h7_high_s{s}") for s in range(7, 17)]
    tests["H7_seed_spread"] = dict(DD=[x["DD"] for x in h7s], z=[x["z"] for x in h7s], mean_z=float(np.mean([x["z"] for x in h7s])),
                                   min_z=float(min(x["z"] for x in h7s)), max_z=float(max(x["z"] for x in h7s)))
    P("\n[group differences] DD = (meas - pred)_A - (meas - pred)_B, in sigma")
    for k, v in tests.items():
        if "A" in v:
            P(f"  {k:22s} {v['A']} - {v['B']}: DD {v['DD']:+.4f} +- {v['sigma']:.4f} = {v['z']:+.2f} sigma")
    P(f"  H7 over matching seeds 7..16: z from {tests['H7_seed_spread']['min_z']:+.2f} to {tests['H7_seed_spread']['max_z']:+.2f} (mean {tests['H7_seed_spread']['mean_z']:+.2f})")
    # H7 cell coverage
    occ = np.array(meta["h7_occ"])
    P(f"  H7 cells with both halves present: {int(np.sum((occ[:, 0] > 0) & (occ[:, 1] > 0)))} of 64; matched pairs per half {T['h7_low_s7']['n']} "
      f"(of 3708); low-only cells hold {int(occ[(occ[:, 1] == 0), 0].sum())} low-mass pairs, high-only cells {int(occ[(occ[:, 0] == 0), 1].sum())} high-mass pairs")
    # gamma group differences (information)
    P("\n[gamma group differences, information] (data - pred)_A - (data - pred)_B per footing, error from the two sigma_fit")
    gdiff = {}
    for k, (a, b) in {"H1": ("h1_A", "h1_B"), "H2": ("h2_t3", "h2_t1"), "H3": ("h3_A", "h3_B"), "H5": ("h5_A", "h5_B"), "H4": ("h4_A", "all"),
                      "mass": ("mass_low", "mass_high"), "H7_matched_s7": ("h7_low_s7", "h7_high_s7"), "H7b": ("h7b_bothM", "h7b_notbothM")}.items():
        ga, gb = T[a]["gamma"], T[b]["gamma"]
        if ga is None or gb is None:
            continue
        gdiff[k] = {f: dict(d=ga[f]["delta"] - gb[f]["delta"], s=math.hypot(ga[f]["sig_fit"], gb[f]["sig_fit"])) for f in FOOT}
        P(f"  {k:14s} " + "; ".join(f"{f} {gdiff[k][f]['d']:+.4f} +- {gdiff[k][f]['s']:.4f} ({gdiff[k][f]['d'] / gdiff[k][f]['s']:+.2f} s)" for f in FOOT))
    res["gamma_group_diff"] = gdiff
    # H6
    P("\n[H6] radial-velocity differences, pairs with both RVs (z = dRV / sqrt(e1^2 + e2^2))")
    h6 = {}
    for h in ("low", "high"):
        dd6 = raw["h6d"][h]
        pw = np.array([x["h6"][h]["width"] for x in RS]); pf = np.array([x["h6"][h]["f3"] for x in RS])
        pfm = float(pf.mean()); nn = dd6["n"]
        se = math.sqrt(max(pfm, 1 / nn) * (1 - pfm) / nn)
        h6[h] = dict(**dd6, pred_width=float(pw.mean()), pred_f3=pfm, f3_excess=dd6["f3"] - pfm, f3_err=se, f3_z=(dd6["f3"] - pfm) / se)
        P(f"  {h:4s} half: n {nn}; robust width {dd6['width']:.3f} (pred {pw.mean():.3f}); frac |z| > 3 {dd6['f3']:.4f} (pred {pfm:.4f}; excess "
          f"{dd6['f3'] - pfm:+.4f} +- {se:.4f} = {(dd6['f3'] - pfm) / se:+.2f} s); median |dRV| / v_circ {dd6['med_abs_drv_over_vc']:.2f}; "
          f"median RV error {dd6['med_err']:.2f} km/s; median v_circ {dd6['med_vc']:.3f} km/s")
    d6 = h6["low"]["f3_excess"] - h6["high"]["f3_excess"]; s6 = math.hypot(h6["low"]["f3_err"], h6["high"]["f3_err"])
    h6["low_minus_high"] = dict(d=d6, s=s6, z=d6 / s6)
    P(f"  low-minus-high excess of the |z| > 3 fraction: {d6:+.4f} +- {s6:.4f} = {d6 / s6:+.2f} sigma")
    res["H6"] = h6
    # H8
    P("\n[H8] added isotropic velocity (per-axis sigma_extra) on a random fraction f of pairs; fits = (a) 7 bins p >= 0.05, "
      "(b) low-high within 2 sigma, (c) eta terciles p >= 0.05")
    h8 = {}
    meas7, sig7 = np.array(D["all"]["rb"]), np.array(D["all"]["sig"])
    eta_m = np.array([D[f"eta_t{i}"]["wm"][0] for i in (1, 2, 3)]); eta_e = np.array([D[f"eta_t{i}"]["wm"][1] for i in (1, 2, 3)])
    lh_m = D["mass_low"]["wm"][0] - D["mass_high"]["wm"][0]; lh_e = math.hypot(D["mass_low"]["wm"][1], D["mass_high"]["wm"][1])

    def evaluate(get, nR):
        A = np.array([get(x, "all") for x in nR]); pm = A.mean(0); pe = A.std(0, ddof=1) / math.sqrt(len(A))
        c7 = float(np.sum((meas7 - pm) ** 2 / (sig7 ** 2 + pe ** 2)))
        lo = wm_rows(np.array([get(x, "mass_low") for x in nR]), D["mass_low"]["sig"]); hi = wm_rows(np.array([get(x, "mass_high") for x in nR]), D["mass_high"]["sig"])
        dl = lo - hi; lhp = float(dl.mean()); lhz = (lh_m - lhp) / math.hypot(lh_e, dl.std(ddof=1) / math.sqrt(len(dl)))
        ep = np.array([wm_rows(np.array([get(x, f"eta_t{i}") for x in nR]), D[f"eta_t{i}"]["sig"]) for i in (1, 2, 3)])
        epm, epe = ep.mean(1), ep.std(1, ddof=1) / math.sqrt(ep.shape[1])
        c3 = float(np.sum((eta_m - epm) ** 2 / (eta_e ** 2 + epe ** 2)))
        p7, p3 = float(CHI2.sf(c7, 7)), float(CHI2.sf(c3, 3))
        fits = bool(p7 >= 0.05 and abs(lhz) <= 2 and p3 >= 0.05)
        allw = float(wm_rows(A, sig7).mean())
        return dict(bins=pm.tolist(), wm_all=allw, chi2_7=c7, p7=p7, lowhigh_pred=lhp, lowhigh_z=float(lhz), eta_pred=epm.tolist(), chi2_3=c3, p3=p3, fits=fits,
                    sum_chi2=c7 + c3 + lhz ** 2)
    base = evaluate(lambda x, sn: x["rb"][sn], RS)
    P(f"  baseline (no added velocity, R {R}): wm {base['wm_all']:+.4f}; chi2_7 {base['chi2_7']:.1f} (p {base['p7']:.2g}); low-high pred {base['lowhigh_pred']:+.4f} "
      f"(meas {lh_m:+.4f}, {base['lowhigh_z']:+.2f} s); eta pred {np.round(base['eta_pred'], 4).tolist()} (meas {np.round(eta_m, 4).tolist()}), chi2_3 {base['chi2_3']:.1f} (p {base['p3']:.2g})")
    R8s = [x for x in RS if x["h8"]]
    for sg in SIG8:
        for ff in F8:
            key = f"{sg}|{ff}"
            e = evaluate(lambda x, sn: x["h8"][key][sn], R8s)
            e["gamma"] = {f: float(np.mean([x["h8"][key]["gamma"][f] for x in R8s])) for f in FOOT}
            h8[key] = e
            P(f"  sigma_extra {sg:.2f} km/s, f {ff:.1f}: wm {e['wm_all']:+.4f}; chi2_7 {e['chi2_7']:5.1f} (p {e['p7']:.2g}); low-high pred {e['lowhigh_pred']:+.4f} ({e['lowhigh_z']:+.2f} s); "
              f"eta pred {np.round(e['eta_pred'], 4).tolist()} chi2_3 {e['chi2_3']:.1f} (p {e['p3']:.2g}); gamma {e['gamma']['canonical']:.4f} / {e['gamma']['alt']:.4f} -> {'FITS' if e['fits'] else 'no'}")
    best = min(h8, key=lambda k: h8[k]["sum_chi2"])
    fitting = [k for k in h8 if h8[k]["fits"]]
    P(f"  settings that fit all three: {fitting if fitting else 'none'}; best by summed chi2: {best} (sum {h8[best]['sum_chi2']:.1f})")
    P(f"  measured eta terciles {np.round(eta_m, 4).tolist()} +- {np.round(eta_e, 4).tolist()}; data gamma {D['all']['gamma']['canonical'][0]:.4f} / {D['all']['gamma']['alt'][0]:.4f}")
    res["H8"] = dict(baseline=base, grid=h8, fitting=fitting, best=best, measured=dict(eta=eta_m.tolist(), eta_err=eta_e.tolist(), lowhigh=lh_m, lowhigh_err=lh_e))
    # twins
    P("\n[twins]")
    t1 = [dd(f"t1_A_s{s}", f"t1_B_s{s}") for s in range(11, 31)]
    T1 = abs(t1[0]["z"]) < 2
    P(f"  T1 H1 flag shuffled (seed 11): DD {t1[0]['DD']:+.4f} = {t1[0]['z']:+.2f} sigma -> {'PASS' if T1 else 'FAIL'}; 20 shuffles: z "
      f"{np.round([x['z'] for x in t1], 2).tolist()}, beyond 2 sigma {sum(abs(x['z']) >= 2 for x in t1)} of 20")
    pa = wm_rows(np.array([x["t2"]["h1_A"] for x in RS]), D["h1_A"]["sig"]) - wm_rows(np.array([x["t2"]["h1_B"] for x in RS]), D["h1_B"]["sig"])
    ua = wm_rows(np.array([x["rb"]["h1_A"] for x in RS]), D["h1_A"]["sig"]) - wm_rows(np.array([x["rb"]["h1_B"] for x in RS]), D["h1_B"]["sig"])
    t2v = float(np.mean(pa - ua)); t2s = tests["H1"]["sigma"]
    T2 = t2v / t2s >= 2
    P(f"  T2 plant 0.2 km/s on H1-flagged mock pairs: group difference {t2v:+.4f} (MC {np.std(pa - ua, ddof=1) / math.sqrt(R):.4f}) = {t2v / t2s:+.2f} data sigma -> {'PASS' if T2 else 'FAIL'}")
    res["twins"] = dict(T1=T1, T1_z=[x["z"] for x in t1], T2=T2, T2_shift=t2v, T2_z=t2v / t2s)
    # word
    P("\n[word] (one, r_b-based, footing-free; gamma per footing is information)")
    comp = {k: tests[k]["z"] for k in ("H1", "H2", "H3", "H5")}
    n2 = sum(z >= 2 for z in comp.values()); n1 = sum(z >= 1 for z in comp.values())
    if not (checks_ok and T1 and T2):
        word = "NO WORD"; why = "a check or twin failed"
    elif n2 >= 2 and fitting:
        word = "CONTAMINATION-LIKE"; why = ""
    elif n1 == 0 and tests["H4"]["z"] >= 2:
        word = "NOT CONTAMINATION-LIKE"; why = ""
    else:
        word = "MIXED"
        why = (", ".join(f"{k} {v:+.2f} s" for k, v in comp.items()) + f"; H4 positive control {tests['H4']['z']:+.2f} s; H8 settings fitting all three: "
               + (", ".join(fitting) if fitting else "none"))
    P(f"  {word}" + (f": {why}" if why else ""))
    res.update(tests=tests, word=word, why=why, table={k: {kk: vv for kk, vv in v.items() if kk != "wpred"} for k, v in T.items()})
    json.dump(res, open(os.path.join(HERE, "hc1_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "hc1_results.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
