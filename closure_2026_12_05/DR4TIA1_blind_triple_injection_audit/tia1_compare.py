#!/usr/bin/env python3
"""DR4TIA1 comparison (criteria sections 4-6, departures D1-D3): run ONCE, after the criteria, the pipeline copy, the known answer,
the injection code and the blind outputs are committed. Reads blind_outputs.json, the P-0 skies, tia1_known.json and
tia1_calib.json, and the registered CSV (its velocities, for the data's group medians, read here for the first time in this lane).
  caffeinate -i nice -n 17 python3 -I -B tia1_compare.py
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glob, json, math
import numpy as np
import tia1_lib as L

CHI2_7 = 14.37
WORD_POPS = ("P0", "PDR4", "PC", "PHI", "PLO", "T2")
NAMES = {"P0": "P-0 (none)", "PDR4": "P-DR4 (sf 0.79)", "PC": "P-C (central)", "PHI": "P-HI", "PLO": "P-LO",
         "T2": "T2 = P-C x 2 (also the frozen-rule P-DR4, sf 2.01)"}
GKEYS = (("S", 7), ("M", 2), ("R", 3))
COMP_CUTS = ("RUWE<1.4 both", "ipd_frac_multi_peak<=2 both", "RV screen", "NSS screen", "triple search")


def summ(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return dict(n=int(len(v)), mean=float(v.mean()), sd=float(v.std(ddof=1)), sem=float(v.std(ddof=1) / math.sqrt(len(v))),
                q16=float(np.quantile(v, .16)), q50=float(np.quantile(v, .5)), q84=float(np.quantile(v, .84)))


def comp_removed(flow):
    d = dict(flow)
    return (d["2<s<30 kAU"] - d["triple search"]) - (d["ipd_frac_multi_peak<=2 both"] - d["mass range"])


def main():
    out = []

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4TIA1 comparison (run once). " + L.HDR)
    # TIA1_TEST_DIR (code test only, before the blind outputs exist): read a stand-in blind file there and write there
    tdir = os.environ.get("TIA1_TEST_DIR")
    odir = tdir or L.HERE
    B = json.load(open(os.path.join(odir, "blind_outputs.json")))["skies"]
    B["P0"] = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(L.WORK, "skies", "sky_P0_*.json")))]
    K = json.load(open(os.path.join(L.HERE, "tia1_known.json")))
    C = json.load(open(os.path.join(L.HERE, "tia1_calib.json")))
    real_veto, real_veto_frozen = C["real_veto_share_d2"], C["real_veto_share_frozen"]
    P("sky counts: " + ", ".join(f"{p} {len(v)}" for p, v in B.items()))
    # ---- data
    S = L.load_sample()
    n = S["n"]
    gN, vt, _ = L.W.ingest_csv(L.CSV_REG)
    c = S["c"]
    ruwe_max = np.maximum(S["st"]["ruwe"][:n], S["st"]["ruwe"][n:])
    dg = L.group_medians(c["sep_kAU"], c["M1_msun"] + c["M2_msun"], ruwe_max, vt, S["edges"])
    # ---- reference: P-0 mean of each group median
    ref = {g: np.nanmean(np.array([r["grp"][g] for r in B["P0"]], float), 0) for g, _ in GKEYS}
    dex = {g: np.array(dg[g]) / ref[g] - 1 for g, _ in GKEYS}
    rng = np.random.default_rng(20261205999)
    # data bootstrap sigma of the excess (information)
    bs = {g: [] for g, _ in GKEYS}
    for _ in range(200):
        i = rng.integers(0, n, n)
        x = L.group_medians(c["sep_kAU"][i], (c["M1_msun"] + c["M2_msun"])[i], ruwe_max[i], vt[i], S["edges"])
        for g, _ in GKEYS:
            bs[g].append(np.array(x[g]) / ref[g] - 1)
    dsig = {g: np.std(np.array(bs[g]), 0, ddof=1) for g, _ in GKEYS}
    P("data group excess vs P-0 mean (bootstrap sigma): " + "; ".join(
        f"{g}: " + " ".join(f"{a:+.3f}({s:.3f})" for a, s in zip(dex[g], dsig[g])) for g, _ in GKEYS))
    P("  groups: S = separation bins " + ", ".join(f"{a}-{b}" for a, b in L.SEP_EDGES) + " kAU; M = mass halves (below / at-or-above "
      f"{S['edges']['Mt_median']:.3f} Msun); R = RUWE thirds (edges {S['edges']['ruwe_terciles'][0]:.4f}, {S['edges']['ruwe_terciles'][1]:.4f})")
    # ---- twins
    KA = {f: K["KA"][f]["status"] for f in L.FOOTS}
    TB = {}
    for f, p in (("canonical", "TBc"), ("alt", "TBa")):
        s = summ([r["fit"][f]["g"] for r in B[p]])
        tol = max(0.02, 2 * s["sem"])
        TB[f] = dict(summary=s, tol=tol, status="PASS" if abs(s["mean"] - 1.10) <= tol else "FAIL")
        P(f"TB [{f}] planted 1.10, no companions: mean {s['mean']:.4f} sd {s['sd']:.4f} SEM {s['sem']:.4f} (n {s['n']}); "
          f"|mean - 1.10| <= {tol:.4f}: {TB[f]['status']}")
    T2 = {}
    vc_pc = np.mean([comp_removed(r["flow0"]) for r in B["PC"]]); vc_t2 = np.mean([comp_removed(r["flow0"]) for r in B["T2"]])
    for f in L.FOOTS:
        a, b = summ([r["fit"][f]["g"] for r in B["PC"]]), summ([r["fit"][f]["g"] for r in B["T2"]])
        dd, se = b["mean"] - a["mean"], math.hypot(a["sem"], b["sem"])
        T2[f] = dict(diff=dd, sem=se, status="PASS" if (dd > 2 * se and vc_t2 > vc_pc) else "FAIL")
        P(f"T2 [{f}]: mean(T2) - mean(P-C) = {dd:+.4f} +- {se:.4f}; first-draw companion vetoes {vc_t2:.0f} vs {vc_pc:.0f}: {T2[f]['status']}")
    vc_tv = np.mean([comp_removed(r["flow0"]) for r in B["TV"]])
    TV = "PASS" if abs(vc_tv - vc_pc) > 3 * math.sqrt(vc_pc) else "FAIL"
    P(f"TV: first-draw companion vetoes (shuffled inputs) {vc_tv:.1f} vs P-C {vc_pc:.1f} (3 sqrt = {3 * math.sqrt(vc_pc):.1f}): {TV}")
    # ---- real flow
    P("real registered flow (13,141 reach cut 7): " + "; ".join(f"{nm} {v}" for nm, v in L.REAL_FLOW[5:]))
    res = {}
    for p in WORD_POPS:
        R = B[p]
        res[p] = {"name": NAMES[p]}
        fl = np.array([[v for _, v in r["flow0"]] for r in R], float).mean(0)
        names = [nm for nm, _ in R[0]["flow0"]]
        vs = summ([r["veto0"] for r in R])
        ratio = vs["mean"] / real_veto
        veto_ok = (p == "P0") or (0.5 <= ratio <= 2.0)
        res[p]["veto"] = dict(flow_mean=dict(zip(names, fl.tolist())), share=vs, ratio_to_real=ratio, ok=bool(veto_ok))
        comp = dict(share_pairs_with_companion=float(np.mean([r["comp"]["share_pairs_with_companion"] for r in R])),
                    mean_Mc=float(np.mean([r["comp"]["mean_Mc"] for r in R])), N=summ([r["N"] for r in R]),
                    left_out=float(np.mean([r["n_left_out"] for r in R])))
        res[p]["comp"] = comp
        P("")
        P(f"== {NAMES[p]}: {len(R)} skies; catalogue N mean {comp['N']['mean']:.0f} (min {min(r['N'] for r in R)}); pairs left "
          f"out after 25 rounds {comp['left_out']:.1f}; surviving pairs holding a hidden companion {comp['share_pairs_with_companion']:.3f}; "
          f"mean hidden mass per pair {comp['mean_Mc']:.3f} Msun")
        P("   first-draw flow (mean): " + "; ".join(f"{nm} {v:.0f}" for nm, v in zip(names, fl)))
        P(f"   companion-veto share {vs['mean']:.3f} +- {vs['sd']:.3f} vs real {real_veto:.3f} (D2/D3; frozen {real_veto_frozen:.3f}); "
          f"ratio {ratio:.2f}: {'OK' if veto_ok else 'FAILS [0.5, 2.0]'}{' (P-0: not applied)' if p == 'P0' else ''}")
        # groups
        gz = {}
        for g, m in GKEYS:
            E = np.array([np.array(r["grp"][g]) / ref[g] - 1 for r in R], float)
            mu, sd = np.nanmean(E, 0), np.nanstd(E, 0, ddof=1)
            z = (dex[g] - mu) / sd
            gz[g] = dict(pop_mean=mu.tolist(), pop_sd=sd.tolist(), data=dex[g].tolist(), z=z.tolist(), chi2=float(np.nansum(z ** 2)))
            P(f"   {g} excess: pop " + " ".join(f"{a:+.3f}+-{b:.3f}" for a, b in zip(mu, sd)) + " | data " +
              " ".join(f"{a:+.3f}" for a in dex[g]) + " | z " + " ".join(f"{a:+.1f}" for a in z) + f" | chi2 {gz[g]['chi2']:.1f}")
        res[p]["groups"] = gz
        pass_bins = gz["S"]["chi2"] < CHI2_7
        res[p]["foot"] = {}
        for f in L.FOOTS:
            reg, sfit, stot = L.REG[f]
            g = np.array([r["fit"][f]["g"] for r in R], float)
            s = summ(g)
            q = float(np.mean(g >= reg)); q1 = float(np.mean(g >= reg - stot)); q2 = float(np.mean(g >= reg - 2 * stot))
            kap = float(np.mean([r["fit"][f]["kap"] for r in R]))
            fails = []
            if KA[f] != "PASS":
                fails.append("known answer")
            if TB[f]["status"] != "PASS":
                fails.append("TB")
            if any(T2[x]["status"] != "PASS" for x in L.FOOTS):
                fails.append("T2")
            if TV != "PASS":
                fails.append("TV")
            if not veto_ok:
                fails.append("veto counts")
            dlt = reg - s["mean"]
            if fails:
                word = "NO WORD (" + ", ".join(fails) + " fail)"
            elif 0.16 <= q <= 0.84:
                word = ("COMPANIONS REPRODUCE THE REGISTERED READING" if pass_bins else
                        "COMPANIONS REPRODUCE THE GAMMA-HAT, NOT THE BIN PROFILE")
            elif q < 0.16:
                word = f"COMPANIONS FALL SHORT by {dlt:+.4f} ({dlt / s['sd']:+.2f} pop sd; {dlt / stot:+.2f} registered total sigma)"
            else:
                word = f"COMPANIONS OVERSHOOT by {-dlt:+.4f} ({-dlt / s['sd']:+.2f} pop sd; {-dlt / stot:+.2f} registered total sigma)"
            res[p]["foot"][f] = dict(summary=s, q=q, q_1sig=q1, q_2sig=q2, kappa=kap, word=word, delta=dlt, pass_bins=bool(pass_bins))
            P(f"   [{f}] gamma-hat mean {s['mean']:.4f} sd {s['sd']:.4f} SEM {s['sem']:.4f}; 16/50/84 % {s['q16']:.4f} / {s['q50']:.4f} / "
              f"{s['q84']:.4f}; mean kappa {kap:.4f}; share >= {reg} {q:.2f}, >= {reg - stot:.4f} {q1:.2f}, >= {reg - 2 * stot:.4f} {q2:.2f}")
            P(f"   [{f}] WORD: {word}")
    P("")
    P("Below 2 kAU: NOT EVALUATED (the registered sample has no pairs below 2 kAU; criteria section 6).")
    P(L.HDR)
    L.jdump(dict(data_excess={g: dex[g].tolist() for g, _ in GKEYS}, data_sigma={g: dsig[g].tolist() for g, _ in GKEYS},
                 ref={g: ref[g].tolist() for g, _ in GKEYS}, KA=KA, TB=TB, T2=T2, TV=dict(status=TV, tv=vc_tv, pc=vc_pc), pops=res,
                 real_veto_share=real_veto), os.path.join(odir, "tia1_compare.json"))
    open(os.path.join(odir, "tia1_compare.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
