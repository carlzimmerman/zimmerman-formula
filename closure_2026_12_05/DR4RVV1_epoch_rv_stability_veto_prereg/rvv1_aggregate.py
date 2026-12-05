#!/usr/bin/env python3
"""DR4RVV1 forecast aggregate (criteria sections 4-7, D1-D2): mock skies only. Writes rvv1_forecast.out / .json.
Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glob, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HYPS = ("P0", "PDR4", "PC", "PLO", "PHI", "TBc", "TBa", "TRc", "TRa")
FOOTS = ("canonical", "alt")
HDR = ("Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads. "
       "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
REG = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}


def g_of(sk, case, sub, f):
    out = []
    for s in sk:
        x = s["cases"][case].get("fit_" + sub)
        if x and f in x:
            out.append(x[f]["g"])
    return np.array(out)


def sm(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) < 2:
        return dict(n=len(v), mean=float("nan"), sd=float("nan"), sem=float("nan"))
    return dict(n=len(v), mean=float(v.mean()), sd=float(v.std(ddof=1)), sem=float(v.std(ddof=1) / math.sqrt(len(v))))


def main():
    out, J = [], {}

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4RVV1 forecast (mock skies only; no epoch-RV value exists). " + HDR)
    SK = {h: [json.load(open(f)) for f in sorted(glob.glob(os.path.join(HERE, "work", "sky", f"{h}_*.json")))] for h in HYPS}
    P("skies: " + ", ".join(f"{h} {len(v)}" for h, v in SK.items()))
    for case in ("low", "central", "high"):
        P(""); P(f"===== scanning case {case} =====")
        J[case] = {}
        for h in HYPS:
            sk = SK[h]
            cnt = {x: sm([s["cases"][case]["counts"][x] for s in sk]) for x in ("QUIET", "ACTIVE", "NE")}
            far = sum(s["cases"][case]["single_fail"] for s in sk) / max(sum(s["cases"][case]["single_eval"] for s in sk), 1)
            row = dict(counts={x: cnt[x]["mean"] for x in cnt}, far=far)
            line = (f"{h:5s} QUIET {cnt['QUIET']['mean']:.0f} ACTIVE {cnt['ACTIVE']['mean']:.0f} untested {cnt['NE']['mean']:.0f}; "
                    f"single-star FAIL rate {far:.4f}")
            for f in FOOTS:
                q, ne = sm(g_of(sk, case, "QUIET", f)), sm(g_of(sk, case, "NE", f))
                sq = np.nanmean([s["cases"][case]["fit_QUIET"][f]["s"] for s in sk if f in (s["cases"][case]["fit_QUIET"] or {})])
                row[f] = dict(quiet=q, untested=ne, sigma_fit_quiet=float(sq))
                line += f" | {f[:3]} QUIET {q['mean']:.4f} (sd {q['sd']:.4f}, sigma_fit {sq:.4f}) untested {ne['mean']:.4f}"
            mq = [s["cases"][case]["fit_QUIET"].get("med_vt", np.nan) for s in sk]
            ma = [(s["cases"][case]["fit_ACTIVE"] or {}).get("med_vt", np.nan) for s in sk]
            row["med_vt_quiet"] = float(np.nanmean(mq)); row["med_vt_active"] = float(np.nanmean(ma))
            P(line)
            if "comp" in sk[0]["cases"][case]:
                lp = np.concatenate([s["cases"][case]["comp"]["logP"] for s in sk])
                qq = np.concatenate([s["cases"][case]["comp"]["q"] for s in sk])
                ks = np.concatenate([s["cases"][case]["comp"]["K_over_sig"] for s in sk])
                cg = np.concatenate([s["cases"][case]["comp"]["caught"] for s in sk]).astype(bool)
                byP = []
                for lo, hi in ((0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 12)):
                    m = (lp >= lo) & (lp < hi)
                    byP.append([lo, hi, int(m.sum()), float(cg[m].mean()) if m.any() else float("nan")])
                byq = []
                for lo, hi in ((0.1, 0.4), (0.4, 0.7), (0.7, 1.01)):
                    m = (qq >= lo) & (qq < hi)
                    byq.append([lo, hi, int(m.sum()), float(cg[m].mean()) if m.any() else float("nan")])
                pos = (lp < 3.0) & (ks > 3)
                row.update(caught_all=float(cg.mean()), byP=byP, byq=byq, C3_mock=float(cg[pos].mean()) if pos.any() else float("nan"))
                P(f"      evaluable companion stars caught {cg.mean():.3f}; by log10 P/d " +
                  ", ".join(f"{a}-{b}: {c:.2f} (n {n_})" for a, b, n_, c in byP) + "; by q " +
                  ", ".join(f"{a}-{b}: {c:.2f}" for a, b, n_, c in byq) + f"; C3 mock (P < 1000 d, K > 3 sigma) {row['C3_mock']:.3f}")
            J[case][h] = row
        # separations on QUIET
        P("  separations on QUIET (S = (mean_boost - mean_H) / sd_H):")
        J[case]["S"] = {}
        for f, tr, tb in (("canonical", "TRc", "TBc"), ("alt", "TRa", "TBa")):
            for H in ("PDR4", "PC", "PLO", "P0", "PHI"):
                a, b = J[case][H][f]["quiet"], J[case][tr][f]["quiet"]
                c = J[case][tb][f]["quiet"]
                S_ = (b["mean"] - a["mean"]) / a["sd"]; S110 = (c["mean"] - a["mean"]) / a["sd"]
                J[case]["S"][f"{f}_{H}"] = dict(S_registered=S_, S_110=S110)
                P(f"    [{f}] vs {H}: registered-size boost S = {S_:.2f}; 1.10 boost S = {S110:.2f}")
            Nq = J[case]["PDR4"]["counts"]["QUIET"]
            S0 = J[case]["S"][f"{f}_PDR4"]["S_registered"]
            N2 = Nq * (2 / S0) ** 2 if S0 > 0 else float("inf"); N5 = Nq * (5 / S0) ** 2 if S0 > 0 else float("inf")
            g, sf_ = J[case][tr][f]["quiet"]["mean"], J[case][tr][f]["sigma_fit_quiet"]
            J[case]["S"][f"{f}_N"] = dict(N_quiet=Nq, N_for_2sigma=N2, N_for_5sigma=N5, persist_110_3sigma=(g - 1.10) / sf_,
                                          five_sigma_vs_newton=(g - 1.0) / sf_)
            P(f"    [{f}] S(N) = {S0:.2f} x sqrt(N / {Nq:.0f}); NO POWER below N = {N2:.0f}; 5 sigma vs P-DR4 needs N = {N5:.0f} "
              f"(the sample has 7,416 pairs; 3,361 RV-eligible); a registered-size boost on QUIET reads (g - 1.10) / sigma_fit = "
              f"{(g - 1.10) / sf_:.2f} and (g - 1) / sigma_fit = {(g - 1.0) / sf_:.2f}")
    # twins and mock controls (central case)
    P(""); P("===== twins and mock controls (central case) =====")
    c = "central"
    tw = {}
    for f in FOOTS:
        q, ne = J[c]["P0"][f]["quiet"], J[c]["P0"][f]["untested"]
        d, se = q["mean"] - ne["mean"], math.hypot(q["sem"], ne["sem"])
        tw[f"T1_{f}"] = "PASS" if abs(d) <= 2 * se else "FAIL"
        P(f"T1 [{f}] Newton, no companions: QUIET - untested {d:+.4f} +- {se:.4f}: {tw[f'T1_{f}']}")
    for f, tb in (("canonical", "TBc"), ("alt", "TBa")):
        ok = True
        for sub in ("quiet", "untested"):
            x = J[c][tb][f][sub]; tol = max(0.02, 2 * x["sem"])
            ok &= abs(x["mean"] - 1.10) <= tol
            P(f"T2 [{f}] planted 1.10, {sub}: {x['mean']:.4f} +- {x['sem']:.4f} (tol {tol:.4f})")
        tw[f"T2_{f}"] = "PASS" if ok else "FAIL"
        P(f"T2 [{f}]: {tw[f'T2_{f}']}")
    real, shf = [], []
    for s in SK["PDR4"]:
        cc = s["cases"][c]
        if cc["fit_ACTIVE"].get("med_vt") is not None and cc["fit_QUIET"].get("med_vt") is not None:
            real.append(cc["fit_QUIET"]["med_vt"] - cc["fit_ACTIVE"]["med_vt"])
        for x in cc["shuffle"]:
            if x["q"].get("med_vt") is not None and x["a"].get("med_vt") is not None:
                shf.append(x["q"]["med_vt"] - x["a"]["med_vt"])
    r_, s_ = sm(real), sm(shf)
    tw["T3"] = "PASS" if abs(s_["mean"]) <= 2 * s_["sem"] else "FAIL"
    P(f"T3 P-DR4 QUIET - ACTIVE median vtilde: unshuffled {r_['mean']:+.4f} +- {r_['sem']:.4f} (n {r_['n']}); shuffled "
      f"{s_['mean']:+.4f} +- {s_['sem']:.4f} (n {s_['n']}): {tw['T3']}")
    c2 = J[c]["PDR4"]["far"]; c3 = J[c]["PDR4"]["C3_mock"]
    tw["C2_mock"] = "PASS" if J[c]["P0"]["far"] <= 0.02 else "FAIL"; tw["C3_mock"] = "PASS" if c3 >= 0.5 else "FAIL"
    P(f"C2 mock: single-star FAIL rate P-0 {J[c]['P0']['far']:.4f} (line 0.02): {tw['C2_mock']}; C3 mock: {c3:.3f} (line 0.50): {tw['C3_mock']}")
    J["twins"] = tw
    P(HDR)
    json.dump(J, open(os.path.join(HERE, "rvv1_forecast.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rvv1_forecast.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
