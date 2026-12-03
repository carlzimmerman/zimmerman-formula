#!/usr/bin/env python3
"""DR4AN2 scoring (POST HOC, information only; FROZEN_CRITERIA.md sections 4-8). Reads an2_data.json and the mock part files.
  python3 -I -B an2_result.py <parts_dir>
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import glob, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FOOTS = ("canonical", "alt")
SAMPLES = ("250", "shell")
HYPS = ["COMP", "PDIR", "PISO", "BARE", "BAREAVG", "TP6", "TP6D"]
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def Phi(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def hkey(h, f):
    return h if h in ("COMP", "PDIR", "PISO") else f"{h}_{f}"


def main():
    D = json.load(open(os.path.join(HERE, "an2_data.json")))
    parts = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(sys.argv[1], "k*.json")))]
    R = len(parts)
    P("DR4AN2 result tables -- POST HOC, INFORMATION ONLY. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
    P(f"mock skies R = {R} per sample (conditioned Newton mocks, common orbits / noise across hypotheses)")
    P(f"gate K0 {'PASS' if D['K0']['pass_'] else 'FAIL'}; TW3 frame defect {'caught' if D['TW3']['caught'] else 'NOT caught'}; "
      f"TW4 mutated class {'caught' if D['TW4']['caught'] else 'NOT caught'}")
    res = {"R": R}
    words = {}
    for f in FOOTS:
        P(f"\n================ footing {f} ================")
        rf = {}
        # ---- per-sample statistics
        stat = {}
        for kind in ("split", "slope", "rb"):
            stat[kind] = {}
            for s in SAMPLES:
                dd = D["data"][s]
                if kind == "split":
                    x, q, ps = dd[f]["split"]["split"], dd[f]["split"]["err"], dd[f]["perm_split_sd"]
                    m = lambda k, h: k[h][s][f]["split"]
                elif kind == "slope":
                    x, q, ps = dd[f]["slope"]["slope"], dd[f]["slope"]["err"], dd[f]["perm_slope_sd"]
                    m = lambda k, h: k[h][s][f]["slope"]
                else:
                    x, q, ps = dd["rb"]["split"], dd["rb"]["err"], dd["rb"]["perm_sd"]
                    m = lambda k, h: k[h][s]["rb"]
                h0 = np.array([m(k, "H0") for k in parts], float)
                sig = max(q, ps)
                row = dict(data=x, quoted=q, perm_sd=ps, sigma=sig, h0_mean=float(np.nanmean(h0)), h0_sd=float(np.nanstd(h0, ddof=1)),
                           delta=x - float(np.nanmean(h0)), hyp={})
                for h in HYPS:
                    hk = hkey(h, f)
                    hv = np.array([m(k, hk) for k in parts], float)
                    row["hyp"][h] = dict(vals=(hv - row["h0_mean"]).tolist(), diff=(hv - h0).tolist())
                stat[kind][s] = row
            # combined
            w = {s: 1 / stat[kind][s]["sigma"] ** 2 for s in SAMPLES}; W = sum(w.values())
            comb = dict(delta=sum(w[s] * stat[kind][s]["delta"] for s in SAMPLES) / W, sigma=1 / math.sqrt(W), hyp={})
            for h in HYPS:
                v = sum(w[s] * np.array(stat[kind][s]["hyp"][h]["vals"]) for s in SAMPLES) / W
                dfr = sum(w[s] * np.array(stat[kind][s]["hyp"][h]["diff"]) for s in SAMPLES) / W
                comb["hyp"][h] = dict(vals=v.tolist(), diff=dfr.tolist())
            stat[kind]["comb"] = comb
        # ---- print the tables
        for kind, lab in (("split", "(a) gamma split perp - par"), ("rb", "(b) r_b split 2-30 kAU"), ("slope", "(c) slope d gamma / d cos^2 psi")):
            P(f"\n{lab}")
            P(f"  {'sample':6s} {'data':>8s} {'H0 mean':>8s} {'H0 sd':>7s} {'Delta':>8s} {'sigma':>7s} {'z':>6s}   predictions (mean of hyp - H0, +- SE)")
            for s in SAMPLES + ("comb",):
                r = stat[kind][s]
                pr = []
                for h in HYPS:
                    d_ = np.array(r["hyp"][h]["diff"], float); d_ = d_[np.isfinite(d_)]
                    r["hyp"][h]["pred"] = float(d_.mean()); r["hyp"][h]["pred_se"] = float(d_.std(ddof=1) / math.sqrt(len(d_)))
                    r["hyp"][h]["diff_sd"] = float(d_.std(ddof=1))
                    pr.append(f"{h} {d_.mean():+.4f}+-{r['hyp'][h]['pred_se']:.4f}")
                if s == "comb":
                    P(f"  {'both':6s} {'':>8s} {'':>8s} {'':>7s} {r['delta']:+8.4f} {r['sigma']:7.4f} {r['delta'] / r['sigma']:+6.2f}   " + "; ".join(pr))
                else:
                    P(f"  {s:6s} {r['data']:+8.4f} {r['h0_mean']:+8.4f} {r['h0_sd']:7.4f} {r['delta']:+8.4f} {r['sigma']:7.4f} "
                      f"{r['delta'] / r['sigma']:+6.2f}   " + "; ".join(pr))
        # ---- power (statistic (a))
        P("\npower, statistic (a): fraction of skies whose (split_hyp - mean H0) / sigma_data reaches k in the predicted direction "
          "[normal approx. Phi(|pred|/sigma - k)]")
        pw = {}
        for s in SAMPLES + ("comb",):
            r = stat["split"][s]; sig = r["sigma"]; pw[s] = {}
            row = []
            for h in HYPS:
                v = np.array(r["hyp"][h]["vals"], float); v = v[np.isfinite(v)]
                pred = r["hyp"][h]["pred"]; sg = 1.0 if pred >= 0 else -1.0
                p2, p3 = float(np.mean(sg * v / sig >= 2)), float(np.mean(sg * v / sig >= 3))
                a2, a3 = Phi(abs(pred) / sig - 2), Phi(abs(pred) / sig - 3)
                pw[s][h] = dict(P2=p2, P3=p3, P2_normal=a2, P3_normal=a3)
                row.append(f"{h} {p2:.2f}/{p3:.2f} [{a2:.2f}/{a3:.2f}]")
            P(f"  {s:6s} P2/P3: " + "; ".join(row))
        # ---- second path
        U = D["union"][f]
        h0u = np.array([k["H0"]["union"][f]["split"] for k in parts], float)
        sigU = max(U["split"]["err"], U["perm_sd"]); dU = U["split"]["split"] - float(np.nanmean(h0u))
        predU = {h: float(np.nanmean([k[hkey(h, f)]["union"][f]["split"] - k["H0"]["union"][f]["split"] for k in parts])) for h in HYPS}
        c = stat["split"]["comb"]
        sp_ok = abs(c["delta"] - dU) <= c["sigma"]
        P(f"\nsecond path (one fit per class on the union): Delta_U {dU:+.4f} +- {sigU:.4f} (data {U['split']['split']:+.4f}, H0 mean "
          f"{np.nanmean(h0u):+.4f}); combined {c['delta']:+.4f} +- {c['sigma']:.4f}; |difference| {abs(c['delta'] - dU):.4f} -> "
          f"{'PASS' if sp_ok else 'FAIL'}; union predictions " + ", ".join(f"{h} {v:+.4f}" for h, v in predU.items()))
        # ---- nulls
        N = D["nulls"]["rows"]
        nul_abs = all(N[s][f]["n_random_at_or_above_gc"] <= 1 for s in SAMPLES)
        rot_ok = all(abs(N[s][f]["row"]["ROT90"]["split"]) / N[s][f]["row"]["ROT90"]["err"] < 2 for s in SAMPLES)
        P(f"\nnull controls: random directions with |split| >= |GC split|: 250 {N['250'][f]['n_random_at_or_above_gc']}/20, shell "
          f"{N['shell'][f]['n_random_at_or_above_gc']}/20, union {N['union'][f]['n_random_at_or_above_gc']}/20; ROT90 z: "
          + ", ".join(f"{s} {N[s][f]['row']['ROT90']['split'] / N[s][f]['row']['ROT90']['err']:+.2f}" for s in SAMPLES + ("union",)))
        # ---- twins TW1 / TW2
        tw = {}
        pd_ = np.array(c["hyp"]["PDIR"]["diff"], float); se = pd_.std(ddof=1) / math.sqrt(len(pd_))
        sl = np.array(stat["slope"]["comb"]["hyp"]["PDIR"]["diff"], float)
        tw["TW1"] = bool(pd_.mean() < 0 and abs(pd_.mean()) >= 5 * se and np.nanmean(sl) > 0)
        pi_ = np.array(c["hyp"]["PISO"]["diff"], float); sei = pi_.std(ddof=1) / math.sqrt(len(pi_))
        tw["TW2"] = bool(abs(pi_.mean()) < max(3 * sei, 0.01))
        P(f"twins: TW1 planted direction: combined Delta {pd_.mean():+.4f} +- {se:.4f}, slope {np.nanmean(sl):+.4f} -> {'PASS' if tw['TW1'] else 'FAIL'}; "
          f"TW2 planted isotropic: {pi_.mean():+.4f} +- {sei:.4f} -> {'PASS' if tw['TW2'] else 'FAIL'}")
        # ---- word
        z = c["delta"] / c["sigma"]
        pred = c["hyp"]["BARE"]["pred"]
        P2, P3 = pw["comb"]["BARE"]["P2"], pw["comb"]["BARE"]["P3"]
        if abs(z) >= 3 and nul_abs and rot_ok:
            wd = "DIRECTION SIGNAL PRESENT"
        elif abs(c["delta"] - pred) / c["sigma"] >= 3 and P3 >= 0.5:
            wd = "BARE-LAW SIZE DISFAVOURED"
        elif P2 < 0.5:
            wd = "NO POWER"
        elif abs(z) < 2:
            wd = "NO DIRECTION SIGNAL"
        else:
            wd = "UNDECIDED"
        words[f] = wd
        P(f"\nWORD ({f}): {wd}   [z = {z:+.2f}; bare-law combined prediction {pred:+.4f}; (Delta - pred)/sigma "
          f"{(c['delta'] - pred) / c['sigma']:+.2f}; bare-law power P2 {P2:.2f}, P3 {P3:.2f}]")
        for s in SAMPLES:
            r = stat["split"][s]; zz = r["delta"] / r["sigma"]; pb = r["hyp"]["BARE"]["pred"]
            P(f"  information, {s}: z {zz:+.2f}; bare-law prediction {pb:+.4f}; P2 {pw[s]['BARE']['P2']:.2f}")
        # size needed: sigma at which the bare law reaches 3 sigma, and pairs needed (sigma ~ 1/sqrt(N))
        npair = 7416 + 13111
        if abs(pred) > 0:
            need = npair * (3 * c["sigma"] / abs(pred)) ** 2
            P(f"  pairs needed for the bare-law combined prediction to sit 3 sigma from zero (sigma ~ N^-1/2): about {need:,.0f}")
            ub = abs(pred) + 2 * c["hyp"]["BARE"]["pred_se"]
            P(f"  with the prediction's upper bound |pred| + 2 SE = {ub:.4f}: about {npair * (3 * c['sigma'] / ub) ** 2:,.0f} pairs; "
              f"with the registered E5 size +0.0046 (cross-check only): about {npair * (3 * c['sigma'] / 0.0046) ** 2:,.0f} pairs")
        rf = dict(stat={k: {s: {kk: vv for kk, vv in v.items() if kk != "hyp"} | {"pred": {h: v["hyp"][h].get("pred") for h in HYPS},
                                                                                   "pred_se": {h: v["hyp"][h].get("pred_se") for h in HYPS}}
                            for s, v in stat[k].items()} for k in stat},
                  power=pw, second_path=dict(delta_U=dU, sigma_U=sigU, pass_=bool(sp_ok), pred=predU), nulls_absent=bool(nul_abs),
                  rot90_ok=bool(rot_ok), twins=tw, word=wd, z=z)
        res[f] = rf
    cl = D["close"]
    P(f"\n(b) close pool 0.3-2 kAU, 250 pc only: Delta {cl['stat'] - cl['perm_mean']:+.4f} +- {max(cl['err_boot'], cl['perm_sd']):.4f} "
      f"(reference = permutation mean; no mock); shell NOT AVAILABLE")
    res["words"] = words
    json.dump(res, open(os.path.join(HERE, "an2_result.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "an2_result.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
