#!/usr/bin/env python3
"""DR4OF1 twins (FROZEN_CRITERIA.md section 7) and the independent second path (section 8). Reads of1_fit.json for the headline
model (T_M and the second path's rho).  POST HOC, information only.
  OF1_SCRATCH=<sky folder> python3 -I -B of1_twins.py [nproc]
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, math, time
import multiprocessing as mp
import numpy as np
from scipy.stats import chi2 as CHI2
import of1_common as C
import of1_fit as F

L = []
PLANT = {"T_a": ({"a": 0.06}, "a"), "T_b": ({"sb": 0.05}, "b"), "T_c": ({"dl": 0.10}, "c"), "T_d": ({"sd": 0.30, "mu": 0.30}, "d")}
TWJ = {"T_a": 0, "T_b": 1, "T_c": 2, "T_d": 3, "T_N": 4, "T_M": 5}
TW = {}


def P(s=""):
    print(s, flush=True); L.append(s)


def twin_data(name, th):
    """the twin sky's vtilde (alpha = 1.39 pool, no weights) with th planted; T_M: faintest quarter (fainter-star G) x 1.15."""
    out = {}
    for s in ("U", "S"):
        Dd = F.D[s]
        row = {k: (v[TWJ[name]:TWJ[name] + 1] if k != "dcat" else v) for k, v in TW[s].items()}
        vt = F.model_vt(Dd, th, Sk=row)[0]
        if name == "T_M":
            gf = Dd["var"]["G_faint"]
            vt = np.where(gf >= np.quantile(gf, 0.75), vt * 1.15, vt)
        out[s] = vt
    return out


def set_data(vts):
    for s in ("U", "S"):
        Dd = F.D[s]
        Dd["vt"] = vts[s]
        Dd["dmed"], Dd["derr"], _ = F.data_med(vts[s], Dd["cell"], Dd["ncell"])
        Dd["sig"] = np.sqrt(Dd["merr2"] + (Dd["derr"] / Dd["base"]) ** 2)
        Dd["rdat"] = Dd["dmed"] / Dd["base"] - 1


def twin_job(job):
    name, terms_list = job
    th = PLANT.get(name, ({}, None))[0]
    set_data(twin_data(name, th))
    smp = [F.D["U"], F.D["S"]]
    res = {}
    for terms in terms_list:
        r = F.fit(F.params_of(list(terms)), smp)
        r["aic"] = r["chi2"] + 2 * r["k"]
        res[terms] = r
    if name == "T_M":
        best = [t for t in terms_list if t][-1]
        res["G_table_U"] = F.group_table(F.D["U"], res[best]["th"], "G_faint", 4)
        res["G_table_S"] = F.group_table(F.D["S"], res[best]["th"], "G_faint", 4)
        res["ncell"] = int(sum(np.isfinite(F.D[s]["rdat"]).sum() for s in ("U", "S")))
    return name, res


# ---------------------------------------------------------------- second path: ln-mean statistic, direct alpha = 1.39 skies
def lnmean_groups(vals, w, grp, ng):
    ok = (vals < C.VTCAP) & (vals > 0) & (grp >= 0)
    sw = np.bincount(grp[ok], weights=w[ok], minlength=ng)
    sx = np.bincount(grp[ok], weights=w[ok] * np.log(vals[ok]), minlength=ng)
    with np.errstate(invalid="ignore", divide="ignore"):
        return sx / sw


def chi2_ln(th, samples):
    tot = 0.0
    for Dd in samples:
        vt = F.model_vt(Dd, th)
        w = F.weights(Dd, th.get("al", C.ALPHA0), al_pool=C.ALPHA0)
        m = lnmean_groups(vt.ravel(), w.ravel(), np.tile(Dd["cell"], vt.shape[0]), Dd["ncell"])
        r = Dd["ln_dat"] - (m - Dd["ln_base"])
        ok = np.isfinite(r)
        tot += float(np.sum((r[ok] / Dd["ln_sig"][ok]) ** 2))
    return tot


def second_job(terms):
    F.chi2_of = chi2_ln
    r = F.fit(F.params_of(list(terms)), [F.D["U"], F.D["S"]])
    r["aic"] = r["chi2"] + 2 * r["k"]; r["terms"] = terms
    return r


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    FJ = json.load(open(os.path.join(C.HERE, "of1_fit.json")))
    head = FJ["word"]["best_no_a"]
    P("DR4OF1 twins and second path (POST HOC, information only). " + C.HDR)
    P(f"  headline model from of1_fit.json: best without a = {head}; best single = {FJ['word']['best_single']}")
    for s in ("U", "S"):
        F.D[s] = F.prep(s); F.setup_sample(F.D[s])
        F.D[s]["merr2"] = np.maximum(F.D[s]["sig"] ** 2 - (F.D[s]["derr"] / F.D[s]["base"]) ** 2, 0.0)
        T = F.prep(s, kind="twin")["Sk"]
        TW[s] = T
    R = {}
    singles = ["", "a", "b", "c", "d"]
    jobs = [(nm, singles) for nm in ("T_a", "T_b", "T_c", "T_d")] + [("T_N", ["", "a", "b", "c", "d", "e", "f"]), ("T_M", ["", "a", head])]
    with mp.get_context("fork").Pool(nproc) as Pp:
        for nm, res in Pp.imap_unordered(twin_job, jobs):
            R[nm] = res
    P(f"[twins] done ({time.time() - t0:.0f} s)")
    # confusion matrix
    P("\nConfusion matrix (rows planted, columns single term; entry = AIC - row minimum; * = best):")
    P("| planted | a | b | c | d | recovered size (planted) | pass |")
    P("|---|---|---|---|---|---|---|")
    conf, passes = {}, {}
    for nm, (th, t) in PLANT.items():
        r = R[nm]
        aics = {x: r[x]["aic"] for x in "abcd"}
        mn = min(aics.values()); best = min(aics, key=aics.get)
        conf[nm] = best
        rec = r[t]
        ok_size = all(abs(rec["th"][p] - v) <= 3 * max(rec["err"].get(p, 0) or 0, 1e-9) for p, v in th.items())
        passes[nm] = (best == t) and ok_size
        P(f"| {nm} ({t}) | " + " | ".join(f"{aics[x] - mn:.1f}{'*' if x == best else ''}" for x in "abcd") +
          f" | {F.fmt_th(rec['th'], rec['err'])} ({th}) | {'PASS' if passes[nm] else 'FAIL'} |")
    rN = R["T_N"]
    impr = max(rN[""]["chi2"] - rN[t]["chi2"] for t in "abcdef")
    aN = rN["a"]["th"]["a"]; eN = rN["a"]["err"]["a"]
    passes["T_N"] = abs(aN) < 2 * eN and impr < 9
    P(f"\nT_N Newton sky: flat a {aN:+.4f} +- {eN:.4f}; largest single-term chi2 improvement {impr:.1f} (Newton chi2 {rN['']['chi2']:.1f}) -> "
      f"{'PASS' if passes['T_N'] else 'FAIL'}")
    rM = R["T_M"]
    gU, gS = rM["G_table_U"], rM["G_table_S"]
    zU = gU[-1]["ex_best"] / gU[-1]["err"]; zS = gS[-1]["ex_best"] / gS[-1]["err"]
    pM = float(CHI2.sf(rM[head]["chi2"], rM["ncell"] - rM[head]["k"]))
    caught = max(abs(zU), abs(zS)) >= 3 or pM < 0.01
    passes["T_M"] = caught
    P(f"T_M mutated subset (faintest quarter x 1.15) on a Newton sky, fitted with {head}: faintest-quarter residual U {gU[-1]['ex_best']:+.4f} "
      f"({zU:+.1f} sigma), S {gS[-1]['ex_best']:+.4f} ({zS:+.1f} sigma); chi2 {rM[head]['chi2']:.1f} p {pM:.2g} -> {'CAUGHT' if caught else 'NOT CAUGHT'}")
    P("  T_M fitted parameters: " + F.fmt_th(rM[head]["th"], rM[head]["err"]) + f"; flat a alone {rM['a']['th']['a']:+.4f} +- {rM['a']['err']['a']:.4f}")

    # ---------------- second path
    P("\n=== second path: per-cell mean ln(vtilde) against 16 skies drawn directly at alpha = 1.39 (no importance weights at the baseline) ===")
    for s in ("U", "S"):
        D2 = F.prep(s, kind="direct")
        D2["p_link"] = D2["p_ruwe"]
        vt = D2["vt"]; g = D2["cell"]; ng = D2["ncell"]
        ok = vt < C.VTCAP
        cnt = np.bincount(g[ok], minlength=ng).astype(float)
        mu = np.bincount(g[ok], weights=np.log(vt[ok]), minlength=ng) / np.maximum(cnt, 1)
        m2 = np.bincount(g[ok], weights=np.log(vt[ok]) ** 2, minlength=ng) / np.maximum(cnt, 1)
        sd = np.sqrt(np.maximum(m2 - mu ** 2, 0)) / np.sqrt(np.maximum(cnt - 1, 1))
        vt0 = F.model_vt(D2, {})
        per = np.array([lnmean_groups(vt0[r], np.ones(D2["n"]), g, ng) for r in range(D2["R"])])
        D2["ln_base"] = np.nanmean(per, 0)
        D2["ln_dat"] = np.where(cnt >= 10, mu - D2["ln_base"], np.nan)
        D2["ln_sig"] = np.hypot(sd, np.nanstd(per, 0, ddof=1) / math.sqrt(D2["R"]))
        F.D[s] = D2
    with mp.get_context("fork").Pool(nproc) as Pp:
        sp = Pp.map(second_job, ["", "a", "b", "c", "d", "e", "f", head, "a" + head])
    S2 = {r["terms"]: r for r in sp}
    for r in sp:
        P(f"  {r['terms'] or 'Newton':8s} chi2 {r['chi2']:.1f} AIC {r['aic']:.1f}  {F.fmt_th(r['th'], r['err'])}")
    bs2 = min((S2[t] for t in "abcdef"), key=lambda r: r["aic"])
    rho0_1 = FJ["word"]["rho0"]["rho"]; e1 = FJ["word"]["rho0"]["rho_err"]
    agree = (bs2["terms"] == FJ["word"]["best_single"]) and abs(S2["a"]["th"]["a"] - rho0_1) <= 2 * math.hypot(e1, S2["a"]["err"]["a"])
    P(f"  second path best single {bs2['terms']} (headline {FJ['word']['best_single']}); rho0 {S2['a']['th']['a']:+.4f} +- {S2['a']['err']['a']:.4f} "
      f"(headline {rho0_1:+.4f} +- {e1:.4f}); rho of {head}: {S2['a' + head]['th']['a']:+.4f} +- {S2['a' + head]['err']['a']:.4f} -> "
      f"{'AGREE' if agree else 'DISAGREE'}")
    out = dict(twins={k: v for k, v in R.items()}, confusion=conf, passes=passes, second_path=dict(fits=sp, best_single=bs2["terms"], agree=agree))
    json.dump(out, open(os.path.join(C.HERE, "of1_twins.json"), "w"), indent=1, default=float)
    open(os.path.join(C.HERE, "of1_twins.out"), "w").write("\n".join(L) + "\n")
    P(f"[done] {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
