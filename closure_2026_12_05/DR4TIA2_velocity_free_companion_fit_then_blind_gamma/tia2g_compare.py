#!/usr/bin/env python3
"""DR4TIA2 stage 3 comparison (FROZEN_CRITERIA.md section 5), committed before it runs; run ONCE. Reads blind_outputs.json and
the registered CSV; per footing (never pooled): the prediction against the registered reading, the bracket, the alternative
eccentricity law, the secondary patterns, the machinery check, the twin, and the word.
  caffeinate -i nice -n 17 python3 -I -B tia2g_compare.py       writes tia2g_compare.out / .json
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
A residual is not a measurement of gravity; a reproduction does not show that gravity is Newtonian. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
import numpy as np
import tia2g_base as L

TIA1_P0 = {"canonical": 0.993, "alt": 0.992}
GROUPS = [("S", i, f"sep {a}-{b} kAU") for i, (a, b) in enumerate(L.SEP_EDGES)] + [("M", 0, "light mass half"), ("M", 1, "heavy mass half")] + \
         [("R", 0, "RUWE third low"), ("R", 1, "RUWE third mid"), ("R", 2, "RUWE third top")]


def pct(x, q):
    return float(np.percentile(x, q))


def main():
    t0 = time.time()
    out = []

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4TIA2 stage 3 comparison (run once). " + L.HDR)
    P("A residual is not a measurement of gravity; a reproduction does not show that gravity is Newtonian.")
    B = json.load(open(os.path.join(L.HERE, "blind_outputs.json")))["skies"]
    D = L.post()
    S = L.load_sample(); mods = L.models()
    # the data: the registered CSV through the copy (gamma-hat must equal the registered value), group medians, bootstrap
    fit_d, gN, vt = L.fit_csv(L.CSV_REG, mods, np.random.default_rng([L.FIT_SEED, 7, 99, 0]))
    c, st, n = S["c"], S["st"], S["n"]
    sep, Mt = c["sep_kAU"], c["M1_msun"] + c["M2_msun"]
    rmax = np.fmax(st["ruwe"][:n], st["ruwe"][n:])
    gd = L.group_medians(sep, Mt, rmax, vt, S["edges"])
    rng = np.random.default_rng(20261205990)
    boots = []
    for _ in range(200):
        ii = rng.integers(0, n, n)
        boots.append(L.group_medians(sep[ii], Mt[ii], rmax[ii], vt[ii], S["edges"]))
    def gval(g, kind, i):
        return g[kind][i]
    dval = np.array([gval(gd, k, i) for k, i, _ in GROUPS])
    dsd = np.array([np.nanstd([gval(b, k, i) for b in boots], ddof=1) for k, i, _ in GROUPS])
    res = {"data_fit": fit_d, "W_U": D["W_U"], "f_hi": D["f_hi"]}
    P(f"registered CSV through the copy: canonical {fit_d['canonical']['g']:.4f} (kappa {fit_d['canonical']['kap']:.3f}), "
      f"alt {fit_d['alt']['g']:.4f} (kappa {fit_d['alt']['kap']:.3f}); registered 1.1375 / 1.1575")
    P(f"skies: " + ", ".join(f"{p} {len(v)}" for p, v in B.items()))
    for f in L.FOOTS:
        reg, reg_fit, reg_tot = L.REG[f]
        P(f"\n================ footing {f} (registered {reg} +- {reg_fit} fit, {reg_tot} total) ================")
        G = {p: np.array([s_["fit"][f]["g"] for s_ in v]) for p, v in B.items() if v}
        K = {p: np.array([s_["fit"][f]["kap"] for s_ in v]) for p, v in B.items() if v}
        for p in G:
            bad = ~np.isfinite(G[p])
            if bad.any():
                P(f"  {p}: {int(bad.sum())} skies without a fit (left out)")
                G[p] = G[p][~bad]
        m0 = abs(G["P0T"].mean() - TIA1_P0[f])
        mach = m0 <= 0.02
        P(f"machinery check: P0T mean {G['P0T'].mean():.4f} (sd {G['P0T'].std(ddof=1):.4f}, {len(G['P0T'])} skies) against DR4TIA1's "
          f"P0 {TIA1_P0[f]}: |diff| {m0:.4f} -> {'PASS' if mach else 'FAIL'}; P0C (alpha 1.371) {G['P0C'].mean():.4f} (sd {G['P0C'].std(ddof=1):.4f})")
        tb, tb0 = ("TBPc", "TB0c") if f == "canonical" else ("TBPa", "TB0a")
        dtw = G[tb].mean() - G["PREDC"].mean(); dpl = G[tb0].mean() - G["P0C"].mean()
        se = np.sqrt(sum(G[p].var(ddof=1) / len(G[p]) for p in (tb, "PREDC", tb0, "P0C")))
        twin = (abs(dtw - dpl) <= 2 * se + 0.02) and dtw > 0
        P(f"twin (planted boost 1.10 with the fitted companions): read back {dtw:+.4f} above the companions-alone prediction; planted "
          f"amount (boost alone minus none) {dpl:+.4f}; combined SE {se:.4f} -> {'PASS' if twin else 'FAIL'}")

        def stats(p):
            g = G[p]
            return dict(n=len(g), mean=float(g.mean()), sd=float(g.std(ddof=1)), p2_5=pct(g, 2.5), p16=pct(g, 16), p50=pct(g, 50),
                        p84=pct(g, 84), p97_5=pct(g, 97.5), q=float(np.mean(g >= reg)), resid=float(reg - g.mean()),
                        resid_err=float(np.sqrt(reg_tot ** 2 + g.var(ddof=1))), kap_mean=float(K[p].mean()), kap_sd=float(K[p].std(ddof=1)))
        R = {p: stats(p) for p in ("PREDC", "FIXC", "HIC", "PREDT", "P0C", "P0T")}
        pw = float(np.sqrt(max(0.0, R["PREDC"]["sd"] ** 2 - R["FIXC"]["sd"] ** 2)))
        P(f"\nprediction (gamma-hat): set, skies, mean, sd, 2.5 / 16 / 50 / 84 / 97.5 %, share >= registered, residual (registered - mean) "
          f"+- error = sigma, mean kappa")
        for p, lab in (("PREDC", "PRED-C (fitted companions; low end)"), ("HIC", "HI-C (plus invisible W_U companions; high end)"),
                       ("FIXC", "FIX-C (posterior mean only)"), ("PREDT", "PRED-T (thermal; alternative)"), ("P0C", "P0C (none)")):
            r = R[p]
            P(f"  {lab:48s} {r['n']:3d}  {r['mean']:.4f}  {r['sd']:.4f}  {r['p2_5']:.3f} / {r['p16']:.3f} / {r['p50']:.3f} / {r['p84']:.3f} / "
              f"{r['p97_5']:.3f}  q {r['q']:.3f}  resid {r['resid']:+.4f} +- {r['resid_err']:.4f} = {r['resid'] / r['resid_err']:+.2f} sigma  kappa {r['kap_mean']:.3f}")
        P(f"  spread of PRED-C: sky-to-sky {R['FIXC']['sd']:.4f} (FIX-C), posterior width {pw:.4f}; bracket: PRED-C mean {R['PREDC']['mean']:.4f} "
          f"to HI-C mean {R['HIC']['mean']:.4f} (f_hi {D['f_hi']:.4f} per star)")
        # secondary patterns
        P("\nsecondary patterns: data group median (bootstrap sd) and each set's mean (sd) with z = (data - mean) / sqrt(sd^2 + boot^2); "
          "excess vs P0C in brackets")
        zs = {}
        gm = {}
        for p in ("PREDC", "HIC", "PREDT", "P0C"):
            arr = np.array([[gval(s_["grp"], k, i) for k, i, _ in GROUPS] for s_ in B[p]])
            gm[p] = (np.nanmean(arr, 0), np.nanstd(arr, 0, ddof=1))
        for p in ("PREDC", "HIC"):
            m, s_ = gm[p]
            z = (dval - m) / np.sqrt(s_ ** 2 + dsd ** 2)
            zk = (fit_d[f]["kap"] - R[p]["kap_mean"]) / R[p]["kap_sd"]
            zs[p] = np.r_[z, zk]
        p0m = gm["P0C"][0]
        for j, (_, _, lab) in enumerate(GROUPS):
            P(f"  {lab:18s} data {dval[j]:.4f} ({dsd[j]:.4f}) [{dval[j] / p0m[j] - 1:+.3f}]   PRED-C {gm['PREDC'][0][j]:.4f} ({gm['PREDC'][1][j]:.4f}) "
              f"[{gm['PREDC'][0][j] / p0m[j] - 1:+.3f}] z {zs['PREDC'][j]:+.2f}   HI-C {gm['HIC'][0][j]:.4f} [{gm['HIC'][0][j] / p0m[j] - 1:+.3f}] z {zs['HIC'][j]:+.2f}"
              f"   PRED-T [{gm['PREDT'][0][j] / p0m[j] - 1:+.3f}]")
        P(f"  {'kappa':18s} data {fit_d[f]['kap']:.4f}   PRED-C {R['PREDC']['kap_mean']:.4f} ({R['PREDC']['kap_sd']:.4f}) z {zs['PREDC'][-1]:+.2f}   "
          f"HI-C {R['HIC']['kap_mean']:.4f} ({R['HIC']['kap_sd']:.4f}) z {zs['HIC'][-1]:+.2f}")
        sec_ok = {p: bool(np.all(np.abs(zs[p]) <= 2)) for p in zs}
        P(f"  all secondary |z| <= 2: PRED-C {sec_ok['PREDC']} ({int(np.sum(np.abs(zs['PREDC']) > 2))} beyond), HI-C {sec_ok['HIC']} "
          f"({int(np.sum(np.abs(zs['HIC']) > 2))} beyond)")
        # SCAN (information)
        xs, ys, sh = [0.0], [R["PREDC"]["mean"]], [float(np.mean([s_["comp"]["share_pairs_with_invisible"] for s_ in B["PREDC"]]))]
        for p, fv in L.SCAN_F.items():
            if B.get(p):
                xs.append(fv); ys.append(float(np.nanmean(G[p]))); sh.append(float(np.mean([s_["comp"]["share_pairs_with_invisible"] for s_ in B[p]])))
        o_ = np.argsort(xs); xs, ys, sh = np.array(xs)[o_], np.array(ys)[o_], np.array(sh)[o_]
        P("\nSCAN (information): invisible W_U companions per star -> mean gamma-hat, share of surviving pairs carrying one")
        for a, b_, cc in zip(xs, ys, sh):
            P(f"  f_inv {a:.2f}: {b_:.4f}, pairs with a W_U companion {cc:.3f}")
        need = None
        if ys.max() >= reg >= ys.min():
            j = int(np.flatnonzero(ys >= reg)[0])
            if j > 0:
                t = (reg - ys[j - 1]) / (ys[j] - ys[j - 1])
                need = dict(f_inv=float(xs[j - 1] + t * (xs[j] - xs[j - 1])), pair_share=float(sh[j - 1] + t * (sh[j] - sh[j - 1])))
        P(f"  registered value reached at: {need if need else 'not inside the scanned range'}")
        # word
        lo, hi = R["PREDC"], R["HIC"]
        if not mach:
            word = "NO WORD (MACHINERY)"
        elif not twin:
            word = "NO WORD (TWIN FAILED)"
        elif lo["p16"] <= reg <= hi["p84"]:
            if sec_ok["PREDC"] or sec_ok["HIC"]:
                word = "COMPANIONS FITTED WITHOUT VELOCITIES REPRODUCE THE REGISTERED READING"
            else:
                word = "NO WORD (inside the 68 % band, but secondary patterns beyond 2 sigma at both ends)"
        elif reg > lo["p97_5"] and reg > hi["p97_5"]:
            word = "A RESIDUAL REMAINS"
        elif reg > lo["p97_5"] and reg <= hi["p97_5"]:
            word = "DEPENDS ON THE UNCONSTRAINED COMPANIONS"
        elif reg < lo["p16"]:
            word = "NO WORD (registered value below the 16th percentile of PRED-C)"
        else:
            word = "NO WORD (registered value between the 84th and 97.5th percentiles)"
        P(f"\nWORD ({f}): {word}")
        if word == "A RESIDUAL REMAINS":
            P(f"  size: {lo['resid']:+.4f} ({lo['resid'] / lo['resid_err']:+.2f} sigma) at PRED-C; {hi['resid']:+.4f} ({hi['resid'] / hi['resid_err']:+.2f} sigma) at HI-C")
        res[f] = dict(stats=R, posterior_width=pw, machinery=mach, twin=dict(read=dtw, planted=dpl, se=float(se), pass_=twin),
                      secondary=dict(names=[g[2] for g in GROUPS] + ["kappa"], data=dval.tolist(), data_sd=dsd.tolist(),
                                     z_PREDC=zs["PREDC"].tolist(), z_HIC=zs["HIC"].tolist(), ok=sec_ok,
                                     PREDC=gm["PREDC"][0].tolist(), HIC=gm["HIC"][0].tolist(), P0C=p0m.tolist(), PREDT=gm["PREDT"][0].tolist()),
                      scan=dict(f=xs.tolist(), g=ys.tolist(), pair_share=sh.tolist(), need=need), word=word)
    P(f"\ndone ({time.time() - t0:.0f} s). " + L.HDR)
    L.jdump(res, os.path.join(L.HERE, "tia2g_compare.json"))
    open(os.path.join(L.HERE, "tia2g_compare.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
