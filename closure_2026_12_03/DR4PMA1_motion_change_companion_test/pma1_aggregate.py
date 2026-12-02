#!/usr/bin/env python3
"""DR4PMA1 aggregation: reads the scratch pma1_raw.json (pma1_run.py) and pma1_build.json; applies the frozen statistics, twins and
words (FROZEN_CRITERIA.md); writes pma1_results.json / pma1_results.out here.
POST HOC, information only; statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/pma1")
FOOT = ("canonical", "alt")
OUT = []


def P(s=""):
    print(s); OUT.append(s)


def wm_rows(A, sig):
    w = 1 / np.asarray(sig) ** 2
    A = np.atleast_2d(np.asarray(A, float))
    ok = np.isfinite(A) & np.isfinite(w)
    return np.sum(np.where(ok, A * w, 0), 1) / np.sum(np.where(ok, w, 0), 1)


def main():
    raw = json.load(open(os.path.join(SCR, "pma1_raw.json")))
    B = json.load(open(os.path.join(HERE, "pma1_build.json")))
    D, RS, meta, ck, d3, s5 = raw["data"], raw["res"], raw["meta"], raw["checks"], raw["d3"], raw["step5"]
    R = len(RS)
    v = B["validation"]
    # ---------------- validation rule
    a_ok = v["nss_any"]["f3"] >= 2 * v["nss_any"]["f3_ctlG"] and (v["nss_any"]["f3"] - v["nss_any"]["f3_ctlG"]) / v["nss_any"]["f3_err"] >= 5
    ru = [x["f3"] for x in v["ruwe"]]; ol = [x["f3"] for x in v["overlum"]]
    b_ok = all(np.diff(ru) > 0) and all(np.diff(ol) > 0) and ru[-1] / ru[0] >= 2 and ol[-1] / ol[0] >= 2
    meds = [x["medS"] for x in v["by_G"]] + [x["medS"] for x in v["by_dist"]] + [x["medS"] for x in v["by_pix12"]]
    meds = [m for m in meds if np.isfinite(m)]
    c_ok = all(abs(m / 1.1774 - 1) <= 0.05 for m in meds)
    VAL = a_ok and b_ok and c_ok
    P("DR4PMA1 -- does the DR4 wide-binary excess follow the change of proper motion between DR3 and DR4? POST HOC, INFORMATION ONLY;")
    P("statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
    P(f"R = {R} Newton + noise mock skies. Checks: " + ", ".join(f"{k} {x}" for k, x in ck.items()))
    P(f"Validation: (a) {a_ok} [{v['nss_any']['f3']:.3f} +- {v['nss_any']['f3_err']:.3f} vs G-matched {v['nss_any']['f3_ctlG']:.3f}]; "
      f"(b) {b_ok} [RUWE {ru[0]:.4f} -> {ru[-1]:.3f}; over-lum {ol[0]:.3f} -> {ol[-1]:.3f}]; (c) {c_ok} [median S {min(meds):.3f} .. {max(meds):.3f}] -> "
      f"{'PASS' if VAL else 'FAIL'}")

    def stat(sn, A=None, Dd=None):
        d = (Dd or D)[sn]
        A = np.array([x["rb"][sn] for x in RS]) if A is None else np.asarray(A)
        pw = wm_rows(A, d["sig"])
        pm, mc = float(np.mean(pw)), float(np.std(pw, ddof=1) / math.sqrt(len(pw)))
        mwm, merr = d["wm"]
        delta = mwm - pm; sd = math.hypot(merr, mc)
        return dict(n=d["n"], meas=mwm, err=merr, pred=pm, mc=mc, delta=delta, sig=sd, pull=delta / sd, bins=d["rb"], bsig=d["sig"],
                    bpred=np.nanmean(A, 0).tolist())

    def gam(sn):
        if "gamma" not in D[sn]:
            return None
        out = {}
        for f in FOOT:
            g, sg, kap = D[sn]["gamma"][f]
            mk = np.array([x["gamma"][f][sn] for x in RS], float)
            mk = mk[np.isfinite(mk)]
            if not np.isfinite(g) or len(mk) < 8:
                out[f] = None; continue
            e = math.hypot(sg, mk.std(ddof=1) / math.sqrt(len(mk)))
            out[f] = dict(data=g, sig_fit=sg, pred=float(mk.mean()), pred_sd=float(mk.std(ddof=1)), delta=g - float(mk.mean()), err=e,
                          pull=(g - float(mk.mean())) / e, nfit=len(mk))
        return out

    T = {sn: stat(sn) for sn in D}
    G_ = {sn: gam(sn) for sn in D}

    def DD(a, b):
        x = T[a]["delta"] - T[b]["delta"]; e = math.hypot(T[a]["sig"], T[b]["sig"])
        return x, e, x / e

    def DDg(a, b, f):
        ga, gb = G_[a], G_[b]
        if ga is None or gb is None or ga[f] is None or gb[f] is None:
            return None
        x = ga[f]["delta"] - gb[f]["delta"]; e = math.hypot(ga[f]["err"], gb[f]["err"])
        return x, e, x / e

    def row(sn, label):
        t = T[sn]; g = G_.get(sn)
        gs = ""
        if g is not None:
            gs = " | gamma data / N+n: " + "; ".join(
                (f"{f} {g[f]['data']:.4f} +- {g[f]['sig_fit']:.4f} / {g[f]['pred']:.4f} (excess {g[f]['delta']:+.4f} +- {g[f]['err']:.4f}, {g[f]['pull']:+.2f} s)"
                 if g[f] else f"{f} no fit") for f in FOOT)
        P(f"  {label:34s} n {t['n']:5d}  r_b {t['meas']:+.4f} +- {t['err']:.4f}  N+n {t['pred']:+.4f}  excess {t['delta']:+.4f} +- {t['sig']:.4f} ({t['pull']:+.2f} s){gs}")

    def word(q, t1, t3, use_gamma=None):
        if not VAL:
            return "NO POWER", None
        if use_gamma is None:
            dd = DD(t3, t1); qp = T[q]["pull"]
        else:
            dd = DDg(t3, t1, use_gamma)
            if dd is None or G_[q] is None or G_[q][use_gamma] is None:
                return "MIXED (no fit)", None
            qp = G_[q][use_gamma]["pull"]
        if dd[2] >= 3 and abs(qp) <= 2:
            w = "EXCESS FOLLOWS THE MOTION CHANGE"
        elif abs(dd[2]) < 1.5 and qp >= 2:
            w = "EXCESS INDEPENDENT OF THE MOTION CHANGE"
        else:
            w = "MIXED"
        return w, dict(DD=dd, Q_pull=qp)

    res = dict(R=R, checks=ck, validation=dict(a=a_ok, b=b_ok, c=c_ok, PASS=VAL), tables={}, words={})
    for tag, lab in (("", "whole catalogue"), ("R_", "cleanest RUWE third (RUWE_max <= 1.0127)"), ("L_", "low-mass half (M_tot < 1.2535)")):
        P(""); P(f"== {lab} ==")
        if tag:
            row(tag + "all", "all of it")
        else:
            row("all", "all")
        for g, l in (("Q", "Q both quiet (S1, S2 < 1.1774)"), ("NQ", "NQ not both quiet"), ("T1", "T1 bottom S_pair tercile"), ("T2", "T2 middle tercile"),
                     ("T3", "T3 top tercile"), ("X3", "X3 S_pair > 3"), ("B3", "B3 S_pair <= 3")):
            row(tag + g, l)
        for a_, b_ in (("T3", "T1"), ("NQ", "Q"), ("X3", "B3"), ("T2", "T1")):
            x = DD(tag + a_, tag + b_)
            gs = "; ".join(f"{f} {y[0]:+.4f} +- {y[1]:.4f} ({y[2]:+.2f} s)" if (y := DDg(tag + a_, tag + b_, f)) else f"{f} n/a" for f in FOOT)
            P(f"  DD({a_} - {b_}): r_b {x[0]:+.4f} +- {x[1]:.4f} ({x[2]:+.2f} s) | gamma {gs}")
        wr = word(tag + "Q", tag + "T1", tag + "T3")
        wg = {f: word(tag + "Q", tag + "T1", tag + "T3", f) for f in FOOT}
        P(f"  WORD (r_b): {wr[0]}" + ("" if wr[1] is None else f"  [DD(T3-T1) {wr[1]['DD'][2]:+.2f} s; Q pull {wr[1]['Q_pull']:+.2f} s]"))
        for f in FOOT:
            P(f"  WORD (gamma, {f}): {wg[f][0]}" + ("" if wg[f][1] is None else f"  [DD(T3-T1) {wg[f][1]['DD'][2]:+.2f} s; Q pull {wg[f][1]['Q_pull']:+.2f} s]"))
        res["words"][lab] = dict(r_b=wr[0], gamma={f: wg[f][0] for f in FOOT})
    P(""); P("== variant (information): terciles of P_pair (G-bin field percentile) ==")
    for g in ("P1", "P2", "P3"):
        row(g, g)
    x = DD("P3", "P1"); P(f"  DD(P3 - P1): r_b {x[0]:+.4f} +- {x[1]:.4f} ({x[2]:+.2f} s)")
    # group context
    P(""); P("Group context (medians): " + "; ".join(f"{g}: G_faint {m['G_faint']:.2f}, d {m['d']:.0f} pc, M_tot {m['Mt']:.2f}, RUWE_max {m['ruwe']:.3f}, "
                                                  f"dv_max {meta['dvmax_kms_med'][g]:.3f} km/s = {meta['dvmax_over_vcirc_med'][g]:.2f} v_circ"
                                                  for g, m in meta["group_means"].items()))
    # ---------------- twins
    P(""); P("== twins ==")
    sh = []
    for seed in range(11, 31):
        a_, b_ = f"sh{seed}_T3", f"sh{seed}_T1"
        T[a_], T[b_] = stat(a_), stat(b_)
        sh.append(DD(a_, b_))
    pulls = np.array([x[2] for x in sh]); dds = np.array([x[0] for x in sh])
    t1_ok = int(np.sum(np.abs(pulls) > 2)) <= 3 and abs(dds.mean()) <= 3 * np.mean([x[1] for x in sh]) / math.sqrt(20)
    P(f"T1 (S_pair shuffled within fainter-star G bins, 20 seeds): DD pulls {np.round(pulls, 2).tolist()}; beyond 2 s: {int(np.sum(np.abs(pulls) > 2))}; "
      f"mean DD {dds.mean():+.4f} -> {'PASS' if t1_ok else 'FAIL'}")
    base = {g: wm_rows(np.array([x["rb"][g] for x in RS]), D[g]["sig"]) for g in ("T1", "T3")}
    plant = {g: wm_rows(np.array([x["t2"][g] for x in RS]), D[g]["sig"]) for g in ("T1", "T3")}
    sh1 = plant["T1"] - base["T1"]; sh3 = plant["T3"] - base["T3"]
    dd_data_sig = DD("T3", "T1")[1]
    t2_ok = bool(np.all(sh1 == 0) and abs(np.mean(sh3 - sh1) - np.mean(sh3)) < 1e-12 and np.mean(sh3) / dd_data_sig >= 3)
    P(f"T2 (0.2 km/s per axis planted on T3 mock pairs): T1 shift {np.mean(sh1):+.4f} (exactly 0: {bool(np.all(sh1 == 0))}); T3 shift {np.mean(sh3):+.4f} "
      f"+- {np.std(sh3, ddof=1)/math.sqrt(R):.4f}; planted DD = {np.mean(sh3 - sh1):+.4f} = {np.mean(sh3)/dd_data_sig:+.1f} data sigma -> {'PASS' if t2_ok else 'FAIL'}")
    res["twins"] = dict(T1=dict(pulls=pulls.tolist(), PASS=t1_ok), T2=dict(T3_shift=float(np.mean(sh3)), T1_shift=float(np.mean(sh1)),
                                                                     in_data_sigma=float(np.mean(sh3) / dd_data_sig), PASS=t2_ok))
    # ---------------- step 5
    P(""); P("== step 5: DR3 relative motions of the same pairs ==")
    P(f"K5: 4.74047 |d_mu_rel,DR4| d / 1000 reproduces v_perp to 1e-3 in {s5['K5_frac']:.4f} of pairs; vtilde arrays in the same order: {s5['vt_order_identity']}")
    P(f"Q_pair (pair change in calibrated units): median {s5['Qp_med']:.3f} (noise alone 1.177), robust width {s5['Qp_width']:.3f}, fraction > 3 "
      f"{s5['Qp_f3']:.4f} (noise alone 0.011); |change of relative velocity| 50/90/99 pct {np.round(s5['dvrel_kms_pct'], 3).tolist()} km/s, median "
      f"{s5['dvrel_over_vcirc_med']:.3f} v_circ; vtilde_DR3 / vtilde_DR4 5/25/50/75/95 pct {np.round(s5['vt3_over_vt4_pct'], 3).tolist()}")
    P(f"Spearman(Q_pair, vtilde_DR4) {s5['spearman_Qp_vt4']:+.3f}; Spearman(S_pair, vtilde_DR4) {s5['spearman_Sp_vt4']:+.3f}")
    P(f"Pairs above the Newton model's 90th percentile of vtilde in their bin: {s5['n_hi_v']} ({s5['frac_hi_v']:.3f}; Newton 0.10). Their Q_pair: median "
      f"{s5['Qp_med_hi_v']:.3f} vs {s5['Qp_med_rest']:.3f}, fraction > 3 {s5['Qp_f3_hi_v']:.4f} vs {s5['Qp_f3_rest']:.4f}; their S_pair median {s5['Sp_med_hi_v']:.3f} vs {s5['Sp_med_rest']:.3f}")
    A3 = np.array([x["dr3"]["rb"]["all"] for x in RS])
    t3all = stat("all", A3, d3)
    P(f"r_b from DR3 motions (all): {t3all['meas']:+.4f} +- {t3all['err']:.4f}; Newton + noise with DR3 errors {t3all['pred']:+.4f}; excess {t3all['delta']:+.4f} "
      f"+- {t3all['sig']:.4f} ({t3all['pull']:+.2f} s); DR4 excess {T['all']['delta']:+.4f} +- {T['all']['sig']:.4f}")
    P("  bins DR3: " + " ".join(f"{x:+.4f}" for x in t3all["bins"]) + " | pred " + " ".join(f"{x:+.4f}" for x in t3all["bpred"]))
    P("  bins DR4: " + " ".join(f"{x:+.4f}" for x in T["all"]["bins"]) + " | pred " + " ".join(f"{x:+.4f}" for x in T["all"]["bpred"]))
    g3 = {}
    for f in FOOT:
        g, sg, _ = d3["all"]["gamma"][f]
        mk = np.array([x["dr3"]["gamma"][f] for x in RS], float); mk = mk[np.isfinite(mk)]
        g3[f] = dict(data=g, sig_fit=sg, pred=float(mk.mean()), delta=g - float(mk.mean()))
        P(f"  gamma from DR3 motions, {f}: {g:.4f} +- {sg:.4f}; Newton + noise (DR3 errors) {mk.mean():.4f}; excess {g - mk.mean():+.4f} "
          f"(DR4: {G_['all'][f]['delta']:+.4f})")
    q3 = {}
    for g in ("QP1", "QP2", "QP3"):
        q3[g] = stat(g)
        row(g, f"{g} Q_pair tercile (DR4 r_b)")
    x = DD("QP3", "QP1")
    gs = "; ".join(f"{f} {y[0]:+.4f} +- {y[1]:.4f} ({y[2]:+.2f} s)" if (y := DDg("QP3", "QP1", f)) else f"{f} n/a" for f in FOOT)
    P(f"  DD(QP3 - QP1): r_b {x[0]:+.4f} +- {x[1]:.4f} ({x[2]:+.2f} s) | gamma {gs}")
    for g in ("QP1", "QP2", "QP3"):
        tt = stat(g, np.array([xx["dr3"]["rb"][g] for xx in RS]), d3)
        P(f"  {g} with DR3 motions: r_b {tt['meas']:+.4f} +- {tt['err']:.4f}, N+n(DR3) {tt['pred']:+.4f}, excess {tt['delta']:+.4f} ({tt['pull']:+.2f} s)")
    res["step5"] = dict(s5, dr3_all=t3all, dr3_gamma=g3)
    res["tables"] = {k: {kk: vv for kk, vv in t.items()} for k, t in T.items() if not k.startswith("sh")}
    res["gamma"] = {k: g for k, g in G_.items() if g is not None and not k.startswith("sh")}
    res["meta"] = meta
    json.dump(res, open(os.path.join(HERE, "pma1_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "pma1_results.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
