#!/usr/bin/env python3
"""DR4PG3 calibration on mock skies (criteria sections 6-8), all before any data run.  No data vtilde enters anything.
Fits (checkpointed per chunk under work/cal/, atomic, resumable), the bound, K1-K8, twins (a)-(d) with their bites, the
second path's mock line and the forecast.  Writes pg3_cal.out / pg3_cal.json.
  caffeinate -i nice -n 17 python3 -I -B pg3_cal.py [--nproc 4] [--stage fits|report|all] [--only PREFIX] [--tms TP6c,...]
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg3_lib as R  # noqa: E402
import pg3_second as S2  # noqa: E402
sys.path.pop(0)
Q = R.Q
CAL = os.path.join(R.WORK, "cal")
G = {}
lines = []
TM = R.TM
OTHER = {"TP6c": "TP6a", "TP6a": "TP6c", "BLc": "BLa", "BLa": "BLc"}


def out(s=""):
    print(s, flush=True); lines.append(s)


def _term(sig, frm):
    raise SystemExit(143)


def tasks(tms):
    """(family, template fitted, rung, plant, skies, goodness of fit)."""
    T = []
    for tm in tms:
        T += [("C", tm, "LC", None, 60, True), ("HI", tm, "LC", None, 30, True), ("LO", tm, "LC", None, 30, True),
              ("NR", tm, "LC", None, 200, True), ("P_" + tm, tm, "LC", None, 100, True), ("TC_" + tm, tm, "LC", None, 60, False),
              ("K8m_" + tm, tm, "LC", None, 100, False), ("K8f_" + tm, tm, "LC", None, 100, False),
              ("P_" + tm, OTHER[tm], "LC", None, 40, False),
              ("NR", tm, "LC", "trend", 40, False), ("NR", tm, "LC", "mass", 40, False),
              ("NR", tm, 0, None, 40, False), ("NR", tm, 0, "trend", 40, False), ("NR", tm, 0, "mass", 40, False),
              ("NR", tm, 1, None, 40, False), ("NR", tm, 1, "mass", 40, False),
              ("NR", tm, 2, None, 40, False), ("NR", tm, 2, "mass", 40, False),
              ("C", tm, 2, None, 60, True),
              ("NR", tm, "S2", None, 40, False), ("C", tm, "S2", None, 30, False)]
    return T


def tname(t):
    fam, tm, rung, plant, nsk, g = t
    return f"{fam}_{tm}_L{rung}_{plant or 'none'}_{nsk}"


def step_of(rung):
    return 5 if rung == "S2" else (10 if rung == "LC" else 20)


def chunks(t):
    st = step_of(t[2])
    return [(t, k0, min(t[4], k0 + st)) for k0 in range(0, t[4], st)]


def sky_xb(fam, k, plant):
    base, cfg = G["base"], G["cfg"]
    vt, rb = {}, {}
    for t in R.TAGS:
        V, C, B = G["sky"][(t, fam)]
        v = V[k].astype(np.float64)
        if plant == "trend":
            v = v * (1.0 + G["kd"] * cfg[t]["conf"]["d"])
        elif plant == "mass":
            v = v * 1.05 ** -0.5
        vt[t] = v; rb[t] = B[k]
    return base.x_of(vt, cfg), base.sel_of(rb, cfg)


def run_chunk(arg):
    t, k0, k1 = arg
    fam, tm, rung, plant, nsk, g = t
    path = os.path.join(CAL, f"{tname(t)}_{k0:03d}.npz")
    if os.path.exists(path):
        return arg, 0.0
    t0 = time.time()
    row = G["rows"][tm]
    res = {k: [] for k in ("A", "sA", "conv", "p", "chi2", "f", "sf", "cfrac", "outside", "it")}
    for k in range(k0, k1):
        x, bins = sky_xb(fam, k, plant)
        if rung == "S2":
            if tm not in G["tb"]:
                G["tb"][tm] = S2.Tabs(row, R.X0, R.DX, R.NG, R.NB, R.EPS, R.HK)
            r = S2.second_fit(row, x, bins, G["tb"][tm])
            for kk in ("A", "sA", "conv", "f"):
                res[kk].append(r[kk])
            res["outside"].append(r["at_bound"])
            continue
        r = R.fit(row, x, bins, rung)
        res["A"].append(r["A"]); res["sA"].append(r["sA"]); res["conv"].append(r["conv"]); res["f"].append(r["f"])
        res["outside"].append(r["outside"]); res["it"].append(r["it"])
        if rung == "LC":
            res["sf"].append(r["sf"]); res["cfrac"].append(r["comp_frac"])
        if g:
            gg = R.gof(row, x, r)
            res["p"].append(gg["p"]); res["chi2"].append(gg["chi2"])
    tmp = path[:-4] + ".tmp.npz"
    try:
        np.savez(tmp, **{k: np.array(v) for k, v in res.items()}); os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return arg, time.time() - t0


def load_task(t):
    parts = [np.load(os.path.join(CAL, f"{tname(t)}_{c[1]:03d}.npz")) for c in chunks(t)]
    return {k: np.concatenate([p_[k] for p_ in parts]) for k in parts[0].files}


def ms(a):
    a = np.asarray(a, float)
    return float(np.mean(a)), float(np.std(a, ddof=1)), float(np.std(a, ddof=1) / math.sqrt(len(a)))


def pf(b):
    return "PASS" if b else "FAIL"


def report(tms):
    R_ = {"bound": {}, "K": {}, "twins": {}, "S2": {}, "forecast": {}, "rows": {}}
    ok_all = True
    fails = []
    out("")
    out("== Mock-sky fits, U+V, headline LC (mean A-hat, SD, mean sigma, SD / sigma-bar, coverage of the truth, fitted f, "
        "companion share) ==")
    for tm in tms:
        bd = R.bound_l2(G["rows"][tm])
        R_["bound"][tm] = bd
        for fam, nsk, g in (("NR", 200, True), ("P_" + tm, 100, True), ("C", 60, True), ("HI", 30, True), ("LO", 30, True),
                            ("TC_" + tm, 60, False), ("K8m_" + tm, 100, False), ("K8f_" + tm, 100, False)):
            truth = R.a_true(fam)
            d = load_task((fam, tm, "LC", None, nsk, g))
            m, sd, se = ms(d["A"]); sb = float(np.mean(d["sA"]))
            cov = float(np.mean(np.abs(d["A"] - truth) <= d["sA"]))
            rr = dict(n=int(len(d["A"])), truth=truth, mean=m, sd=sd, se=se, sbar=sb, sd_over_sbar=sd / sb, cover=cov,
                      bias_sig=(m - truth) / sb, f_med=float(np.median(d["f"])), f_mean=float(np.mean(d["f"])),
                      f_zero=int(np.sum(np.asarray(d["f"]) <= 1e-9)), cfrac=float(np.mean(d["cfrac"])),
                      nconv=int(np.sum(d["conv"])), nout=int(np.sum(d["outside"])), it_mean=float(np.mean(d["it"])))
            if g:
                rr["frac_p05"] = float(np.mean(d["p"] < 0.05))
            R_["rows"][f"{fam}_{tm}"] = rr
            out(f"  {tm:5s} {fam:9s}: n {rr['n']}, truth {truth:.4g}, mean A {m:+.4f} (SE {se:.4f}; {(m - truth) / sb:+.3f} sigma-bar), "
                f"SD {sd:.4f}, sigma-bar {sb:.4f}, SD/sigma-bar {sd / sb:.3f}, cover {cov:.3f}, f median {rr['f_med']:.3f} "
                f"(at 0 in {rr['f_zero']}), companion share {rr['cfrac']:.3f}, converged {rr['nconv']}, outside grid {rr['nout']}"
                + (f", p<0.05 {rr['frac_p05']:.3f}" if g else ""))
        out(f"  {tm:5s} bound sigma_CR(L2) {bd:.4f}" + (f" (gamma: {bd * (R.TP6G[R.TEMPL[tm][1]] - 1):.4f})" if tm.startswith("TP6") else ""))
    out("")
    out("== Lines K1-K8 (U+V, LC) ==")
    for tm in tms:
        rw = lambda f_: R_["rows"][f"{f_}_{tm}"]  # noqa: E731
        n_, p_, c_, h_, l_ = rw("NR"), rw("P_" + tm), rw("C"), rw("HI"), rw("LO")
        tc_, km_, kf_ = rw("TC_" + tm), rw("K8m_" + tm), rw("K8f_" + tm)
        k1 = abs(n_["mean"]) <= 0.2 * n_["sbar"] and abs(p_["mean"] - 1) <= 0.2 * p_["sbar"]
        k2 = 0.63 <= n_["cover"] <= 0.73 and 0.63 <= p_["cover"] <= 0.73
        k3r = n_["sd"] / R_["bound"][tm]; k3 = abs(k3r - 1) <= 0.25
        k4 = n_["frac_p05"] <= 0.10
        k5 = abs(c_["mean"]) <= 1.0 * c_["sbar"] and 0.53 <= c_["cover"] <= 0.84
        k6h = abs(h_["mean"]) <= 1.0 * h_["sbar"] and 0.46 <= h_["cover"] <= 0.90
        k6l = abs(l_["mean"]) <= 1.0 * l_["sbar"] and 0.46 <= l_["cover"] <= 0.90
        k7 = abs(tc_["mean"] - 1) <= 0.5 * tc_["sbar"] and 0.53 <= tc_["cover"] <= 0.84
        k8m = abs(km_["bias_sig"]) <= 0.2
        k8f = abs(kf_["bias_sig"]) <= 0.2
        K = dict(K1=k1, K2=k2, K3=k3, K4=k4, K5=k5, K6=k6h and k6l, K7=k7, K8=k8m and k8f, K6_HI=k6h, K6_LO=k6l,
                 K8m=k8m, K8f=k8f, K3_ratio=k3r)
        R_["K"][tm] = {k: (bool(v) if isinstance(v, (bool, np.bool_)) else v) for k, v in K.items()}
        for k in ("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8"):
            if not K[k]:
                ok_all = False; fails.append(f"{k} {tm}")
        out(f"  {tm:5s}: K1 {pf(k1)} (Newton {n_['bias_sig']:+.3f}, planted {p_['bias_sig']:+.3f} sigma-bar; mark 0.2); "
            f"K2 {pf(k2)} ({n_['cover']:.3f} / {p_['cover']:.3f}; band 0.63-0.73); K3 {pf(k3)} (SD / bound {k3r:.3f}); K4 {pf(k4)} "
            f"(p<0.05 in {n_['frac_p05']:.3f})")
        out(f"         K5 {pf(k5)} (C: mean {c_['bias_sig']:+.3f} sigma-bar, cover {c_['cover']:.3f}); K6 {pf(K['K6'])} "
            f"(HI {h_['bias_sig']:+.3f}, cover {h_['cover']:.3f}, {pf(k6h)}; LO {l_['bias_sig']:+.3f}, cover {l_['cover']:.3f}, {pf(k6l)})")
        out(f"         K7 {pf(k7)} (TC: mean A {tc_['mean']:+.4f}, {tc_['bias_sig']:+.3f} sigma-bar from 1, mark 0.5; cover {tc_['cover']:.3f}, "
            f"band 0.53-0.84); K8 {pf(K['K8'])} (off-grid A = {km_['truth']:.4g}: {km_['bias_sig']:+.3f}; band floor A = "
            f"{kf_['truth']:.4g}: {kf_['bias_sig']:+.3f} sigma-bar; mark 0.2)")
    out("")
    out("== Twins (U+V), each with the planted error it carries and its required bite ==")
    for tm in tms:
        p_ = R_["rows"][f"P_{tm}_{tm}"]; c_ = R_["rows"][f"C_{tm}"]
        ta = abs(p_["mean"] - 1) <= p_["sbar"]
        wa = load_task(("P_" + tm, OTHER[tm], "LC", None, 40, False))
        a_bite_val = (float(np.mean(wa["A"])) - 1) / float(np.mean(wa["sA"]))
        a_bite = abs(a_bite_val) >= 1.0
        dC = load_task(("C", tm, "LC", None, 60, True))
        fr2 = float(np.mean(dC["A"] / dC["sA"] >= 2))
        tb = abs(c_["mean"]) <= 0.5 * c_["sbar"] and fr2 <= 0.10
        c2 = load_task(("C", tm, 2, None, 60, True))
        b_bite_val = float(np.mean(c2["A"]) / np.mean(c2["sA"]))
        b_bite = abs(b_bite_val) >= 1.0          # D3: two-sided
        dl = {}
        for plant, rung in (("trend", "LC"), ("trend", 0), ("mass", 0), ("mass", 1), ("mass", 2), ("mass", "LC")):
            if rung == "LC":
                base = load_task(("NR", tm, "LC", None, 200, True))
                base = {k: v[:40] for k, v in base.items()}
            else:
                base = load_task(("NR", tm, rung, None, 40, False))
            pl = load_task(("NR", tm, rung, plant, 40, False))
            dl[(plant, rung)] = float(np.mean(pl["A"] - base["A"])) / float(np.mean(base["sA"]))
        tc = abs(dl[("trend", "LC")]) <= 0.3 and abs(dl[("trend", 0)]) >= 1.0
        td = all(abs(dl[("mass", r)]) <= 0.3 for r in (1, 2, "LC"))
        d_bite = abs(dl[("mass", 0)]) >= 1.0
        tw = dict(a=bool(ta), a_val=p_["bias_sig"], a_bite=bool(a_bite), a_bite_val=a_bite_val, b=bool(tb), b_mean=c_["bias_sig"],
                  b_frac2=fr2, b_bite=bool(b_bite), b_L2=b_bite_val, b_L2_frac2=float(np.mean(c2["A"] / c2["sA"] >= 2)),
                  b_L2_p05=float(np.mean(c2["p"] < 0.05)), b_LC_p05=float(np.mean(dC["p"] < 0.05)),
                  c=bool(tc), c_LC=dl[("trend", "LC")], c_L0=dl[("trend", 0)], d=bool(td), d_bite=bool(d_bite),
                  d_L0=dl[("mass", 0)], d_L1=dl[("mass", 1)], d_L2=dl[("mass", 2)], d_LC=dl[("mass", "LC")])
        R_["twins"][tm] = tw
        for k in ("a", "a_bite", "b", "b_bite", "c", "d", "d_bite"):
            if not tw[k]:
                ok_all = False; fails.append(f"twin {k} {tm}")
        out(f"  {tm:5s}: (a) planted boost A = 1: {pf(ta)} ({tw['a_val']:+.3f} sigma-bar); bite, fitted with {OTHER[tm]}: "
            f"{a_bite_val:+.2f} sigma-bar ({pf(a_bite)}, needs >= 1)")
        out(f"         (b) central companions only: {pf(tb)} (LC mean {tw['b_mean']:+.3f} sigma-bar, A/sigma >= 2 in {fr2:.3f}); "
            f"bite, L2 on the same skies: {b_bite_val:+.2f} sigma-bar ({pf(b_bite)}, needs |.| >= 1, D3), A/sigma >= 2 in "
            f"{tw['b_L2_frac2']:.2f}; GOF p<0.05 L2 {tw['b_L2_p05']:.2f}, LC {tw['b_LC_p05']:.2f}")
        out(f"         (c) distance trend: {pf(tc)} (paired change LC {tw['c_LC']:+.3f}; bite L0 {tw['c_L0']:+.3f} sigma-bar, needs >= 1)")
        out(f"         (d) mass +5 %: {pf(td)} (L1 {tw['d_L1']:+.3f}, L2 {tw['d_L2']:+.3f}, LC {tw['d_LC']:+.3f}); bite L0 "
            f"{tw['d_L0']:+.3f} sigma-bar ({pf(d_bite)}, needs >= 1)")
    out("")
    out("== Second path on mock skies (NR 0-39 and C 0-29; mark |mean| <= 0.1, SD <= 0.3 sigma-bar_1) ==")
    for tm in tms:
        dA, sb, s2s = [], [], []
        for fam, nsk, nfit in (("NR", 200, 40), ("C", 60, 30)):
            m1 = load_task((fam, tm, "LC", None, nsk, True))
            s2 = load_task((fam, tm, "S2", None, nfit, False))
            dA.append(m1["A"][:nfit] - s2["A"]); sb.append(m1["sA"][:nfit]); s2s.append(s2["sA"])
        dA = np.concatenate(dA); sb1 = float(np.mean(np.concatenate(sb)))
        mdiff, sdd = float(np.mean(dA)) / sb1, float(np.std(dA, ddof=1)) / sb1
        okp = abs(mdiff) <= 0.1 and sdd <= 0.3
        R_["S2"][tm] = dict(mean_sig=mdiff, sd_sig=sdd, pass_=bool(okp), s2_sbar=float(np.mean(np.concatenate(s2s))), sbar1=sb1)
        if not okp:
            ok_all = False; fails.append(f"second path {tm}")
        out(f"  {tm:5s}: mean(A1 - A2) {mdiff:+.3f} sigma-bar, SD {sdd:.3f} sigma-bar ({pf(okp)}); second path mean sigma "
            f"{R_['S2'][tm]['s2_sbar']:.4f} vs main {sb1:.4f}")
    out("")
    out("== FORECAST under the central companions (printed before any data run; U+V, LC; 60 C and 60 TC skies) ==")
    for foot, tp, bl in (("canonical", "TP6c", "BLc"), ("alt", "TP6a", "BLa")):
        if tp not in tms or bl not in tms:
            continue
        cT = load_task(("C", tp, "LC", None, 60, True)); tT = load_task(("TC_" + tp, tp, "LC", None, 60, False))
        cB = load_task(("C", bl, "LC", None, 60, True)); tB = load_task(("TC_" + bl, bl, "LC", None, 60, False))
        Af = (R.FLOOR[foot] - 1) / (R.TP6G[foot] - 1)
        fc = dict(TP6_on_TC=float(np.mean(tT["A"] / tT["sA"] >= 3)), TP6_on_C=float(np.mean((1 - cT["A"]) / cT["sA"] >= 3)),
                  BL_on_TC=float(np.mean(tB["A"] / tB["sA"] >= 3)), BL_on_C=float(np.mean((1 - cB["A"]) / cB["sA"] >= 3)),
                  floor_shape_on_C=float(np.mean((Af - cT["A"]) / cT["sA"] >= 3)), A_floor=Af,
                  sigma_gamma=float(np.mean(cT["sA"]) * (R.TP6G[foot] - 1)), TC_meanA_TP6=float(np.mean(tT["A"])),
                  TC_meanA_BL=float(np.mean(tB["A"])))
        R_["forecast"][foot] = fc
        out(f"  {foot:9s}: Newton vs TP6: TC skies A/sigma >= 3 in {fc['TP6_on_TC']:.3f}, C skies (1 - A)/sigma >= 3 in "
            f"{fc['TP6_on_C']:.3f}; Newton vs band floor: TC_BL {fc['BL_on_TC']:.3f}, C (BL) {fc['BL_on_C']:.3f}, declared shape at "
            f"the floor (A = {Af:.3f}) {fc['floor_shape_on_C']:.3f}; mean sigma_gamma {fc['sigma_gamma']:.4f}; mean A on TC skies "
            f"(truth 1): TP6 {fc['TC_meanA_TP6']:+.3f}, BL {fc['TC_meanA_BL']:+.3f}")
    R_["all_pass"] = bool(ok_all) and len(tms) == len(TM); R_["fails"] = fails
    out("")
    out(f"ALL MOCK-SKY LINES PASS: {R_['all_pass']}" + ("" if R_["all_pass"] else f"; failed: {', '.join(fails) or 'templates missing'}. "
                                                         "Frozen rule: NO data run."))
    return R_


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--stage", default="all"); ap.add_argument("--only", default=""); ap.add_argument("--tms", default=",".join(TM))
    a = ap.parse_args()
    tms = a.tms.split(",")
    signal.signal(signal.SIGTERM, _term)
    os.makedirs(CAL, exist_ok=True)
    t0 = time.time()
    out("DR4PG3 calibration on mock skies (no data vtilde). " + R.HDR)
    smp, cfg, edges = R.setup()
    G["cfg"] = cfg
    G["base"] = Q.Row(cfg)
    G["rows"] = {tm: R.Row3(cfg, tm, base=G["base"]) for tm in TM if os.path.exists(R.tab(tm, "DBCZ"))}
    G["tb"] = {}
    dU = cfg["U"]["conf"]["d"][cfg["U"]["idx"]].mean(); dV = cfg["V"]["conf"]["d"][cfg["V"]["idx"]].mean()
    G["kd"] = 0.074 / (dV - dU)
    out(f"U+V row {G['base'].n:,d} pairs; twin (c) k_d = {G['kd']:.4e} per pc; templates {tms}")
    G["sky"] = {}
    fams = ["NR", "C", "HI", "LO"] + [p + t for t in tms for p in ("P_", "TC_", "K8m_", "K8f_")]
    for t in R.TAGS:
        for fam in fams:
            G["sky"][(t, fam)] = R.load_family(t, fam)
    if a.stage in ("fits", "all"):
        jobs = [c for t in tasks(tms) for c in chunks(t) if tname(t).startswith(a.only)]
        out(f"{len(jobs)} fit chunks; {a.nproc} processes")
        tsum = 0.0
        with mp.get_context("fork").Pool(a.nproc) as Pp:
            for i, (arg, dt) in enumerate(Pp.imap_unordered(run_chunk, jobs, chunksize=1)):
                tsum += dt
                if dt > 0:
                    print(f"  {i + 1}/{len(jobs)} {tname(arg[0])} {arg[1]}-{arg[2]}: {dt:.0f} s (wall {time.time() - t0:.0f} s)",
                          flush=True)
        out(f"fits done: cpu {tsum:.0f} s, wall {time.time() - t0:.0f} s")
    if a.stage in ("report", "all"):
        R_ = report(tms)
        R_["kd"] = G["kd"]; R_["n"] = G["base"].n
        json.dump(R_, open(os.path.join(R.HERE, "pg3_cal.json"), "w"), indent=1, default=R.jdump)
        out(f"wall {time.time() - t0:.0f} s. " + R.HDR)
        open(os.path.join(R.HERE, "pg3_cal.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
