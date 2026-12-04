#!/usr/bin/env python3
"""DR4PG1 calibration on mock skies (criteria sections 4-9), all before the data run.  No data vtilde enters anything.
Fits on the mock skies (checkpointed per block under work/cal/), the Cramer-Rao bound per rung, K1-K4, twins (a)-(d), the
second path's scatter on Newton skies and the forecast.  Writes pg1_cal.out / pg1_cal.json.
  nice -n 10 python3 -I -B pg1_cal.py [--nproc 2] [--stage fits|report|all]
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg1_lib as P  # noqa: E402
import pg1_second as S2  # noqa: E402
sys.path.pop(0)

CAL = os.path.join(P.WORK, "cal")
ROWS = {}
CFG = {}
SKY = {}
KD = {}
BN = {}
lines = []
TM = list(P.TEMPL)
PLANTED = {"TP6c": "TP6c", "TP6a": "TP6a", "BLc": "BLc", "BLa": "BLa"}


def out(s=""):
    print(s, flush=True); lines.append(s)


# ------------------------------------------------------------------ task list
def tasks():
    T = []
    for rk in ("U", "V", "UV"):
        for tm in TM:
            T.append(("N", rk, tm, 2, None, 400, True))
            T.append(("N", rk, tm, 1, None, 200, False))
            T.append(("N", rk, tm, 0, None, 200, False))
            T.append((PLANTED[tm], rk, tm, 2, None, P.NSKY[PLANTED[tm]], True))
    for tm in TM:
        for rung in (0, 1, 2):
            T.append(("N", "UV", tm, rung, "trend", 100, False))
            T.append(("N", "UV", tm, rung, "mass", 100, False))
        T.append(("C", "UV", tm, 2, None, 60, True))
        T.append(("C", "UV", tm, 3, None, 60, True))
        T.append(("N", "UV", tm, 3, None, 40, True))
        T.append(("N", "UV", tm, 3, "mass", 40, False))
        T.append(("N", "UV", tm, "S2", None, 50, False))
    return T


def tname(t):
    fam, rk, tm, rung, plant, nsk, g = t
    return f"{fam}_{rk}_{tm}_L{rung}_{plant or 'none'}_{nsk}"


def sky_x(fam, rk, k, plant):
    row = ROWS[rk]
    vt = {}
    for t in row.tags:
        v = SKY[(t, fam)][k].astype(np.float64)
        if plant == "trend":
            v = v * (1.0 + KD["k"] * CFG[t]["conf"]["d"])
        elif plant == "mass":
            v = v * 1.05 ** -0.5
        vt[t] = v
    return row.x_of(vt, CFG)


def run_chunk(arg):
    t, k0, k1 = arg
    fam, rk, tm, rung, plant, nsk, g = t
    path = os.path.join(CAL, f"{tname(t)}_{k0:03d}.npz")
    if os.path.exists(path):
        return arg, 0.0
    t0 = time.time()
    row = ROWS[rk]
    res = dict(A=[], sA=[], conv=[], p=[], chi2=[], vc=[], vc_edge=[], F=[])
    for k in range(k0, k1):
        x = sky_x(fam, rk, k, plant)
        if rung == "S2":
            r = S2.second_fit(row, x, tm, BN[rk])
            res["A"].append(r["A"]); res["sA"].append(r["sA"]); res["conv"].append(r["conv"])
            continue
        r = P.fit_l3(row, x, tm) if rung == 3 else P.fit(row, x, tm, rung)
        res["A"].append(r["A"]); res["sA"].append(r["sA"]); res["conv"].append(r["conv"])
        if g:
            gg = P.gof(row, x, r)
            res["p"].append(gg["p"]); res["chi2"].append(gg["chi2"])
        if rung == 3:
            res["vc"].append(r["vc"]); res["vc_edge"].append(r["vc_edge"]); res["F"].append(r["F"])
    tmp = path + ".tmp.npz"
    np.savez(tmp, **{k: np.array(v) for k, v in res.items()})
    os.replace(tmp, path)
    return arg, time.time() - t0


def load_task(t):
    fam, rk, tm, rung, plant, nsk, g = t
    step = 10 if rung in (3, "S2") else 25
    parts = [np.load(os.path.join(CAL, f"{tname(t)}_{k0:03d}.npz")) for k0 in range(0, nsk, step)]
    return {k: np.concatenate([p_[k] for p_ in parts]) for k in parts[0].files}


def chunks(t):
    nsk, rung = t[5], t[3]
    step = 10 if rung in (3, "S2") else 25
    return [(t, k0, min(nsk, k0 + step)) for k0 in range(0, nsk, step)]


# ------------------------------------------------------------------ report
def mean_sd(a):
    a = np.asarray(a, float)
    return float(np.mean(a)), float(np.std(a, ddof=1)), float(np.std(a, ddof=1) / math.sqrt(len(a)))


def report():
    R = {"bounds": {}, "rows": {}, "K": {}, "twins": {}, "forecast": {}, "S2": {}}
    out("")
    out("== The information limit (Cramer-Rao bound on A; sigma_gamma = sigma_A (g_inf,TP6 - 1) for TP6) ==")
    for rk in ("U", "V", "UV"):
        row = ROWS[rk]
        for tm in TM:
            bd = {}
            for rung in (0, 1, 2):
                bd[f"L{rung}"] = P.bound012(row, tm, rung)
                bd[f"L{rung}_half"] = P.bound012(row, tm, rung, half=True)
            bd["L3"] = P.bound3(row, tm)
            R["bounds"][f"{rk}_{tm}"] = bd
            out(f"  {rk:2s} {tm:5s}: " + "; ".join(f"{k} {v:.4f}" for k, v in bd.items()))
    out("")
    out("== Achieved scatter of A-hat on Newton skies against the bound (per row, template, rung) ==")
    for rk in ("U", "V", "UV"):
        for tm in TM:
            for rung in (0, 1, 2) + ((3,) if rk == "UV" else ()):
                nsk = {0: 200, 1: 200, 2: 400, 3: 40}[rung]
                d = load_task(("N", rk, tm, rung, None, nsk, rung in (2, 3)))
                m, sd, se = mean_sd(d["A"])
                sbar = float(np.mean(d["sA"]))
                cov = float(np.mean(np.abs(d["A"]) <= d["sA"]))
                bd = R["bounds"][f"{rk}_{tm}"].get(f"L{rung}", float("nan"))
                rr = dict(n=int(len(d["A"])), mean=m, sd=sd, sbar=sbar, cover=cov, bound=bd, ratio=sd / bd,
                          nconv=int(np.sum(d["conv"])))
                if "p" in d and len(d["p"]):
                    rr["frac_p05"] = float(np.mean(d["p"] < 0.05)); rr["frac_p01"] = float(np.mean(d["p"] < 0.01))
                if rung == 3:
                    rr["vc_med"] = float(np.median(d["vc"])); rr["vc_edge"] = int(np.sum(d["vc_edge"]))
                R["rows"][f"N_{rk}_{tm}_L{rung}"] = rr
                out(f"  {rk:2s} {tm:5s} L{rung}: n {rr['n']}, mean A {m:+.4f} (SE {se:.4f}), SD {sd:.4f}, mean sigma {sbar:.4f}, "
                    f"bound {bd:.4f}, SD/bound {sd / bd:.3f}, cover {cov:.3f}"
                    + (f", p<0.05 {rr['frac_p05']:.3f}" if "frac_p05" in rr else "")
                    + (f", v_c median {rr['vc_med']:.2f} (edge {rr['vc_edge']})" if rung == 3 else ""))
    out("")
    out("== Planted skies (template inside the mock, amplitude 1), L2 ==")
    for rk in ("U", "V", "UV"):
        for tm in TM:
            fam = PLANTED[tm]
            d = load_task((fam, rk, tm, 2, None, P.NSKY[fam], True))
            m, sd, se = mean_sd(d["A"])
            sbar = float(np.mean(d["sA"]))
            cov = float(np.mean(np.abs(d["A"] - 1) <= d["sA"]))
            R["rows"][f"P_{rk}_{tm}_L2"] = dict(n=int(len(d["A"])), mean=m, sd=sd, sbar=sbar, cover=cov,
                                                frac_p05=float(np.mean(d["p"] < 0.05)))
            out(f"  {rk:2s} {tm:5s}: n {len(d['A'])}, mean A {m:+.4f} (SE {se:.4f}), (mean - 1)/sigma-bar {(m - 1) / sbar:+.3f}, "
                f"SD {sd:.4f}, mean sigma {sbar:.4f}, cover {cov:.3f}, p<0.05 {np.mean(d['p'] < 0.05):.3f}")
    out("")
    out("== K1-K4 on the headline row (U+V, L2); U and V rows as information ==")
    for rk in ("UV", "U", "V"):
        for tm in TM:
            n_ = R["rows"][f"N_{rk}_{tm}_L2"]; p_ = R["rows"][f"P_{rk}_{tm}_L2"]
            k1 = abs(n_["mean"]) <= 0.2 * n_["sbar"] and abs(p_["mean"] - 1) <= 0.2 * p_["sbar"]
            k2 = 0.63 <= n_["cover"] <= 0.73 and 0.63 <= p_["cover"] <= 0.73
            k3 = abs(n_["ratio"] - 1) <= 0.25
            k4 = n_["frac_p05"] <= 0.10
            R["K"][f"{rk}_{tm}"] = dict(K1=bool(k1), K2=bool(k2), K3=bool(k3), K4=bool(k4),
                                        K1_N=n_["mean"] / n_["sbar"], K1_P=(p_["mean"] - 1) / p_["sbar"],
                                        K2_N=n_["cover"], K2_P=p_["cover"], K3_ratio=n_["ratio"], K4_frac=n_["frac_p05"])
            out(f"  {rk:2s} {tm:5s}: K1 {'PASS' if k1 else 'FAIL'} (Newton {n_['mean'] / n_['sbar']:+.3f}, planted "
                f"{(p_['mean'] - 1) / p_['sbar']:+.3f} sigma-bar); K2 {'PASS' if k2 else 'FAIL'} ({n_['cover']:.3f} / "
                f"{p_['cover']:.3f}); K3 {'PASS' if k3 else 'FAIL'} (SD/bound {n_['ratio']:.3f}); K4 {'PASS' if k4 else 'FAIL'} "
                f"(p<0.05 in {n_['frac_p05']:.3f})")
    out("")
    out("== Twins (U+V) ==")
    for tm in TM:
        tw = {}
        p_ = R["rows"][f"P_UV_{tm}_L2"]
        tw["a"] = dict(pass_=bool(abs(p_["mean"] - 1) <= p_["sbar"]), val=(p_["mean"] - 1) / p_["sbar"])
        c3 = load_task(("C", "UV", tm, 3, None, 60, True)); c2 = load_task(("C", "UV", tm, 2, None, 60, True))
        sb3 = float(np.mean(c3["sA"]))
        fr2 = float(np.mean(c3["A"] / c3["sA"] >= 2))
        tw["b"] = dict(pass_=bool(abs(np.mean(c3["A"])) <= 0.5 * sb3 and fr2 <= 0.10), L3_mean=float(np.mean(c3["A"])),
                       L3_sbar=sb3, L3_frac2=fr2, L2_mean=float(np.mean(c2["A"])), L2_sbar=float(np.mean(c2["sA"])),
                       L2_frac2=float(np.mean(c2["A"] / c2["sA"] >= 2)), L3_vc_med=float(np.median(c3["vc"])),
                       L3_F_med=np.median(c3["F"], 0).tolist(), L3_p05=float(np.mean(c3["p"] < 0.05)),
                       L2_p05=float(np.mean(c2["p"] < 0.05)))
        dl = {}
        for plant in ("trend", "mass"):
            for rung in (0, 1, 2):
                base = load_task(("N", "UV", tm, rung, None, 400 if rung == 2 else 200, rung == 2))
                pl = load_task(("N", "UV", tm, rung, plant, 100, False))
                dA = pl["A"] - base["A"][:100]
                dl[(plant, rung)] = (float(np.mean(dA)), float(np.mean(base["sA"][:100])), float(np.std(dA, ddof=1)))
            base3 = load_task(("N", "UV", tm, 3, None, 40, True))
            pl3 = load_task(("N", "UV", tm, 3, "mass", 40, False))
            dA3 = pl3["A"] - base3["A"]
            dl[("mass", 3)] = (float(np.mean(dA3)), float(np.mean(base3["sA"])), float(np.std(dA3, ddof=1)))
        c_ok = abs(dl[("trend", 2)][0]) <= 0.3 * dl[("trend", 2)][1] and abs(dl[("trend", 0)][0]) >= dl[("trend", 0)][1]
        d_ok = all(abs(dl[("mass", r)][0]) <= 0.3 * dl[("mass", r)][1] for r in (1, 2, 3))
        tw["c"] = dict(pass_=bool(c_ok), **{f"L{r}": dl[("trend", r)][0] / dl[("trend", r)][1] for r in (0, 1, 2)})
        tw["d"] = dict(pass_=bool(d_ok), **{f"L{r}": dl[("mass", r)][0] / dl[("mass", r)][1] for r in (0, 1, 2, 3)})
        R["twins"][tm] = tw
        out(f"  {tm}: (a) {'PASS' if tw['a']['pass_'] else 'FAIL'} (planted mean - 1 = {tw['a']['val']:+.3f} sigma-bar)")
        out(f"        (b) {'PASS' if tw['b']['pass_'] else 'FAIL'}: L3 mean A {tw['b']['L3_mean']:+.3f} (sigma-bar {sb3:.3f}; "
            f"{tw['b']['L3_mean'] / sb3:+.2f}), A/sigma >= 2 in {fr2:.3f}; v_c median {tw['b']['L3_vc_med']:.2f}, f median "
            f"{np.round(tw['b']['L3_F_med'], 3).tolist()}; L2 on the same skies: mean A {tw['b']['L2_mean']:+.3f} "
            f"(sigma-bar {tw['b']['L2_sbar']:.3f}; {tw['b']['L2_mean'] / tw['b']['L2_sbar']:+.2f}), A/sigma >= 2 in "
            f"{tw['b']['L2_frac2']:.3f}; GOF p<0.05: L2 {tw['b']['L2_p05']:.2f}, L3 {tw['b']['L3_p05']:.2f}")
        out(f"        (c) {'PASS' if c_ok else 'FAIL'}: mean paired change of A in sigma-bar: L0 {tw['c']['L0']:+.3f}, "
            f"L1 {tw['c']['L1']:+.3f}, L2 {tw['c']['L2']:+.3f} (k_d = {KD['k']:.3e} per pc)")
        out(f"        (d) {'PASS' if d_ok else 'FAIL'}: mean paired change of A in sigma-bar: L0 {tw['d']['L0']:+.3f}, "
            f"L1 {tw['d']['L1']:+.3f}, L2 {tw['d']['L2']:+.3f}, L3 {tw['d']['L3']:+.3f}")
    out("")
    out("== Second path on 50 Newton skies (U+V, L2; information) ==")
    for tm in TM:
        s2 = load_task(("N", "UV", tm, "S2", None, 50, False))
        m1 = load_task(("N", "UV", tm, 2, None, 400, True))
        dA = s2["A"] - m1["A"][:50]
        sb = float(np.mean(m1["sA"][:50]))
        R["S2"][tm] = dict(sd_diff=float(np.std(dA, ddof=1)), sd_diff_sig=float(np.std(dA, ddof=1) / sb),
                           mean_diff=float(np.mean(dA)), frac_within=float(np.mean(np.abs(dA) <= 0.3 * m1["sA"][:50])),
                           s2_sbar=float(np.mean(s2["sA"])), s2_sd=float(np.std(s2["A"], ddof=1)))
        out(f"  {tm}: SD(A1 - A2) {np.std(dA, ddof=1):.4f} = {np.std(dA, ddof=1) / sb:.3f} sigma_1; mean {np.mean(dA):+.4f}; "
            f"|A1 - A2| <= 0.3 sigma_1 in {R['S2'][tm]['frac_within']:.2f} of skies; second path SD {R['S2'][tm]['s2_sd']:.4f}, "
            f"mean sigma {R['S2'][tm]['s2_sbar']:.4f}")
    out("")
    out("== FORECAST (printed before the data run): chance of a 3-sigma separation, L2 ==")
    for rk in ("U", "V", "UV"):
        for foot, tp, bl in (("canonical", "TP6c", "BLc"), ("alt", "TP6a", "BLa")):
            nT = load_task(("N", rk, tp, 2, None, 400, True)); pT = load_task((tp, rk, tp, 2, None, 400, True))
            nB = load_task(("N", rk, bl, 2, None, 400, True)); pB = load_task((bl, rk, bl, 2, None, 200, True))
            Af = (P.FLOOR[foot] - 1) / (P.TP6G[foot] - 1)
            fc = dict(TP6_on_TP6=float(np.mean(pT["A"] / pT["sA"] >= 3)), TP6_on_N=float(np.mean((1 - nT["A"]) / nT["sA"] >= 3)),
                      BL_on_BL=float(np.mean(pB["A"] / pB["sA"] >= 3)), BL_on_N=float(np.mean((1 - nB["A"]) / nB["sA"] >= 3)),
                      floor_shape_on_N=float(np.mean((nT["A"] + Af) / nT["sA"] >= 3)), A_floor=Af,
                      sigma_gamma=float(np.mean(nT["sA"]) * (P.TP6G[foot] - 1)))
            R["forecast"][f"{rk}_{foot}"] = fc
            out(f"  {rk:2s} {foot:9s}: Newton vs TP6: TP6 skies read A/sigma >= 3 in {fc['TP6_on_TP6']:.3f}, Newton skies read "
                f"(1 - A)/sigma >= 3 in {fc['TP6_on_N']:.3f}; Newton vs band floor: BL skies {fc['BL_on_BL']:.3f}, Newton skies "
                f"(BL) {fc['BL_on_N']:.3f}, declared shape at the floor (A = {Af:.3f}) {fc['floor_shape_on_N']:.3f}; "
                f"mean sigma_gamma {fc['sigma_gamma']:.4f}")
    out("  DR5 (quoted, INVENTORY.md): DR5F1 gives no 3-sigma Newton-versus-TP6 or band-floor forecast for gamma-hat; its best "
        "design detects TP6 under companions in at most 22 / 31 of 100 skies (canonical / alt) at tau 0.018; the DR5 "
        "pre-registration's SUPPORTED word needs sigma <= about 0.024.")
    return R


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=2)
    ap.add_argument("--stage", default="all")
    a = ap.parse_args()
    os.makedirs(CAL, exist_ok=True)
    t0 = time.time()
    out("DR4PG1 calibration on mock skies (no data vtilde). " + P.HDR)
    smp, cfg, edges = P.setup()
    CFG.update(cfg)
    ROWS["U"] = P.Row(("U",), cfg, l3=True); ROWS["V"] = P.Row(("V",), cfg, l3=True); ROWS["UV"] = P.Row(("U", "V"), cfg, l3=True)
    for rk in ROWS:
        BN[rk] = S2.Binned(ROWS[rk], P.X0, P.DX, P.NG)
    dU = cfg["U"]["conf"]["d"][cfg["U"]["idx"]].mean(); dV = cfg["V"]["conf"]["d"][cfg["V"]["idx"]].mean()
    KD["k"] = 0.074 / (dV - dU)
    out(f"rows: U {ROWS['U'].n:,d}, V {ROWS['V'].n:,d}, U+V {ROWS['UV'].n:,d} pairs; twin (c) k_d = 0.074 / ({dV:.1f} - {dU:.1f} pc) "
        f"= {KD['k']:.4e} per pc")
    for t in P.TAGS:
        for fam in ("N", "TP6c", "TP6a", "BLc", "BLa", "C"):
            SKY[(t, fam)] = P.load_skies(t, fam)
    if a.stage in ("fits", "all"):
        jobs = [c for t in tasks() for c in chunks(t)]
        out(f"{len(jobs)} fit chunks; {a.nproc} processes")
        tsum = 0.0
        with mp.get_context("fork").Pool(a.nproc) as Pp:
            for i, (arg, dt) in enumerate(Pp.imap_unordered(run_chunk, jobs, chunksize=1)):
                tsum += dt
                if dt > 0:
                    print(f"  {i + 1}/{len(jobs)} {tname(arg[0])} {arg[1]}-{arg[2]}: {dt:.0f} s (wall {time.time() - t0:.0f} s)",
                          flush=True)
        out(f"fits done: cpu {tsum:.0f} s")
    if a.stage in ("report", "all"):
        R = report()
        R["kd"] = KD["k"]
        R["n"] = {rk: ROWS[rk].n for rk in ROWS}
        json.dump(R, open(os.path.join(P.HERE, "pg1_cal.json"), "w"), indent=1, default=P.jdump)
        out(f"wall {time.time() - t0:.0f} s. " + P.HDR)
        open(os.path.join(P.HERE, "pg1_cal.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
