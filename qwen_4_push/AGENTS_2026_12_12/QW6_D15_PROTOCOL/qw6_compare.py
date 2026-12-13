#!/usr/bin/env python3
"""QW6 compare: joins the blind outputs to the frozen truth map (seed -> truth), applies the additive
calibration, prints every table and the pass rule.  Run ONCE after the blind file exists.
Run: python3 -B qw6_compare.py [--tag _tag]
"""
import sys
sys.dont_write_bytecode = True
import os, json, argparse, hashlib
import numpy as np
import qw6_common as C

OUT = []


def P(s=""):
    OUT.append(s); print(s, flush=True)


def load(path):
    return json.load(open(path))


def cell_of(seed):
    ncat, ti, fi, k = int(seed[-5]), int(seed[-4]), int(seed[-3]), int(seed[-2])
    # seeds are [2026,1212,ncat,ti,fi,k] or [2026,1212,ncat,0,0,9100+k]
    return ti, fi, k


def stats(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return dict(n=int(len(v)), mean=float(v.mean()) if len(v) else float("nan"),
                sd=float(v.std(ddof=1)) if len(v) > 1 else float("nan"),
                med=float(np.median(v)) if len(v) else float("nan"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    here = C.HERE
    B = load(os.path.join(here, f"blind_outputs{a.tag}.json"))
    Kc = load(os.path.join(here, f"blind_calibration{a.tag}.json"))
    P("QW6_D15_PROTOCOL compare — every number a MOCK; truth joined here for the first time. kappa = 1/2 FITTED.")
    P(f"blind outputs: {B['n_record']} records, sha256 {hashlib.sha256(open(os.path.join(here, f'blind_outputs{a.tag}.json'),'rb').read()).hexdigest()[:16]}")
    P(f"frozen hashes at run: pipeline {B['frozen_hashes'][C.PIPELINE][:16]}, model npz {B['frozen_hashes'][C.MODEL_NPZ][:16]}, "
      f"stored csv {B['frozen_hashes'][C.STORED_CSV][:16]}")
    cal = {}
    for foot in C.FOOTINGS:
        v = [r["gamma"] for r in Kc["records"] if r["foot"] == foot]
        s = stats(v)
        cal[foot] = dict(mean=float(s["mean"]), sd=float(s["sd"]), sigma_cal=float(s["sd"] / np.sqrt(s["n"])), n=s["n"])
    P("")
    P("## 0. Calibration ensemble (T_N, f=0, independent seeds 9100+)")
    for foot in C.FOOTINGS:
        c = cal[foot]
        P(f"  {foot:9s}: n {c['n']}, mean {c['mean']:.4f}, sd {c['sd']:.4f}, sigma_cal {c['sigma_cal']:.4f}; "
          f"c_foot = mean-1 = {c['mean']-1:+.4f}")
    # primary table
    cells = {}
    for r in B["records"]:
        ncat, ti, fi, k = int(r["seed"][2]), int(r["seed"][3]), int(r["seed"][4]), int(r["seed"][5])
        if ncat != 7416 or k >= 9000:
            continue
        key = (r["foot"], ti, fi)
        cells.setdefault(key, []).append(r)
    rows = []
    P("")
    P("## 1. Primary ensemble, N = 7,416: E1 (frozen joint estimator) and E0 (frozen DR4 estimator)")
    P("   foot      truth  f_trip   n | E1 mean   sd    bias    sig_fit  sig_sys  sig_b | E0 mean   sd    bias")
    for foot in C.FOOTINGS:
        for ti, truth in enumerate(C.TRUTHS):
            for fi, ft in enumerate(C.FTS):
                rs = cells.get((foot, ti, fi), [])
                if not rs:
                    continue
                gam = np.array([r["gamma"] for r in rs])
                gamc = gam - (cal[foot]["mean"] - 1.0)
                sg = np.array([r["sigma"] for r in rs])
                e0 = np.array([r["e0_gamma"] for r in rs])
                s = stats(gamc); s0 = stats(e0)
                gtrue = 1.0 if truth == "T_N" else C.GAMMA_INF[foot]
                bias = s["mean"] - gtrue
                sf = float(np.nanmean(sg))
                excess = max(0.0, s["sd"] ** 2 - sf ** 2)
                ssys = float(np.sqrt(cal[foot]["sigma_cal"] ** 2 + excess))
                sb = float(np.sqrt(sf ** 2 + ssys ** 2))
                row = dict(foot=foot, truth=truth, f=ft, n=s["n"], mean=s["mean"], sd=s["sd"], bias=bias,
                           sigma_fit=sf, sigma_cal=cal[foot]["sigma_cal"], sigma_sys=ssys, sigma_b=sb,
                           e0_mean=s0["mean"], e0_sd=s0["sd"], e0_bias=s0["mean"] - gtrue,
                           fhat=stats([r["f"] for r in rs]), edge_f=float(np.mean([r["edge_f"] for r in rs])),
                           edge_g=float(np.mean([r["edge_g"] for r in rs])),
                           nbin=stats([r["nbin"] for r in rs]), n_veto=stats([r["n_veto"] for r in rs]),
                           veto_tri=stats([r["veto_tri"] for r in rs]),
                           A_mean=[float(np.nanmean([np.nan if r["A_bins"][b] is None else r["A_bins"][b] for r in rs])) for b in range(len(C.EDGES) - 1)],
                           L_mean=[float(np.nanmean([np.nan if r["L_bins"][b] is None else r["L_bins"][b] for r in rs])) for b in range(len(C.EDGES) - 1)])
                rows.append(row)
                P(f"  {foot:9s} {truth:5s} {ft:5.2f} {s['n']:3d} | {s['mean']:.4f} {s['sd']:.4f} {bias:+.4f} "
                  f"{sf:.4f} {ssys:.4f} {sb:.4f} | {s0['mean']:.4f} {s0['sd']:.4f} {s0['mean']-gtrue:+.4f}")
    # secondary ensemble (N = 30,000), information row for a larger DR5
    sec_rows = []
    spath = os.path.join(here, "blind_secondary.json")
    if os.path.exists(spath):
        S = load(spath)
        P("")
        P("## 1b. Secondary ensemble, N = 30,000 (information row for a larger DR5; never the pass rule)")
        P("   foot      truth  f_trip   n | E1 mean   sd     bias    sig_fit  sig_b | E0 mean   bias")
        for foot in C.FOOTINGS:
            for ti, truth in enumerate(C.TRUTHS):
                for fi, ft in enumerate([C.FTS[0], C.FTS[1]]):
                    rs = [r for r in S["records"] if r["foot"] == foot and r["seed"][3] == ti and r["seed"][4] == fi]
                    if not rs:
                        continue
                    gamc = np.array([r["gamma"] for r in rs]) - (cal[foot]["mean"] - 1.0)
                    sg = np.array([r["sigma"] for r in rs]); e0 = np.array([r["e0_gamma"] for r in rs])
                    st_ = stats(gamc); gtrue = 1.0 if truth == "T_N" else C.GAMMA_INF[foot]
                    sf = float(np.nanmean(sg)); ssys = float(np.sqrt(cal[foot]["sigma_cal"] ** 2 + max(0.0, st_["sd"] ** 2 - sf ** 2)))
                    sb = float(np.sqrt(sf ** 2 + ssys ** 2))
                    sec_rows.append(dict(foot=foot, truth=truth, f=ft, n=st_["n"], mean=st_["mean"], sd=st_["sd"],
                                         bias=st_["mean"] - gtrue, sigma_fit=sf, sigma_b=sb, e0_mean=float(np.mean(e0))))
                    P(f"  {foot:9s} {truth:5s} {ft:5.2f} {st_['n']:3d} | {st_['mean']:.4f} {st_['sd']:.4f} "
                      f"{st_['mean']-gtrue:+.4f} {sf:.4f} {sb:.4f} | {np.mean(e0):.4f} {np.mean(e0)-gtrue:+.4f}")
    # pass rule
    P("")
    P("## 2. Pass rule (frozen section 5), per footing, f_triple = 0.05")
    verdict = {}
    passall = True
    for foot in C.FOOTINGS:
        def get(truth):
            return [r for r in rows if r["foot"] == foot and r["truth"] == truth and abs(r["f"] - 0.05) < 1e-9][0]
        rn, rm = get("T_N"), get("T_M")
        p1 = abs(rn["bias"]) <= 0.005
        p2 = rn["sigma_b"] <= 0.020
        p3 = abs(rm["bias"]) <= 0.005
        p4 = (rm["mean"] - 1.0) / rm["sigma_b"] >= 3.0
        p5 = (rn["edge_f"] <= 0.10 and rn["edge_g"] <= 0.10) and (rm["edge_f"] <= 0.10 and rm["edge_g"] <= 0.10)
        verdict[foot] = dict(P1_bias_newton=bool(p1), P2_sigma_b_newton=bool(p2), P3_bias_mond=bool(p3),
                             P4_mond_separation=bool(p4), P5_guard=bool(p5),
                             P1_value=rn["bias"], P2_value=rn["sigma_b"], P3_value=rm["bias"],
                             P4_value=(rm["mean"] - 1.0) / rm["sigma_b"],
                             P5_edge_f_n=rn["edge_f"], P5_edge_g=rn["edge_g"])
        passall &= (p1 and p2 and p3 and p4 and p5)
        P(f"  {foot:9s}: P1 |bias_N| {abs(rn['bias']):.4f} <= 0.005 {'PASS' if p1 else 'FAIL'}; "
          f"P2 sigma_b {rn['sigma_b']:.4f} <= 0.020 {'PASS' if p2 else 'FAIL'}; "
          f"P3 |bias_M| {abs(rm['bias']):.4f} {'PASS' if p3 else 'FAIL'}; "
          f"P4 (mean_M-1)/sigma_b {verdict[foot]['P4_value']:.2f} >= 3 {'PASS' if p4 else 'FAIL'}; "
          f"P5 guards {'PASS' if p5 else 'FAIL'}")
    # optional information row: level-only fallback (variant no_aniso), never the pass rule
    fbpath = os.path.join(here, f"blind_fallback{a.tag}.json")
    fbres = None
    if os.path.exists(fbpath):
        F = load(fbpath)
        Fcal = load(os.path.join(here, f"blind_calibration_noaniso{a.tag}.json"))
        fcal = {}
        for foot in C.FOOTINGS:
            v = [r["gamma"] for r in Fcal["records"] if r["foot"] == foot]
            fcal[foot] = float(np.mean(v) - 1.0)
        frows = []
        P("")
        P("## 2b. Information only: level-only fallback (no anisotropy term), same veto, own calibration")
        P("   foot      truth  f_trip   n | mean     sd     bias    sig_fit  sig_b")
        for foot in C.FOOTINGS:
            for ti, truth in enumerate(C.TRUTHS):
                for fi, ft in enumerate(C.FTS):
                    rs = [r for r in F["records"] if r["foot"] == foot and r["seed"][3] == ti and r["seed"][4] == fi]
                    if not rs:
                        continue
                    gamc = np.array([r["gamma"] for r in rs]) - fcal[foot]
                    sg = np.array([r["sigma"] for r in rs])
                    s = stats(gamc)
                    gtrue = 1.0 if truth == "T_N" else C.GAMMA_INF[foot]
                    sf = float(np.nanmean(sg))
                    ssys = float(np.sqrt(max(0.0, s["sd"] ** 2 - sf ** 2)))
                    frows.append(dict(foot=foot, truth=truth, f=ft, mean=s["mean"], sd=s["sd"],
                                      bias=s["mean"] - gtrue, sigma_fit=sf,
                                      sigma_b=float(np.sqrt(sf ** 2 + ssys ** 2))))
                    P(f"  {foot:9s} {truth:5s} {ft:5.2f} {s['n']:3d} | {s['mean']:.4f} {s['sd']:.4f} "
                      f"{s['mean']-gtrue:+.4f} {sf:.4f} {np.sqrt(sf**2+ssys**2):.4f}")
        fbres = frows
    word = "PROTOCOL FROZEN" if passall else "NOT REACHABLE"
    P("")
    P(f"## 3. Word: {word}")
    # achievable floor and required N
    P("")
    P("## 4. Achievable floor and required N (E1, f=0.05, Newton)")
    floor = {}
    for foot in C.FOOTINGS:
        rn = [r for r in rows if r["foot"] == foot and r["truth"] == "T_N" and abs(r["f"] - 0.05) < 1e-9][0]
        sf, ssys = rn["sigma_fit"], rn["sigma_sys"]
        sbrec = float(np.sqrt(sf ** 2 + max(0.020, ssys) ** 2))   # record convention: (a) = 0.020 floor
        need = None if ssys >= 0.020 else 7416 * (sf / np.sqrt(0.020 ** 2 - ssys ** 2)) ** 2
        floor[foot] = dict(sigma_fit=sf, sigma_sys=ssys, sigma_b=rn["sigma_b"], sigma_b_record=sbrec,
                           n_required=need)
        P(f"  {foot:9s}: sigma_fit {sf:.4f} (+-), sigma_sys {ssys:.4f} -> sigma_b {rn['sigma_b']:.4f}; "
          f"with the record's (a)=0.020 floor sigma_b >= {sbrec:.4f}; "
          f"N needed for the statistical part alone " + (f"{need:,.0f}" if need else "none (sigma_sys >= 0.020)"))
    # anisotropy table + C6
    P("")
    P("## 5. Anisotropy A_b per bin (mean over mocks), T_N vs T_M, f=0")
    for foot in C.FOOTINGS:
        rn = [r for r in rows if r["foot"] == foot and r["truth"] == "T_N" and r["f"] == 0.0][0]
        rm = [r for r in rows if r["foot"] == foot and r["truth"] == "T_M" and r["f"] == 0.0][0]
        d = np.array(rm["A_mean"]) - np.array(rn["A_mean"])
        P(f"  {foot:9s}: T_N {np.round(rn['A_mean'],4).tolist()}")
        P(f"  {foot:9s}: T_M {np.round(rm['A_mean'],4).tolist()}")
        P(f"  {foot:9s}: T_M - T_N {np.round(d,4).tolist()}  max|d| {np.nanmax(np.abs(d)):.4f}  "
          f"C6 {'PASS' if np.nanmax(np.abs(d)) <= 0.003 else 'FAIL'}")
    # fhat table
    P("")
    P("## 6. f-hat (E1), mean +- sd per cell (the pre-veto model fraction)")
    for r in rows:
        P(f"  {r['foot']:9s} {r['truth']:5s} f {r['f']:4.2f}: fhat {r['fhat']['mean']:.3f} +- {r['fhat']['sd']:.3f}; "
          f"edge_f {r['edge_f']:.2f}, edge_g {r['edge_g']:.2f}; nbin {r['nbin']['mean']:.1f}, "
          f"veto pairs {r['n_veto']['mean']:.0f}, of triples {r['veto_tri']['mean']:.3f}")
    # records table
    P("")
    P("## 7. E0 (frozen DR4) full table for the record")
    for r in rows:
        P(f"  {r['foot']:9s} {r['truth']:5s} f {r['f']:4.2f}: E0 mean {r['e0_mean']:.4f} sd {r['e0_sd']:.4f} "
          f"bias {r['e0_bias']:+.4f}")
    res = dict(word=word, pass_rule=verdict, pass_all=bool(passall), calibration=cal, primary=rows,
               floor=floor, fallback=fbres, secondary=sec_rows, mock=True, hashes=B["frozen_hashes"])
    json.dump(res, open(os.path.join(here, f"QW6_D15_PROTOCOL_results{a.tag}.json"), "w"), indent=1, default=float)
    P("")
    P(f"wrote QW6_D15_PROTOCOL_results{a.tag}.json")
    P("")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(here, f"QW6_COMPARE{a.tag}.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
