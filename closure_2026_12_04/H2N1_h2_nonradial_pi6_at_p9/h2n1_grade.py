#!/usr/bin/env python3
"""H2N1 grading of route (ii)(b) and the calibration: reads ckpt/ (written by h2n1_numeric.py), writes h2n1_grade.json/.out.
  python3 -I -B h2n1_grade.py calib     K1 (FBR1's radial result) and K3 only: read BEFORE the non-radial result
  python3 -I -B h2n1_grade.py all       K1, K3, the per-l grades, twins, precision, P9 information
Criteria FROZEN_CRITERIA.md (d10bb6a4cc). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing."""
import os, sys, json
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
CK = os.path.join(HERE, "ckpt")
sys.path.insert(0, HERE)
FOOTS = ("canonical", "alt")
OUT, RES = [], {}


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def case(foot, bg, nd, l, br, dps=30, extra=""):
    p = os.path.join(CK, "spec_" + f"{foot}|{bg}|nd{nd}|l{l}|{br}|dps{dps}{extra}".replace("|", "_") + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def rel(a, b): return abs(float(mp.mpf(a)) / float(mp.mpf(b)) - 1)


# FBR1 fbr1_h2_ladder.out (printed digits)
FBR1 = {"canonical": dict(w2min="2.8332522e-5", Amin="1.01252e-10", Vmin="193409.598292", ladder=0.02313,
                          low={0: ("2.83325e-5", "0.000457662"), 1: ("4.87469e-5", "0.000623314"), 2: ("7.43649e-5", "0.000831529"),
                               3: ("0.000104968", "0.00108024"), 4: ("0.000140368", "0.00136793")}),
        "alt": dict(w2min="2.2656666e-5", Amin="7.07685e-11", Vmin="233737.099866", ladder=0.023,
                    low={0: ("2.26567e-5", "0.000331626"), 1: ("3.98964e-5", "0.00047473"), 2: ("6.15343e-5", "0.00065461"),
                         3: ("8.73808e-5", "0.000869464"), 4: ("0.000117275", "0.00111797")})}


def k1(foot):
    cs = [case(foot, "B3", nd, l, br) for nd in (16, 20, 24) for l in range(5) for br in ("lo", "hi")]
    if any(c is None for c in cs):
        return None
    f = FBR1[foot]
    w2min = min(mp.mpf(c["omega2_min"]) for c in cs)
    Amin = min(mp.mpf(c["A_min"]) for c in cs); Vmin = min(mp.mpf(c["V_min"]) for c in cs)
    devs = dict(w2min=rel(w2min, f["w2min"]), Amin=rel(Amin, f["Amin"]), Vmin=rel(Vmin, f["Vmin"]))
    lowdev = 0.0
    for l, (lo, hi) in f["low"].items():
        lowdev = max(lowdev, rel(case(foot, "B3", 16, l, "lo")["omega2_low"][0], lo), rel(case(foot, "B3", 16, l, "hi")["omega2_low"][0], hi))
    devs["low_by_l_nd16"] = lowdev
    lad = 0.0
    for l in range(5):
        for br in ("lo", "hi"):
            a_, b_ = case(foot, "B3", 20, l, br), case(foot, "B3", 24, l, br)
            lad = max(lad, max(rel(p_, q_) for p_, q_ in zip(a_["omega2_low"][:3], b_["omega2_low"][:3])))
    devs["ladder_20_24"] = lad; devs["ladder_vs_FBR1"] = abs(lad / f["ladder"] - 1)
    allpos = all(c["all_positive"] for c in cs); pd = all(c["A_pd"] and c["V_pd"] for c in cs)
    ok = allpos and pd and all(v <= 0.01 for k, v in devs.items() if k != "ladder_20_24")
    return dict(ok=ok, all_positive=allpos, both_pd=pd, w2min=mp.nstr(w2min, 9), Amin=mp.nstr(Amin, 7), Vmin=mp.nstr(Vmin, 13),
                ladder_20_24=lad, devs=devs, qmin_B3=min(c["qmin"] for c in cs))


def k3(foot):
    p = os.path.join(CK, f"K3_{foot}.json")
    if not os.path.exists(p): return None
    k = json.load(open(p))
    return dict(ok=all(float(c["max_rel_dev"]) <= 1e-25 for c in k), cells=k)


def calib():
    RES["K1"] = {}; RES["K3"] = {}
    for foot in FOOTS:
        RES["K1"][foot] = k1(foot); RES["K3"][foot] = k3(foot)
        r = RES["K1"][foot]
        if r:
            P(f"K1 [{foot}] {'PASS' if r['ok'] else 'FAIL'}: lane code on B3 (Theta = f''(q), q_min {r['qmin_B3']:.4g}), mu_K = 0, l 0-4, "
              f"nd 16/20/24: min omega^2 {r['w2min']} (FBR1 {FBR1[foot]['w2min']}), min eig A-hat {r['Amin']} (FBR1 {FBR1[foot]['Amin']}), "
              f"min eig V-hat {r['Vmin']} (FBR1 {FBR1[foot]['Vmin']}); nd16 lowest by l and bracket max rel dev "
              f"{r['devs']['low_by_l_nd16']:.2e}; ladder 20 -> 24 {r['ladder_20_24']:.5f} (FBR1 {FBR1[foot]['ladder']}); every omega^2 > 0 "
              f"{r['all_positive']}; both matrices PD {r['both_pd']}; max rel dev {max(v for k, v in r['devs'].items() if k != 'ladder_20_24'):.2e}")
        else:
            P(f"K1 [{foot}] not yet available")
        k = RES["K3"][foot]
        if k:
            P(f"K3 [{foot}] {'PASS' if k['ok'] else 'FAIL'}: uniform ball through the per-cell path, max rel dev "
              f"{max(float(c['max_rel_dev']) for c in k['cells']):.1e} (<= 1e-25)")


def grade_all():
    from h2n1_numeric import domain_profiles
    RES["perl"] = {}; RES["P9_info"] = {}; RES["ladder"] = {}
    for foot in FOOTS:
        g = dict(cases=0, A_pd=True, V_pd=True, V_ge_gmin=True, all_pos=True, worst={})
        lad_max = {}
        p9 = {}
        for bg in ("B3", "B4", "B5"):
            for br in ("lo", "hi"):
                _, _, _, rho_c, gcell, M, mu2, info = domain_profiles(foot, bg, 24, br)
                floor = -float(np.max(rho_c))
                for l in range(9):
                    cs = {nd: case(foot, bg, nd, l, br) for nd in (16, 20, 24)}
                    if any(c is None for c in cs.values()):
                        g.setdefault("missing", []).append(f"{bg}|l{l}|{br}"); continue
                    for nd, c in cs.items():
                        g["cases"] += 1
                        g["A_pd"] &= c["A_pd"]; g["V_pd"] &= c["V_pd"]; g["V_ge_gmin"] &= c["V_ge_gmin"]; g["all_pos"] &= c["all_positive"]
                        for k_ in ("A_min", "V_min", "omega2_min"):
                            v = float(mp.mpf(c[k_]))
                            key = f"{bg}|{k_}"
                            if key not in g["worst"] or v < g["worst"][key]["v"]:
                                g["worst"][key] = dict(v=v, at=f"nd{nd} l{l} {br}")
                    for k_ in ("A_min", "V_min", "omega2_min"):
                        d = rel(cs[20][k_], cs[24][k_])
                        key = f"{bg}|{k_}"
                        if key not in lad_max or d > lad_max[key]["d"]:
                            lad_max[key] = dict(d=d, at=f"l{l} {br}")
                    # P9 information (reported, not graded)
                    for nd, c in cs.items():
                        q9 = c.get("P9", {})
                        if "omega2_min" in q9:
                            w9 = float(mp.mpf(q9["omega2_min"]))
                            k9 = f"{bg}|{br}"
                            e = p9.setdefault(k9, dict(n_negative_max=0, n_total=0, min_w2=np.inf, floor=floor, below_floor=False,
                                                       upper_half_min=np.inf, ladder_min_w2={}))
                            e["n_negative_max"] = max(e["n_negative_max"], q9["n_negative"]); e["n_total"] = max(e["n_total"], q9["n"])
                            e["min_w2"] = min(e["min_w2"], w9)
                            e["below_floor"] |= w9 < floor * (1 + 1e-6)
                            e["upper_half_min"] = min(e["upper_half_min"], float(mp.mpf(q9["upper_half_min"])))
                            e["ladder_min_w2"].setdefault(f"l{l}", {})[f"nd{nd}"] = w9
        ladder_ok = all(v["d"] < 0.05 for v in lad_max.values())
        g["ladder"] = lad_max; g["ladder_ok"] = ladder_ok
        for k9, e in p9.items():
            ch = []
            for l_, dd in e["ladder_min_w2"].items():
                if "nd20" in dd and "nd24" in dd:
                    ch.append(abs(dd["nd24"] / dd["nd20"] - 1))
            e["ladder_change_min_w2_max"] = max(ch) if ch else None
            e.pop("ladder_min_w2")
        RES["perl"][foot] = g; RES["P9_info"][foot] = p9
        P(f"PER-l [{foot}] mu_K = 0, l 0-8, B3/B4/B5 x lo/hi x nd 16/20/24 ({g['cases']} cases): A-hat PD {g['A_pd']}; V PD {g['V_pd']}; "
          f"V >= min gamma Theta {g['V_ge_gmin']}; every omega^2 > 0 {g['all_pos']}; ladder 20 -> 24 < 5 % {ladder_ok}")
        for k_, v in sorted(g["worst"].items()):
            P(f"    smallest {k_}: {v['v']:.6g} at {v['at']}; ladder 20 -> 24 max {lad_max[k_]['d']:.4f} at {lad_max[k_]['at']}")
        for k9, e in sorted(p9.items()):
            P(f"    P9 (reported) {k9}: negative omega^2 up to {e['n_negative_max']} of {e['n_total']} modes; most negative "
              f"{e['min_w2']:.6g} vs the mass floor -K rho_max = {e['floor']:.6g} (below the floor: {e['below_floor']}); "
              f"upper-half min {e['upper_half_min']:.4g}; ladder change of the most negative {e['ladder_change_min_w2_max']}")
    # twins
    RES["twins"] = {}
    for foot in FOOTS:
        t1 = [case(foot, "B3", nd, l, br, extra="|noscreen") for nd in (16, 20, 24) for l in range(5) for br in ("lo", "hi")]
        t1 = [c for c in t1 if c]
        neg1 = sum(1 for c in t1 if not c["all_positive"])
        w1 = min((float(mp.mpf(c["omega2_min"])) for c in t1 if "omega2_min" in c), default=None)
        rho_neg = any(not c["A_pd"] for c in t1)
        t2 = {nd: [case(foot, "B4", nd, l, "lo", extra="|negtheta") for l in range(1, 9)] for nd in (16, 20, 24)}
        t2min = {nd: min((float(mp.mpf(c["omega2_min"])) for c in v if c and "omega2_min" in c), default=None) for nd, v in t2.items()}
        t2Vneg = {nd: all(c and not c["V_pd"] for c in v) for nd, v in t2.items()}
        grows = all(t2min[a] is not None and t2min[b] is not None and t2min[b] < t2min[a] for a, b in ((16, 20), (20, 24)))
        RES["twins"][foot] = dict(TW1=dict(cases=len(t1), flagged=neg1, min_w2=w1, rho_tau_negative=rho_neg, bites=neg1 > 0 and rho_neg),
                                  TW2=dict(min_w2_by_nd={str(k): v for k, v in t2min.items()}, V_indefinite=t2Vneg, grows_with_ladder=grows,
                                           bites=bool(grows and all(t2Vneg.values()) and all(v is not None and v < 0 for v in t2min.values()))))
        r = RES["twins"][foot]
        P(f"TW1 [{foot}] {'BITES' if r['TW1']['bites'] else 'DOES NOT BITE'}: noscreen B3, {r['TW1']['cases']} cases, flagged (omega^2 < 0 or no "
          f"spectrum) {r['TW1']['flagged']}, min omega^2 {r['TW1']['min_w2']} (FBR1 noscreen -0.14744782 / -0.059234171), rho_tau < 0 {rho_neg}")
        P(f"TW2 [{foot}] {'BITES' if r['TW2']['bites'] else 'DOES NOT BITE'}: Theta -> -f'' on B4, l 1-8: min omega^2 by nd {r['TW2']['min_w2_by_nd']}; "
          f"V indefinite {t2Vneg}; grows with the ladder {grows}")
    # precision
    RES["precision"] = {}
    for foot in FOOTS:
        mx = 0.0
        for bg in ("B3", "B4", "B5"):
            for l in (1, 8):
                a_, b_ = case(foot, bg, 16, l, "lo", 30), case(foot, bg, 16, l, "lo", 40)
                if a_ and b_:
                    for k_ in ("A_min", "V_min", "omega2_min"):
                        mx = max(mx, rel(a_[k_], b_[k_]))
        RES["precision"][foot] = mx
        P(f"PRECISION [{foot}] 30 vs 40 digits (l = 1, 8, nd 16, B3/B4/B5): max rel {mx:.2e} (<= 1e-10: {mx <= 1e-10})")


if __name__ == "__main__":
    calib()
    if len(sys.argv) > 1 and sys.argv[1] == "all":
        grade_all()
    tag = "_calib" if len(sys.argv) < 2 or sys.argv[1] == "calib" else ""
    json.dump(RES, open(os.path.join(HERE, f"h2n1_grade{tag}.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, f"h2n1_grade{tag}.out"), "w").write("\n".join(OUT) + "\n")
