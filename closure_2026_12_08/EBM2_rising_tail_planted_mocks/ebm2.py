#!/usr/bin/env python3
"""EBM2: a Newtonian mock with a tail that rises with separation, through both estimators.
Criteria: EBM2_CRITERIA.md (committed alone first) and EBM2_DEPARTURE_D1.md (stratified draws, before any graded mock). Reuses EBM1's mock, statistic and fit helpers unchanged
(sha256-checked import). Stages, run in this order, one thread, niced:
  python3 -I -B ebm2.py --smoke      (throwaway seed, construction numbers only, no fit, not graded)
  python3 -I -B ebm2.py --mocks  > ebm2_mocks.out
  python3 -I -B ebm2.py --fit    > ebm2_fit.out
  python3 -I -B ebm2.py --words  > ebm2_words.out
  python3 -I -B ebm2.py --mutate > ebm2_MUTATE.out
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, importlib.util, json, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EBM1 = REPO / "closure_2026_12_08/EBM1_estimator_bias_planted_mocks/ebm1.py"
EBM1_SHA = "13c2ac782714cc3f1a61702086de4e73259c1d1824c8853f363145b0c5f527ee"
D1_CSV = REPO / "closure_2026_12_08/DLC1_devine_catalogue_like_for_like/rows/D1.csv"
SEEDS = [3101, 3102, 3103]
AMP = [0.0, 0.5, 1.0, 1.5, 2.0]
F_CRIT = [0.0000, 0.0010, 0.0023, 0.0036, 0.0058, 0.0088, 0.0145, 0.0125, 0.0269, 0.0376]   # criteria section 1
Q = {"S1": 0.75, "S2": 1.0, "S3": 0.5}
SHAPE_ID = {"S1": 1, "S2": 2, "S3": 3, "MUT": 9}
S_SLOPE = {"canonical": 0.5969, "alt": 0.6126}                                              # EBM1's frozen S
R_O = {"canonical": (1.1700, 0.0500), "alt": (1.1625, 0.0525)}                              # DLC1 row D1
R_H = {"canonical": (1.0188, 0.0334), "alt": (1.0183, 0.0325)}                              # EBM1 row I1
REAL_C = [(1.0019, 0.0195), (1.0044, 0.0225), (1.0093, 0.0201), (1.0882, 0.0351)]          # his four widest bins
S1_FRAC = [(2.0 ** 2 - 1.5 ** 2) / (9 - 2.25), (2.5 ** 2 - 2.0 ** 2) / (9 - 2.25), (3.0 ** 2 - 2.5 ** 2) / (9 - 2.25)]
INFO_SEEDS = SEEDS[:2]


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load_ebm1():
    if sha(EBM1) != EBM1_SHA: raise SystemExit("ebm1.py sha256 differs")
    sp = importlib.util.spec_from_file_location("ebm1", EBM1)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    m.ROWS = HERE / "rows"
    return m


def I5(x): return int(round(x * 1e5))


def n_of(A, f, Nb, tb, q):
    den = q - A * f
    return int(round(max(0.0, (A * f * Nb - tb) / den))) if den > 0 else 0


def build_lists(E, mock, f_his, shape, seed, his_tail=None, amax=2.0):
    """One ordered candidate list per bin, long enough for amax; nested in A."""
    rng = np.random.default_rng([seed, SHAPE_ID[shape]])
    q = Q.get(shape, Q["S1"])                                   # MUTATE uses S1's counts
    s, vt = mock["s_au"], mock["vt"]
    lists = []
    for i in range(10):
        inb = np.flatnonzero((s >= E.EDGES_AU[i]) & (s < E.EDGES_AU[i + 1]) & (vt < 3.0))
        Nb, tb = len(inb), int(np.sum(vt[inb] >= 1.5))
        nmax = n_of(amax, f_his[i], Nb, tb, q)
        idx = rng.choice(inb, nmax) if nmax else np.empty(0, dtype=int)
        k = np.arange(nmax); u = rng.random(nmax)                # departure D1: stratified in list order
        if shape == "S1": v = np.where(k % 4 != 3, np.sqrt(2.25 + u * 6.75), 1.5 * np.sqrt(u))
        elif shape == "S3": v = np.where(k % 2 == 0, 1.5 + 1.5 * u, 1.5 * u)
        elif shape == "S2": v = rng.choice(his_tail, nmax) if nmax else np.empty(0)
        else: v = vt[rng.choice(inb, nmax)] if nmax else np.empty(0)          # MUT: another bound pair's v~
        lists.append({"idx": idx, "vt": v, "Nb": Nb, "tb": tb, "q": q})
    return lists


def union(mock, lists, f_his, A):
    ai = np.concatenate([L["idx"][:n_of(A, f_his[i], L["Nb"], L["tb"], L["q"])] for i, L in enumerate(lists)]).astype(int)
    av = np.concatenate([L["vt"][:n_of(A, f_his[i], L["Nb"], L["tb"], L["q"])] for i, L in enumerate(lists)])
    vc = mock["vp_kms"][ai] / mock["vt"][ai]                    # the copied pair's own circular speed, km/s
    out = {k: np.concatenate([mock[k], mock[k][ai]]) for k in ("s_au", "M1", "M2", "d_obs")}
    out["vt"] = np.concatenate([mock["vt"], av]); out["vp_kms"] = np.concatenate([mock["vp_kms"], av * vc])
    out["n_U"] = int(len(ai))
    return out


def stat_cell(E, u, ref):
    st = E.his_stat(u["s_au"], u["vt"], ref=ref)
    return {"C_wide": st["C_wide"], "N_wide": st["N_wide"], "N_ctrl": st["N_ctrl"], "n_U": u["n_U"],
            "C": [b["C"] for b in st["bins"]], "f_tail": [b["f_tail"] for b in st["bins"]],
            "N_vt3": [b["N_vt3"] for b in st["bins"]]}


def his_inputs(E, P):
    if sha(E.HIS_CAT) != E.HIS_CAT_SHA or sha(E.HIS_BINS) != E.HIS_BINS_SHA: raise SystemExit("his tables differ")
    tab = [r for r in csv.DictReader(open(E.HIS_BINS, newline="")) if r["tier"] == "Tier1_DR4_NSS_AltNSS"]
    f_his = [float(r["f_tail_gt_1p5"]) for r in tab]
    assert len(f_his) == 10 and all(abs(a - b) < 5e-5 for a, b in zip(f_his, F_CRIT)), f_his
    rows = list(csv.DictReader(open(E.HIS_CAT, newline="")))
    t1 = np.array([str(r["tier1"]).strip().lower() in ("1", "true", "t", "yes") for r in rows])
    f = lambda k: np.array([float(r[k]) for r in rows])
    s_au, v2d, mt = f("s_au"), f("v_2d_kms"), f("mass_tot_msun")
    vt = v2d * 1e3 / np.sqrt(P.G * mt * P.MSUN / (s_au * P.AU))
    return f_his, s_au[t1], vt[t1]


def k3(s1, v1):
    m = (s1 >= 2000.0) & (v1 >= 1.5) & (v1 < 3.0)
    cnt = [int(np.sum(m & (v1 >= a) & (v1 < b))) for a, b in ((1.5, 2.0), (2.0, 2.5), (2.5, 3.0))]
    n = sum(cnt); chi = sum((c - n * e) ** 2 / (n * e) for c, e in zip(cnt, S1_FRAC))
    p = math.exp(-chi / 2)
    return {"word": "PASS" if p >= 0.01 else "FAIL", "counts": cnt, "N": n, "fractions": [round(c / n, 4) for c in cnt],
            "S1_fractions": [round(e, 4) for e in S1_FRAC], "chi2_2dof": round(chi, 2), "p": p}, v1[m]


def name(truth, shape, A, seed): return f"{truth}_{shape}_A{int(round(A * 10)):02d}_s{seed}"


def do_mocks(smoke=False):
    E = load_ebm1(); P = E.pipe()
    f_his, s1, v1 = his_inputs(E, P)
    K3, his_tail = k3(s1, v1)
    ref_mock = E.make_mock(P, E.REF_SEED, "N", 0.0)
    ref = E.his_stat(ref_mock["s_au"], ref_mock["vt"])
    if smoke:
        base = E.make_mock(P, 31337, "N", 0.0)
        L = build_lists(E, base, f_his, "S1", 31337)
        u = union(base, L, f_his, 1.0); c = stat_cell(E, u, ref)
        print("smoke (throwaway seed, not graded): n_U", c["n_U"], "Nb", [x["Nb"] for x in L],
              "max |tail - his|", max(abs(a - b) for a, b in zip(c["f_tail"], f_his)))
        return
    out = {"f_his": f_his, "K3": K3, "cells": {}, "rows": {}}
    print("K3", json.dumps(K3), flush=True)
    for seed in SEEDS:
        base = E.make_mock(P, seed, "N", 0.0)
        L1 = build_lists(E, base, f_his, "S1", seed)
        for A in AMP:
            nm = name("N", "S1", A, seed); u = union(base, L1, f_his, A)
            out["cells"][nm] = stat_cell(E, u, ref); out["rows"][nm] = E.write_row(nm, u, vt_cut=3.0)
            print(nm, "n_U", u["n_U"], "rows", out["rows"][nm], "C_wide %.4f" % out["cells"][nm]["C_wide"],
                  "tail", [round(x, 4) for x in out["cells"][nm]["f_tail"][5:]], flush=True)
        if seed in INFO_SEEDS:
            for shp in ("S2", "S3"):
                Ls = build_lists(E, base, f_his, shp, seed, his_tail=his_tail)
                nm = name("N", shp, 1.0, seed); u = union(base, Ls, f_his, 1.0)
                out["cells"][nm] = stat_cell(E, u, ref); out["rows"][nm] = E.write_row(nm, u, vt_cut=3.0)
                print(nm, "n_U", u["n_U"], "rows", out["rows"][nm], "C_wide %.4f" % out["cells"][nm]["C_wide"], flush=True)
    for truth in ("B_can", "B_alt"):
        base = E.make_mock(P, SEEDS[0], truth, 0.0)
        Lb = build_lists(E, base, f_his, "S1", SEEDS[0] + 50)
        for A in (0.0, 1.0):
            nm = name(truth, "S1", A, SEEDS[0]); u = union(base, Lb, f_his, A)
            out["cells"][nm] = stat_cell(E, u, ref); out["rows"][nm] = E.write_row(nm, u, vt_cut=3.0)
            print(nm, "n_U", u["n_U"], "rows", out["rows"][nm], "C_wide %.4f" % out["cells"][nm]["C_wide"], flush=True)
    # K0: construction, every seed, A = 1, S1
    dev = {s: max(abs(a - b) for a, b in zip(out["cells"][name("N", "S1", 1.0, s)]["f_tail"], f_his)) for s in SEEDS}
    out["K0"] = {"word": "PASS" if max(dev.values()) <= 0.002 else "FAIL", "max_abs_dev_per_seed": dev}
    # K2: his statistic at A = 0, mean over seeds, seven bins above 850 AU
    c0 = np.mean([out["cells"][name("N", "S1", 0.0, s)]["C"] for s in SEEDS], axis=0)
    out["K2"] = {"word": "PASS" if np.all(np.abs(c0[3:] - 1) <= 0.02) else "FAIL", "mean_C": [round(float(x), 4) for x in c0]}
    # I1: tail per bin on DLC1's D1 rows
    d = list(csv.DictReader(open(D1_CSV, newline="")))
    ds = np.array([float(r["sep_kAU"]) for r in d]) * 1e3
    dm = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in d])
    dv = np.array([float(r["v_perp_kms"]) for r in d]) * 1e3 / np.sqrt(P.G * dm * P.MSUN / (ds * P.AU))
    st_d = E.his_stat(ds, dv); st_t = E.his_stat(s1, v1)
    pool = lambda st: (sum(b["N_vt3"] - b["N_vt1p5"] for b in st["bins"][7:]) / sum(b["N_vt3"] for b in st["bins"][7:]))
    out["I1"] = {"D1_N": int(len(ds)), "D1_tail": [round(b["f_tail"], 4) for b in st_d["bins"][5:]],
                 "D1_N_vt3": [b["N_vt3"] for b in st_d["bins"][5:]], "T1_tail": [round(x, 4) for x in f_his[5:]],
                 "D1_pooled_5_30": round(pool(st_d), 4), "T1_pooled_5_30": round(pool(st_t), 4),
                 "A_D1": round(pool(st_d) / pool(st_t), 3), "D1_vt_max": round(float(dv.max()), 3)}
    json.dump(out, open(HERE / "ebm2_mocks.json", "w"), indent=1)
    print("K0", json.dumps(out["K0"])); print("K2", json.dumps(out["K2"])); print("I1", json.dumps(out["I1"]))


def do_fit(names=None):
    E = load_ebm1()
    if sha(E.PIPE) != E.PIPE_SHA: raise SystemExit("pipeline sha256 differs")
    names = names or list(json.load(open(HERE / "ebm2_mocks.json"))["rows"])
    for nm in names:
        _, rc, dt = E.fit_one(nm); print(nm, rc, f"{dt:.0f} s", flush=True)


def ours_word(Do, sDo, Ro, sRo):
    if 100000 + I5(Do) >= I5(Ro) - I5(sRo): return "TAIL REPRODUCES OUR READING"
    if I5(Do) <= max(2 * I5(sDo), I5(0.02)): return "TAIL DOES NOT MOVE OURS"
    return "TAIL CARRIES PART OF OUR READING"


def his_word(Dh, sDh):
    if abs(I5(Dh)) <= max(2 * I5(sDh), I5(0.02)): return "HIS STATISTIC STAYS PUT"
    return "HIS MOVES UP" if Dh > 0 else "HIS MOVES DOWN"


def primary(ow, Dh, Rh, sRh):
    if ow == "TAIL REPRODUCES OUR READING" and 100000 + I5(Dh) <= I5(Rh) + 2 * I5(sRh):
        return "A RISING TAIL ACCOUNTS FOR THE DISAGREEMENT"
    if ow == "TAIL DOES NOT MOVE OURS": return "A RISING TAIL DOES NOT ACCOUNT FOR IT"
    return "A RISING TAIL ACCOUNTS FOR PART OF IT"


def paired(vals0, vals1, floor):
    d = np.array(vals1) - np.array(vals0)
    sd = float(np.std(d, ddof=1)) if len(d) > 1 else float("nan")
    return float(np.mean(d)), (max(sd / math.sqrt(len(d)), floor) if len(d) > 1 else floor), [round(float(x), 5) for x in d]


def do_words():
    E = load_ebm1(); m = json.load(open(HERE / "ebm2_mocks.json")); C = m["cells"]
    fit = {nm: E.read_fit(nm) for nm in m["rows"]}
    out = {"K0": m["K0"], "K2": m["K2"], "K3": m["K3"], "I1": m["I1"], "fits": fit, "footings": {}, "lean": {}}
    if m["K0"]["word"] != "PASS": print("K0 FAIL: construction bug, no word is read"); json.dump(out, open(HERE / "ebm2.json", "w"), indent=1); return
    for f in ("canonical", "alt"):
        g = lambda truth, shp, A, s: fit[name(truth, shp, A, s)][f]
        S = S_SLOPE[f]; Ro, sRo = R_O[f]; Rh, sRh = R_H[f]
        g0 = [g("N", "S1", 0.0, s)["g"] for s in SEEDS]; s0 = [g("N", "S1", 0.0, s)["s"] for s in SEEDS]
        se0 = max(float(np.std(g0, ddof=1)), float(np.mean(s0))) / math.sqrt(3)
        K1 = "PASS" if abs(I5(float(np.mean(g0))) - 100000) <= max(3 * I5(se0), I5(0.03)) else "FAIL"
        scan = {}
        for A in AMP[1:]:
            Do, sDo, dl = paired(g0, [g("N", "S1", A, s)["g"] for s in SEEDS], 0.0025)
            Dh, sDh, hl = paired([C[name("N", "S1", 0.0, s)]["C_wide"] / S for s in SEEDS],
                                 [C[name("N", "S1", A, s)]["C_wide"] / S for s in SEEDS], 0.003)
            scan[str(A)] = {"D_o": round(Do, 5), "s_Do": round(sDo, 5), "pairs_o": dl, "T_o": round(1 + Do, 5),
                            "G_abs": round(float(np.mean([g("N", "S1", A, s)["g"] for s in SEEDS])), 5),
                            "kappa": round(float(np.mean([g("N", "S1", A, s)["kappa"] for s in SEEDS])), 4),
                            "D_h": round(Dh, 5), "s_Dh": round(sDh, 5), "pairs_h": hl, "T_h": round(1 + Dh, 5)}
        a1 = scan["1.0"]
        ow = ours_word(a1["D_o"], a1["s_Do"], Ro, sRo); hw = his_word(a1["D_h"], a1["s_Dh"])
        pw = primary(ow, a1["D_h"], Rh, sRh)
        flags = []
        if not (0.95 < a1["kappa"] < 1.05): flags.append("KAPPA OUTSIDE THE FROZEN WINDOW")
        if m["K3"]["word"] != "PASS": flags.append("S1 SHAPE NOT HIS")
        ow_f = ow if K1 == "PASS" else "NOT EVALUABLE (K1)"
        hw_f = hw if m["K2"]["word"] == "PASS" else "NOT EVALUABLE (K2)"
        pw_f = pw if (K1 == "PASS" and m["K2"]["word"] == "PASS") else "NOT EVALUABLE (" + ("K1" if K1 != "PASS" else "K2") + ")"
        # I6: amplitude at which T_o reaches R_o
        As = [0.0] + AMP[1:]; Ts = [1.0] + [scan[str(A)]["T_o"] for A in AMP[1:]]
        astar = "BEYOND THE SCAN"
        for (xa, ta), (xb, tb) in zip(zip(As, Ts), zip(As[1:], Ts[1:])):
            if ta < Ro <= tb: astar = round(xa + (Ro - ta) * (xb - xa) / (tb - ta), 2); break
        info = {}
        for shp in ("S2", "S3"):
            Do, sDo, dl = paired([g("N", "S1", 0.0, s)["g"] for s in INFO_SEEDS], [g("N", shp, 1.0, s)["g"] for s in INFO_SEEDS], 0.0025)
            Dh, sDh, hl = paired([C[name("N", "S1", 0.0, s)]["C_wide"] / S for s in INFO_SEEDS],
                                 [C[name("N", shp, 1.0, s)]["C_wide"] / S for s in INFO_SEEDS], 0.003)
            info[shp] = {"T_o": round(1 + Do, 5), "pairs_o": dl, "T_h": round(1 + Dh, 5), "pairs_h": hl,
                         "kappa": round(float(np.mean([g("N", shp, 1.0, s)["kappa"] for s in INFO_SEEDS])), 4),
                         "n_U": [C[name("N", shp, 1.0, s)]["n_U"] for s in INFO_SEEDS]}
        tb_ = "B_can" if f == "canonical" else "B_alt"
        b0, b1 = g(tb_, "S1", 0.0, SEEDS[0]), g(tb_, "S1", 1.0, SEEDS[0])
        info["I4"] = {"truth": tb_, "ours_A0": b0["g"], "ours_A1": b1["g"], "sigma_fit": b1["s"], "kappa_A1": b1["kappa"],
                      "C_wide_A0": round(C[name(tb_, "S1", 0.0, SEEDS[0])]["C_wide"], 4),
                      "C_wide_A1": round(C[name(tb_, "S1", 1.0, SEEDS[0])]["C_wide"], 4)}
        out["footings"][f] = {"K1": K1, "g_A0": g0, "se_A0": round(se0, 5), "scan": scan, "OURS": ow_f, "OURS_as_computed": ow,
                              "HIS": hw_f, "HIS_as_computed": hw, "PRIMARY": pw_f, "PRIMARY_as_computed": pw, "flags": flags,
                              "share_of_our_excess": round(a1["D_o"] / (Ro - 1), 3),
                              "share_of_gap": round((a1["D_o"] - a1["D_h"]) / (Ro - Rh), 3), "A_star": astar, "info": info}
        out["lean"][f] = {"dO": I5(a1["D_o"]), "sO": I5(a1["s_Do"]), "rO": I5(Ro), "srO": I5(sRo), "dH": I5(a1["D_h"]),
                          "sH": I5(a1["s_Dh"]), "rH": I5(Rh), "srH": I5(sRh),
                          "ours": ["TAIL REPRODUCES OUR READING", "TAIL DOES NOT MOVE OURS", "TAIL CARRIES PART OF OUR READING"].index(ow),
                          "his": ["HIS STATISTIC STAYS PUT", "HIS MOVES UP", "HIS MOVES DOWN"].index(hw),
                          "primary": ["A RISING TAIL ACCOUNTS FOR THE DISAGREEMENT", "A RISING TAIL DOES NOT ACCOUNT FOR IT",
                                      "A RISING TAIL ACCOUNTS FOR PART OF IT"].index(pw)}
        print(f"== {f}: K1 {K1} (A = 0 mean {np.mean(g0):.4f}, seeds {g0}, se {se0:.4f})")
        print(f"   PRIMARY: {pw_f} | OURS: {ow_f} | HIS: {hw_f} | flags {flags}")
        print(f"   share of our excess {out['footings'][f]['share_of_our_excess']}, share of the gap {out['footings'][f]['share_of_gap']}, A* {astar}")
        for A in AMP[1:]:
            x = scan[str(A)]
            print(f"   A {A}: T_o {x['T_o']:.4f} +- {x['s_Do']:.4f} (abs {x['G_abs']:.4f}, kappa {x['kappa']}, pairs {x['pairs_o']})"
                  f" | T_h {x['T_h']:.4f} +- {x['s_Dh']:.4f} (pairs {x['pairs_h']})")
        for k, v in info.items(): print("   info", k, json.dumps(v))
    # I5: his per-bin profile at A = 1 against his real four widest bins
    prof = np.array([C[name("N", "S1", 1.0, s)]["C"][6:] for s in SEEDS]); prof0 = np.array([C[name("N", "S1", 0.0, s)]["C"][6:] for s in SEEDS])
    pm, pe = prof.mean(0), prof.std(0, ddof=1) / math.sqrt(3)
    p0, e0 = prof0.mean(0), prof0.std(0, ddof=1) / math.sqrt(3)
    chi = lambda mu, er: float(sum(((rc - a) / math.hypot(re, b)) ** 2 for (rc, re), a, b in zip(REAL_C, mu, er)))
    out["I5"] = {"real": [r[0] for r in REAL_C], "mock_A1": [round(float(x), 4) for x in pm], "mock_A1_err": [round(float(x), 4) for x in pe],
                 "chi2_A1": round(chi(pm, pe), 2), "mock_A0": [round(float(x), 4) for x in p0], "chi2_A0": round(chi(p0, e0), 2)}
    print("I5", json.dumps(out["I5"])); print("I1", json.dumps(m["I1"])); print("K0", m["K0"]["word"], "K2", m["K2"]["word"], "K3", json.dumps(m["K3"]))
    json.dump(out, open(HERE / "ebm2.json", "w"), indent=1)


def do_mutate():
    E = load_ebm1(); P = E.pipe(); m = json.load(open(HERE / "ebm2_mocks.json")); base_w = json.load(open(HERE / "ebm2.json"))
    f_his = m["f_his"]
    ref_mock = E.make_mock(P, E.REF_SEED, "N", 0.0); ref = E.his_stat(ref_mock["s_au"], ref_mock["vt"])
    cells = {}
    for seed in SEEDS:
        base = E.make_mock(P, seed, "N", 0.0)
        Lm = build_lists(E, base, f_his, "MUT", seed)
        nm = name("N", "MUT", 1.0, seed); u = union(base, Lm, f_his, 1.0)
        cells[nm] = stat_cell(E, u, ref); cells[nm]["rows"] = E.write_row(nm, u, vt_cut=3.0)
        _, rc, dt = E.fit_one(nm); print(nm, "n_U", u["n_U"], rc, f"{dt:.0f} s", flush=True)
    out = {"cells": cells, "footings": {}}
    for f in ("canonical", "alt"):
        fit0 = [base_w["fits"][name("N", "S1", 0.0, s)][f]["g"] for s in SEEDS]
        fit1 = [E.read_fit(name("N", "MUT", 1.0, s))[f]["g"] for s in SEEDS]
        Do, sDo, dl = paired(fit0, fit1, 0.0025)
        Dh, sDh, hl = paired([m["cells"][name("N", "S1", 0.0, s)]["C_wide"] / S_SLOPE[f] for s in SEEDS],
                             [cells[name("N", "MUT", 1.0, s)]["C_wide"] / S_SLOPE[f] for s in SEEDS], 0.003)
        ow = ours_word(Do, sDo, *R_O[f]); hw = his_word(Dh, sDh)
        bites = (ow == "TAIL DOES NOT MOVE OURS") and (hw == "HIS STATISTIC STAYS PUT")
        out["footings"][f] = {"D_o": round(Do, 5), "s_Do": round(sDo, 5), "pairs_o": dl, "D_h": round(Dh, 5), "s_Dh": round(sDh, 5),
                              "pairs_h": hl, "OURS": ow, "HIS": hw, "reads_as_required": bites,
                              "base_OURS": base_w["footings"][f]["OURS_as_computed"], "base_HIS": base_w["footings"][f]["HIS_as_computed"]}
        print(f"== MUTATE {f}: OURS {ow} (D_o {Do:+.4f} +- {sDo:.4f}; base {base_w['footings'][f]['OURS_as_computed']})"
              f" | HIS {hw} (D_h {Dh:+.4f} +- {sDh:.4f}) | reads as required: {bites}")
    json.dump(out, open(HERE / "ebm2_MUTATE.json", "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("smoke", "mocks", "fit", "words", "mutate"): ap.add_argument("--" + k, action="store_true")
    a = ap.parse_args()
    if a.smoke: do_mocks(smoke=True)
    if a.mocks: do_mocks()
    if a.fit: do_fit()
    if a.words: do_words()
    if a.mutate: do_mutate()
