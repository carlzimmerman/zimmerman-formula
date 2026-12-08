#!/usr/bin/env python3
"""EBM4 (EBM4_CRITERIA.md, commit 273e976777): EBM2's rising-tail test graded with Devine's own tail shape.

  python3 -I -B ebm4.py --mocks  > ebm4_mocks.out
  python3 -I -B ebm4.py --fit    > ebm4_fit.out
  python3 -I -B ebm4.py --words  > ebm4_words.out
  python3 -I -B ebm4.py --mutate > ebm4_MUTATE.out

ebm2.py is imported unchanged after a sha256 check (it checks ebm1.py, which checks the frozen pipeline).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, importlib.util, json, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EBM2 = REPO / "closure_2026_12_08/EBM2_rising_tail_planted_mocks/ebm2.py"
EBM2_SHA = "a9936c3541d0f9aeec38072ca956c154b5cc8411e99e3446dbc0fd11d23fc865"
SEEDS = [3401, 3402, 3403]
AMP = [0.0, 1.0, 2.0, 3.0, 4.0]
SID = {"S2b": 21, "S2c": 22, "MUT1": 29}


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


if sha(EBM2) != EBM2_SHA: raise SystemExit("ebm2.py sha256 differs")
_sp = importlib.util.spec_from_file_location("ebm2", EBM2)
M2 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(M2)
name, paired, I5 = M2.name, M2.paired, M2.I5


def load():
    E = M2.load_ebm1(); E.ROWS = HERE / "rows"; return E


def build(E, mock, f_his, seed, shape, q, draw):
    """Same structure as ebm2.build_lists (one ordered list per bin, nested in A), own shapes."""
    rng = np.random.default_rng([seed, SID[shape]])
    s, vt = mock["s_au"], mock["vt"]; lists = []
    for i in range(10):
        inb = np.flatnonzero((s >= E.EDGES_AU[i]) & (s < E.EDGES_AU[i + 1]) & (vt < 3.0))
        Nb, tb = len(inb), int(np.sum(vt[inb] >= 1.5))
        nmax = M2.n_of(max(AMP), f_his[i], Nb, tb, q)
        idx = rng.choice(inb, nmax) if nmax else np.empty(0, dtype=int)
        v = draw(rng, i, nmax, vt[inb]) if nmax else np.empty(0)
        lists.append({"idx": idx, "vt": v, "Nb": Nb, "tb": tb, "q": q})
    return lists


def shapes(E, s1, v1, his_tail):
    tail_bin = []
    for i in range(10):
        m = (s1 >= E.EDGES_AU[i]) & (s1 < E.EDGES_AU[i + 1]) & (v1 >= 1.5) & (v1 < 3.0)
        tail_bin.append(v1[m])
    n15 = int(np.sum(his_tail < 2.0)); d = (n15 / len(his_tail)) / 0.5        # density at 1.5 per unit v~, as share of tail
    q_c = 1.0 / (1.0 + 0.75 * d)                                                # below: p = (d/1.5) v~, mass 0.75 d
    def s2b(rng, i, n, _): return rng.choice(tail_bin[i], n)
    def s2c(rng, i, n, _):
        k = np.arange(n); below = np.floor((k + 1) * (1 - q_c)) > np.floor(k * (1 - q_c))
        return np.where(below, 1.5 * np.sqrt(rng.random(n)), rng.choice(his_tail, n))
    def mut(rng, i, n, vb): return rng.choice(vb, n)
    return {"S2b": (1.0, s2b), "S2c": (q_c, s2c), "MUT1": (1.0, mut)}, {"q_S2c": q_c, "his_density_1p5": d,
            "tail_bin_n": [int(len(t)) for t in tail_bin]}


def cell(E, out, ref, nm, base, lists, f_his, A):
    u = M2.union(base, lists, f_his, A)
    out["cells"][nm] = M2.stat_cell(E, u, ref); out["rows"][nm] = E.write_row(nm, u, vt_cut=3.0)
    print(nm, "n_U", u["n_U"], "rows", out["rows"][nm], "C_wide %.4f" % out["cells"][nm]["C_wide"],
          "tail", [round(x, 4) for x in out["cells"][nm]["f_tail"][5:]], flush=True)


def do_mocks():
    E = load(); P = E.pipe()
    f_his, s1, v1 = M2.his_inputs(E, P)
    _, his_tail = M2.k3(s1, v1)
    ref_mock = E.make_mock(P, E.REF_SEED, "N", 0.0); ref = E.his_stat(ref_mock["s_au"], ref_mock["vt"])
    SH, shinfo = shapes(E, s1, v1, his_tail)
    out = {"f_his": f_his, "shapes": shinfo, "his_tail_n": int(len(his_tail)), "cells": {}, "rows": {}}
    # K4: EBM2's S2 cell rebuilt through the imported functions
    b = E.make_mock(P, 3101, "N", 0.0); L = M2.build_lists(E, b, f_his, "S2", 3101, his_tail=his_tail)
    u = M2.union(b, L, f_his, 1.0); c = M2.stat_cell(E, u, ref)
    rec = json.load(open(EBM2.parent / "ebm2_mocks.json"))["cells"]["N_S2_A10_s3101"]
    out["K4"] = {"word": "PASS" if (c["C_wide"] == rec["C_wide"] and c["n_U"] == rec["n_U"]) else "FAIL",
                 "rebuilt": [c["C_wide"], c["n_U"]], "recorded": [rec["C_wide"], rec["n_U"]]}
    print("K4", json.dumps(out["K4"]), flush=True)
    for seed in SEEDS:
        base = E.make_mock(P, seed, "N", 0.0)
        L2 = M2.build_lists(E, base, f_his, "S2", seed, his_tail=his_tail, amax=max(AMP))
        for A in AMP: cell(E, out, ref, name("N", "S2", A, seed), base, L2, f_his, A)
        for shp in ("S2b", "S2c"):
            q, dr = SH[shp]; cell(E, out, ref, name("N", shp, 1.0, seed), base, build(E, base, f_his, seed, shp, q, dr), f_his, 1.0)
    for truth in ("B_can", "B_alt"):
        base = E.make_mock(P, SEEDS[0], truth, 0.0)
        Lb = M2.build_lists(E, base, f_his, "S2", SEEDS[0] + 50, his_tail=his_tail)
        for A in (0.0, 1.0): cell(E, out, ref, name(truth, "S2", A, SEEDS[0]), base, Lb, f_his, A)
    dev = {s: max(abs(a - b) for a, b in zip(out["cells"][name("N", "S2", 1.0, s)]["f_tail"], f_his)) for s in SEEDS}
    out["K0"] = {"word": "PASS" if max(dev.values()) <= 0.002 else "FAIL", "max_abs_dev_per_seed": dev}
    c0 = np.mean([out["cells"][name("N", "S2", 0.0, s)]["C"] for s in SEEDS], axis=0)
    out["K2"] = {"word": "PASS" if np.all(np.abs(c0[3:] - 1) <= 0.02) else "FAIL", "mean_C": [round(float(x), 4) for x in c0]}
    json.dump(out, open(HERE / "ebm4_mocks.json", "w"), indent=1)
    print("K0", json.dumps(out["K0"])); print("K2", json.dumps(out["K2"])); print("shapes", json.dumps(shinfo))


def do_fit(names=None):
    E = load()
    if sha(E.PIPE) != E.PIPE_SHA: raise SystemExit("pipeline sha256 differs")
    for nm in names or list(json.load(open(HERE / "ebm4_mocks.json"))["rows"]):
        _, rc, dt = E.fit_one(nm); print(nm, rc, f"{dt:.0f} s", flush=True)


def do_words():
    E = load(); m = json.load(open(HERE / "ebm4_mocks.json")); C = m["cells"]
    fit = {nm: E.read_fit(nm) for nm in m["rows"]}
    out = {"K0": m["K0"], "K2": m["K2"], "K4": m["K4"], "shapes": m["shapes"], "fits": fit, "footings": {}, "lean": {}}
    if m["K0"]["word"] != "PASS": print("K0 FAIL: construction bug, no word is read"); json.dump(out, open(HERE / "ebm4.json", "w"), indent=1); return
    for f in ("canonical", "alt"):
        g = lambda nm: fit[nm][f]; S = M2.S_SLOPE[f]; Ro, sRo = M2.R_O[f]; Rh, sRh = M2.R_H[f]
        g0 = [g(name("N", "S2", 0.0, s))["g"] for s in SEEDS]; s0 = [g(name("N", "S2", 0.0, s))["s"] for s in SEEDS]
        se0 = max(float(np.std(g0, ddof=1)), float(np.mean(s0))) / math.sqrt(3)
        K1 = "PASS" if abs(I5(float(np.mean(g0))) - 100000) <= max(3 * I5(se0), I5(0.03)) else "FAIL"
        h0 = [C[name("N", "S2", 0.0, s)]["C_wide"] / S for s in SEEDS]
        def row(shp, A):
            Do, sDo, dl = paired(g0, [g(name("N", shp, A, s))["g"] for s in SEEDS], 0.0025)
            Dh, sDh, hl = paired(h0, [C[name("N", shp, A, s)]["C_wide"] / S for s in SEEDS], 0.003)
            return {"D_o": round(Do, 5), "s_Do": round(sDo, 5), "pairs_o": dl, "T_o": round(1 + Do, 5),
                    "G_abs": round(float(np.mean([g(name("N", shp, A, s))["g"] for s in SEEDS])), 5),
                    "kappa": round(float(np.mean([g(name("N", shp, A, s))["kappa"] for s in SEEDS])), 4),
                    "D_h": round(Dh, 5), "s_Dh": round(sDh, 5), "pairs_h": hl, "T_h": round(1 + Dh, 5)}
        scan = {str(A): row("S2", A) for A in AMP[1:]}
        a1 = scan["1.0"]
        ow = M2.ours_word(a1["D_o"], a1["s_Do"], Ro, sRo); hw = M2.his_word(a1["D_h"], a1["s_Dh"]); pw = M2.primary(ow, a1["D_h"], Rh, sRh)
        flags = [] if 0.95 < a1["kappa"] < 1.05 else ["KAPPA OUTSIDE THE FROZEN WINDOW"]
        bad = [k for k, ok in (("K4", m["K4"]["word"] == "PASS"), ("K1", K1 == "PASS")) if not ok]
        ow_f = ow if not bad else f"NOT EVALUABLE ({bad[0]})"
        hw_f = hw if (m["K2"]["word"] == "PASS" and m["K4"]["word"] == "PASS") else "NOT EVALUABLE (" + ("K4" if m["K4"]["word"] != "PASS" else "K2") + ")"
        bad_p = bad + ([] if m["K2"]["word"] == "PASS" else ["K2"])
        pw_f = pw if not bad_p else f"NOT EVALUABLE ({bad_p[0]})"
        As = [0.0] + AMP[1:]; Ts = [1.0] + [scan[str(A)]["T_o"] for A in AMP[1:]]; astar = "BEYOND THE SCAN"
        for (xa, ta), (xb, tb) in zip(zip(As, Ts), zip(As[1:], Ts[1:])):
            if ta < Ro <= tb: astar = round(xa + (Ro - ta) * (xb - xa) / (tb - ta), 2); break
        info = {shp: row(shp, 1.0) for shp in ("S2b", "S2c")}
        tb_ = "B_can" if f == "canonical" else "B_alt"
        b0, b1 = g(name(tb_, "S2", 0.0, SEEDS[0])), g(name(tb_, "S2", 1.0, SEEDS[0]))
        info["I2"] = {"truth": tb_, "ours_A0": b0["g"], "ours_A1": b1["g"], "sigma_fit": b1["s"], "kappa_A1": b1["kappa"],
                      "C_wide_A0": round(C[name(tb_, "S2", 0.0, SEEDS[0])]["C_wide"], 4), "C_wide_A1": round(C[name(tb_, "S2", 1.0, SEEDS[0])]["C_wide"], 4)}
        out["footings"][f] = {"K1": K1, "g_A0": g0, "se_A0": round(se0, 5), "scan": scan, "OURS": ow_f, "OURS_as_computed": ow,
                              "HIS": hw_f, "HIS_as_computed": hw, "PRIMARY": pw_f, "PRIMARY_as_computed": pw, "flags": flags,
                              "share_of_our_excess": round(a1["D_o"] / (Ro - 1), 3), "share_of_gap": round((a1["D_o"] - a1["D_h"]) / (Ro - Rh), 3),
                              "A_star": astar, "info": info}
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
    prof = np.array([C[name("N", "S2", 1.0, s)]["C"][6:] for s in SEEDS]); pm, pe = prof.mean(0), prof.std(0, ddof=1) / math.sqrt(3)
    chi = float(sum(((rc - a) / math.hypot(re, b)) ** 2 for (rc, re), a, b in zip(M2.REAL_C, pm, pe)))
    out["I3"] = {"real": [r[0] for r in M2.REAL_C], "mock_A1": [round(float(x), 4) for x in pm], "mock_A1_err": [round(float(x), 4) for x in pe], "chi2_A1": round(chi, 2)}
    print("I3", json.dumps(out["I3"])); print("K0", m["K0"]["word"], "K2", m["K2"]["word"], "K4", m["K4"]["word"], "shapes", json.dumps(m["shapes"]))
    json.dump(out, open(HERE / "ebm4.json", "w"), indent=1)


def do_mutate():
    E = load(); P = E.pipe(); m = json.load(open(HERE / "ebm4_mocks.json")); W = json.load(open(HERE / "ebm4.json"))
    f_his = m["f_his"]; ref_mock = E.make_mock(P, E.REF_SEED, "N", 0.0); ref = E.his_stat(ref_mock["s_au"], ref_mock["vt"])
    f2, s1, v1 = M2.his_inputs(E, P); _, his_tail = M2.k3(s1, v1); SH, _ = shapes(E, s1, v1, his_tail)
    cells = {}
    for seed in SEEDS:
        base = E.make_mock(P, seed, "N", 0.0); q, dr = SH["MUT1"]
        nm = name("N", "MUT1", 1.0, seed); u = M2.union(base, build(E, base, f_his, seed, "MUT1", q, dr), f_his, 1.0)
        cells[nm] = M2.stat_cell(E, u, ref); cells[nm]["rows"] = E.write_row(nm, u, vt_cut=3.0)
        _, rc, dt = E.fit_one(nm); print(nm, "n_U", u["n_U"], rc, f"{dt:.0f} s", flush=True)
    out = {"cells": cells, "footings": {}}
    for f in ("canonical", "alt"):
        fit0 = W["footings"][f]["g_A0"]; fit1 = [E.read_fit(name("N", "MUT1", 1.0, s))[f]["g"] for s in SEEDS]
        Do, sDo, dl = paired(fit0, fit1, 0.0025)
        Dh, sDh, hl = paired([m["cells"][name("N", "S2", 0.0, s)]["C_wide"] / M2.S_SLOPE[f] for s in SEEDS],
                             [cells[name("N", "MUT1", 1.0, s)]["C_wide"] / M2.S_SLOPE[f] for s in SEEDS], 0.003)
        ow = M2.ours_word(Do, sDo, *M2.R_O[f]); hw = M2.his_word(Dh, sDh)
        ok = ow == "TAIL DOES NOT MOVE OURS" and hw == "HIS STATISTIC STAYS PUT"
        out["footings"][f] = {"D_o": round(Do, 5), "s_Do": round(sDo, 5), "pairs_o": dl, "D_h": round(Dh, 5), "s_Dh": round(sDh, 5),
                              "pairs_h": hl, "OURS": ow, "HIS": hw, "reads_as_required": ok}
        print(f"== MUTATE {f}: OURS {ow} (D_o {Do:+.4f} +- {sDo:.4f}) | HIS {hw} (D_h {Dh:+.4f} +- {sDh:.4f}) | reads as required: {ok}")
    json.dump(out, open(HERE / "ebm4_MUTATE.json", "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("mocks", "fit", "words", "mutate"): ap.add_argument("--" + k, action="store_true")
    a = ap.parse_args()
    if a.mocks: do_mocks()
    if a.fit: do_fit()
    if a.words: do_words()
    if a.mutate: do_mutate()
