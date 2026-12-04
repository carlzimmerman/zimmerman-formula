#!/usr/bin/env python3
"""KLP1 calibration K1, K2, K3-prep and tool checks (FROZEN_CRITERIA sections 3 and 5). Runs before any optimum is computed.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B klp1_calibrate.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import klp1_core as C  # noqa: E402
import klp1_pipe as PP  # noqa: E402

REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ENG = os.path.join(REPO, "closure_2026_12_03/ARA7_mutation_search_two_readings/engine")
A5J = os.path.join(REPO, "closure_2026_12_03/ARA5_dr4_shape_test/ara5.json")
OUT = []
TWIN = os.environ.get("KLP1_TWIN", "")


def P(s=""):
    print(s, flush=True); OUT.append(s)


FIT = ["nu_RAR", "mu_2", "mu_4", "mu_10", "beta_2.5"]
TEST = ["simple", "mu_exp", "mu_3", "mu_5"]


def tabled():
    g1, gv = {}, {}
    for f in sorted(glob.glob(os.path.join(ENG, "ara7_kernel_only_*.json"))):
        for r in json.load(open(f)):
            if r["coupling"] == "QUMOND":
                g1[r["kernel"]] = dict(zip(C.FOOT, r["G1_overPark"]))
                gv[r["kernel"]] = {ft: r["gamma_ara5"][ft][0] for ft in C.FOOT}
    a5 = json.load(open(A5J))["pipeline"]
    gv["nu_RAR"] = {ft: a5[ft]["M1_ArmA"]["gamma_inf"] for ft in C.FOOT}
    g1["nu_RAR"] = {"canonical": 2.4645e-26 / C.PARK}     # ARA7 calibration T2 (canonical only)
    return g1, gv


def main():
    t0 = time.time()
    P("KLP1 calibration (before any optimum). Scope: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by spot check only.")
    g1t, gvt = tabled()
    res = dict(K1={}, K2={}, tool={})
    # ---- tool check T1: copied q_kt7 vs tabled ratios
    ok_t1 = True
    for k, d in g1t.items():
        for f, v in d.items():
            nm = C.NM1[k]; a0 = C.A0_ENG_SUN[f]
            q = abs(C.q_kt7(nm, C.yNe_of(nm, C.GEXT / a0))) * C.q2_factor(a0) / C.PARK
            ok = abs(q / v - 1) < 1e-3; ok_t1 &= ok
            P(f"  T1 [{'PASS' if ok else 'FAIL'}] copied q_kt7 {k:8s} {f:9s} {q:.5g} x Park vs tabled {v:.5g}")
    res["tool"]["T1"] = ok_t1
    # ---- K1
    for pd in (16, 32):
        G = C.Grid(per_dex=pd); SQ = C.SunQuad()
        for f in C.FOOT:
            a0 = C.A0_ENG_SUN[f]; et = C.GEXT / a0; rows = {}
            for k in ["nu_RAR", "mu_2", "mu_3", "mu_4", "mu_5", "mu_10", "mu_exp"]:
                nm = C.NM1[k]; y = C.yNe_of(nm, et)
                qe = abs(C.q_kt7(nm, y)); qs = abs(C.resp_q_swap(G, y) @ G.nodes_of(nm))          # D3
                if TWIN == "K1":
                    qs *= 1.05
                rows[k] = dict(engine=qe * C.q2_factor(a0), superposed=qs * C.q2_factor(a0), rel=qs / qe - 1, ok=abs(qs / qe - 1) < 0.02)
                P(f"  K1 grid {pd}/dex {f:9s} {k:7s} engine {rows[k]['engine']:.4e}  superposed {rows[k]['superposed']:.4e}  rel {rows[k]['rel']:+.4f} {'ok' if rows[k]['ok'] else 'MISS'}")
            res["K1"][f"{pd}_{f}"] = rows
    k1 = all(res["K1"][f"16_{f}"]["nu_RAR"]["ok"] and sum(res["K1"][f"16_{f}"][k]["ok"] for k in ["mu_2", "mu_3", "mu_4", "mu_5", "mu_10", "mu_exp"]) >= 4 for f in C.FOOT)
    res["K1_pass"] = bool(k1)
    P(f"K1 {'PASS' if k1 else 'FAIL'} (LP grid 16 per dex: nu_RAR and >= 4 of six within 2 %, both footings)")
    # ---- tool check T2 and engine gamma_v for simple
    G = C.Grid()
    ok_t2 = True; gv = {}
    for k in C.KNAMES:
        nu = (lambda nm: (lambda y: 1.0 + nm(y)))(C.NM1[k])
        gv[k] = {}
        for f in C.FOOT:
            g, sp, each = PP.gamma_v(nu, f)
            gv[k][f] = g
            if k in gvt:
                ok = abs(g - gvt[k][f]) <= 1e-4; ok_t2 &= ok
                P(f"  T2 [{'PASS' if ok else 'FAIL'}] copied pipeline {k:8s} {f:9s} gamma_v {g:.4f} vs tabled {gvt[k][f]:.4f}")
            else:
                P(f"  T2 [new ] copied pipeline {k:8s} {f:9s} gamma_v {g:.4f} (no engine row; the copy's value is used)")
    res["tool"]["T2"] = ok_t2
    eng = {k: (gvt[k] if k in gvt else gv[k]) for k in C.KNAMES}
    test = TEST if ok_t2 else [k for k in TEST if k in gvt]
    # ---- K2: proxy and map
    res["K2"] = {}
    k2 = True
    for f in C.FOOT:
        x, deep, anc = PP.pairs(f)
        yNe_cache = {}
        Pv = {}
        for k in C.KNAMES:
            nm = C.NM1[k]; y = C.yNe_of(nm, C.eta(f))
            if "pv" not in yNe_cache.get(y, {}):
                pv = C.resp_ratio_band(G, y, x[deep]) - C.resp_ratio_band(G, y, x[anc])          # D3
                yNe_cache[y] = dict(pv=pv)
            Pv[k] = float(yNe_cache[y]["pv"] @ G.nodes_of(nm))
        X = np.array([Pv[k] for k in FIT]); Y = np.array([eng[k][f] for k in FIT])
        beta, alpha = np.polyfit(X, Y, 1)
        if TWIN == "K2":
            beta *= 0.5
        pred = {k: alpha + beta * Pv[k] for k in C.KNAMES}
        tests = {k: dict(pred=pred[k], engine=eng[k][f], diff=pred[k] - eng[k][f], ok=abs(pred[k] - eng[k][f]) <= 0.015) for k in test}
        rank_ok = True; bad = []
        for i, a in enumerate(C.KNAMES):
            for b in C.KNAMES[i + 1:]:
                de = eng[a][f] - eng[b][f]
                if abs(de) > 0.005 and np.sign(pred[a] - pred[b]) != np.sign(de):
                    rank_ok = False; bad.append((a, b))
        okf = all(t["ok"] for t in tests.values()) and rank_ok and beta > 0
        k2 &= okf
        res["K2"][f] = dict(alpha=alpha, beta=beta, proxy=Pv, pred=pred, engine={k: eng[k][f] for k in C.KNAMES}, tests=tests,
                            rank_ok=rank_ok, rank_bad=bad, ok=okf)
        P(f"  K2 {f}: map gamma_v = {alpha:.5f} + {beta:.5f} P (fit {FIT})")
        for k in C.KNAMES:
            tag = "FIT " if k in FIT else ("TEST" if k in test else "    ")
            extra = f"  diff {pred[k] - eng[k][f]:+.4f}" + (" ok" if abs(pred[k] - eng[k][f]) <= 0.015 else " MISS") if k in test else ""
            P(f"     {tag} {k:8s} P {Pv[k]:+.5f}  mapped {pred[k]:.4f}  engine {eng[k][f]:.4f}{extra}")
        P(f"     rank order (pairs differing by > 0.005): {'kept' if rank_ok else 'BROKEN ' + str(bad)}")
    res["K2_pass"] = bool(k2)
    P(f"K2 {'PASS' if k2 else 'FAIL'}")
    res["twin"] = TWIN
    P(f"calibration wall {time.time() - t0:.0f} s")
    tag = f"_TWIN_{TWIN}" if TWIN else ""
    json.dump(res, open(os.path.join(HERE, f"klp1_calibration{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"klp1_calibration{tag}.out"), "w").write("\n".join(OUT) + "\n")
    return 0 if (k1 and k2) else 1


if __name__ == "__main__":
    sys.exit(main())
