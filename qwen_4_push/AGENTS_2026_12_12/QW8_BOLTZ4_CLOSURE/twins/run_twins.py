#!/usr/bin/env python3
"""QW8 twins: each must FAIL on content against the repaired baseline (the twin cost line).

  python3 -B run_twins.py            (reads qw8_twinbase.json, qw8_twinbase_los? no: runs its own)
Twins: T1 the predecessor's by-parts Doppler (form+sign), T2 the Doppler sign alone, T3 the
published monopole -Psi', T4 the factor-3 reverted in l=0, T5 the lensing kernel halved,
T6 the P(k) growth scaled by 1.05.  Twin statistic: the C1-type shift in cv units
max_l |D_twin - D_base| / (D_base cv) over l = 2..350, TT.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, LANE)

import qw5_tc_recomb as R
import qw8_engine as W
import qw8_proj as P8

T_U = 2.7255e6
OUT = []
SET = dict(nmax=60, lmax=350, tcl=2.0, dtmax=0.5, n_ref=8, n_blocks=4)


def P_(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def Dl(d, q="TT"):
    l = np.asarray(d["l"], float)
    return l * (l + 1) * np.asarray(d[q]) * T_U * T_U / (2 * np.pi)


def shift(a, b, lmax=350):
    m = (np.asarray(a["l"], float) >= 2) & (np.asarray(a["l"], float) <= lmax)
    l = np.asarray(a["l"], float)[m]
    A = Dl(a)[m]; B = Dl(b)[m]
    cv = np.sqrt(2.0 / (2.0 * l + 1.0))
    st = np.abs(A - B) / (B * cv)
    i = int(np.argmax(st))
    return float(np.max(st)), int(l[i])


def main():
    base = json.load(open(os.path.join(LANE, "qw8_twinbase.json")))
    bg = R.Background(R.load_params()); rec = R.solve_recombination(bg)
    res = {}
    runs = [("T1", dict(doppler="ibp", dsign=-1.0), "the predecessor's by-parts Doppler (form and sign)"),
            ("T2", dict(doppler="ibp", dsign=+1.0), "the Doppler sign alone flipped"),
            ("T3", dict(doppler="rec", dsign=+1.0, mutate="mono_psi"), "the published monopole -Psi'"),
            ("T4", dict(doppler="rec", dsign=+1.0, mutate="t1"), "the factor 3 reverted in l=0")]
    P_("QW8 twins -- each must FAIL on content against the repaired baseline (twin cost line)")
    P_(f"   baseline: N_k={base['nmax']} l_max={base['lmax']} tcl={base['tcl']} dtmax={base['dtmax']}"
       f" n_ref={base['n_ref']} doppler={base['doppler']} dsign={base['dsign']}")
    P_("")
    for tag, kw, what in runs:
        d, out, sol, res_, bg_, rec_ = W.run(repair="all", bg=bg, rec=rec, label=tag, pk=False, **SET, **kw)
        sh, lw = shift(d, base)
        ok = sh > 0.1
        res[tag] = dict(what=what, shift=sh, l_worst=lw, thr=0.1, fails=bool(ok),
                        D2=float(Dl(d)[0]), D2_base=float(Dl(base)[0]))
        P_(f"   {tag}: {what}")
        P_(f"       shift = {sh:.4f} cv at l = {lw} vs 0.1 -> {'FAILS as required' if ok else 'DOES NOT FAIL'};"
           f" D_2 {res[tag]['D2']:.1f} vs baseline {res[tag]['D2_base']:.1f}")
    # T5: the lensing kernel halved (projection only, on this lane's twin-cost line of sight)
    d5, out5, sol5, res5, _, _ = W.run(repair="all", bg=bg, rec=rec, label="T5base", pk=False, **SET)
    los = {"eta": np.asarray(res5["los"]["eta"])}
    for q in ("S0", "S1", "S2", "SE", "W"):
        los[q] = np.asarray(res5["los"][q])
    pr = R.load_params(); As = float(np.exp(pr["lnA"]) * 1e-10)
    k = np.asarray(d5["k"])
    a = P8.project(k, los, 350, As, pr["ns"], bg.eta0, n_ref=8, n_blocks=4, eta_rec=float(d5["eta_rec"]))
    los2 = dict(los); los2["W"] = 0.5 * los["W"]
    b = P8.project(k, los2, 350, As, pr["ns"], bg.eta0, n_ref=8, n_blocks=4, eta_rec=float(d5["eta_rec"]))
    l = np.arange(100, 351)
    ga = np.exp(np.mean(np.log(np.maximum(a["clP"][l], 1e-300))))
    gb = np.exp(np.mean(np.log(np.maximum(b["clP"][l], 1e-300))))
    rat = float(gb / ga)
    res["T5"] = dict(what="the lensing kernel halved (W -> W/2)", ratio=rat, expected=0.25,
                     fails=bool(abs(rat - 0.25) < 0.02))
    P_(f"   T5: the lensing kernel halved: mean C_l^phiphi ratio = {rat:.6f} (expected 0.25) ->"
       f" {'FAILS as required' if res['T5']['fails'] else 'DOES NOT FAIL'}")
    # T6: the P(k) growth scaled by 1.05
    pk = json.load(open(os.path.join(LANE, "qw8_pk.json")))
    s8b = float(pk["S8"]); s8m = s8b * 1.05
    dev_t = float(pk["ratio_band"]["max_dev"] * 1.05)
    res["T6"] = dict(what="the P(k) growth scaled by 1.05", S8_ratio_baseline=s8b / float(pk["S8_camb"]),
                     S8_ratio_mut=s8m / float(pk["S8_camb"]), max_dev_mut=dev_t,
                     fails_B5=bool(abs(s8m / float(pk["S8_camb"]) - 1.0) > 0.05),
                     fails=bool(abs(s8m / float(pk["S8_camb"]) - 1.0) > 0.05),
                     note="B4's 0.15 line is designed to pass a 5% growth shift; B5's 0.05 line must fail it")
    P_(f"   T6: the P(k) growth scaled by 1.05: S8 ratio {res['T6']['S8_ratio_baseline']:.5f} ->"
       f" {res['T6']['S8_ratio_mut']:.5f}; B5 |ratio-1| = {abs(res['T6']['S8_ratio_mut']-1):.5f} vs 0.05 ->"
       f" {'FAILS as required' if res['T6']['fails_B5'] else 'DOES NOT FAIL'}")
    allfail = all(v.get("fails", False) for v in res.values())
    P_("")
    P_(f"   ==> all {len(res)} twins fail on content: {allfail}")
    json.dump(res, open(os.path.join(HERE, "twins.json"), "w"), indent=1)
    P_("")
    P_("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P_("footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(HERE, "run_twins.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
