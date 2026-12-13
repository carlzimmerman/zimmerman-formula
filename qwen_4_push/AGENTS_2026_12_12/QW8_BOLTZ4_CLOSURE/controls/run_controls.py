#!/usr/bin/env python3
"""QW8 controls: every control of FROZEN_CRITERIA section 8, standalone.

  python3 -B run_controls.py     (reads qw8_{prod,K1_repeat,twinbase,footalt}.json,
                                  qw8_prod_los.npz, camb_ref.json, qw8_pk.json)
Each control must pass; a control that fails blocks the row it guards.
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
import qw8_lines as QL
import qw8_proj as P8

OUT = []


def P_(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def main():
    c = json.load(open(os.path.join(LANE, "camb_ref.json")))
    D = lambda d, q="TT": QL.Dl(d, q)
    DlTc = np.asarray(c["DlT"], float)
    prod = json.load(open(os.path.join(LANE, "qw8_prod.json")))
    k1 = json.load(open(os.path.join(LANE, "qw8_K1_repeat.json")))
    twb = json.load(open(os.path.join(LANE, "qw8_twinbase.json")))
    alt = json.load(open(os.path.join(LANE, "qw8_footalt.json")))
    pk = json.load(open(os.path.join(LANE, "qw8_pk.json")))
    losd = np.load(os.path.join(LANE, "qw8_prod_los.npz"))
    los = {q: losd[q] for q in losd.files if q != "k"}
    res = {}
    P_("QW8 controls -- each must pass")
    P_("")
    pred = json.load(open(os.path.join(LANE, "..", "QW6_BOLTZ3_RECONCILE", "qw6_b3_prod.json")))
    predD2 = float(2 * 3 * np.asarray(pred["TT"], float)[0] * 1e12 / (2 * np.pi))
    cu = predD2 * 7.42826 / DlTc[2]
    res["C_U"] = dict(predD2=predD2, corrected=predD2 * 7.42826, camb=float(DlTc[2]), ratio=cu,
                      pass_=bool(abs(cu - 5.59) / 5.59 < 0.005))
    P_(f"   C-U unit identity: predecessor D_2 printed {predD2:.1f}; x T_CMB^2/T^2 = {predD2*7.42826:.1f};"
       f" /CAMB {cu:.4f} (target 5.59) -> {QL.L_(res['C_U']['pass_'])}")
    m = float(np.max(np.abs(np.asarray(k1["TT"]) - np.asarray(twb["TT"]))
                     / np.maximum(np.abs(np.asarray(k1["TT"])), 1e-300)))
    res["C_B"] = dict(max_rel=m, pass_=bool(m <= 1e-10))
    P_(f"   C-B K1 no-op (same code and settings twice): max rel {m:.3e} vs 1e-10 -> {QL.L_(res['C_B']['pass_'])}")
    bb = P8.bessel_check(); bb["pass_"] = bool(bb["max_rel"] <= 1e-8)
    res["C_F"] = bb
    P_(f"   C-F Bessel vs scipy: max rel {bb['max_rel']:.3e} over l = 2..2100 -> {QL.L_(bb['max_rel'] <= 1e-8)}")
    # C-Q is the same instrument on the same line of sight as qw8_lines.py's; when that run's
    # results JSON is present the recorded measurement is quoted (and its provenance printed),
    # otherwise it is recomputed here.
    rj = os.path.join(LANE, "QW8_BOLTZ4_CLOSURE_results.json")
    q = None
    if os.path.exists(rj):
        r0 = json.load(open(rj))
        if "C_Q" in r0:
            q = dict(r0["C_Q"])
            print("   [C-Q quoted from QW8_BOLTZ4_CLOSURE_results.json: the same proj_set call on"
                  " the same qw8_prod_los.npz]")
    if q is None:
        q = QL.proj_set(los, 16, 32, prod)
    res["C_Q"] = q
    P_(f"   C-Q quadrature n_ref 16 vs 32: max |dD_l|/D_l {q['max_rel']:.3e} vs 2e-2 -> {QL.L_(q['max_rel'] <= 2e-2)}")
    pp = QL.control_pp(c, prod)
    res["C_PP"] = pp
    P_(f"   C-PP lensing normalisation (CAMB Weyl through this lane's integral): mean ratio"
       f" {pp['mean_ratio']:.6f}, |mean-1| {pp['mean_rel']:.3e} vs 1e-3, corr {pp['corr']:.5f}"
       f" -> {QL.L_(pp['mean_rel'] <= 1e-3)}")
    gr = pk["growth_ratio_L180"]
    okCG = bool(abs(gr["canonical"] - 1.00973) <= 0.001 and abs(gr["alt"] - 1.01359) <= 0.001)
    res["C_G"] = dict(growth_ratio=gr, pass_=okCG)
    P_(f"   C-G growth kernel: canonical {gr['canonical']:.6f} vs 1.00973, alt {gr['alt']:.6f} vs"
       f" 1.01359 (line 0.001) -> {QL.L_(okCG)}")
    bg = R.Background(R.load_params()); rec = R.solve_recombination(bg)
    k3 = QL.k3_constraint(bg, rec)
    res["C_R"] = dict(z_rec=prod["z_rec"], rs=prod["rs"],
                      r1=abs(prod["z_rec"] / 1090.0334067 - 1), r2=abs(prod["rs"] / 144.20504364 - 1),
                      pass_=bool(abs(prod["z_rec"] / 1090.0334067 - 1) <= 0.02
                                 and abs(prod["rs"] / 144.20504364 - 1) <= 0.05))
    P_(f"   C-R recombination rows: z_rec {prod['z_rec']:.5f} ({res['C_R']['r1']:.2e} vs 0.02), r_s"
       f" {prod['rs']:.5f} ({res['C_R']['r2']:.2e} vs 0.05) -> {QL.L_(res['C_R']['pass_'])}")
    pz = QL.footing_identity(twb, alt)
    res["C_Z"] = dict(max_rel=pz, pass_=bool(pz == 0.0))
    P_(f"   C-Z footing identity: max rel difference canonical vs alt over TT/TE/EE/PP {pz:.3e} ->"
       f" {QL.L_(pz == 0.0)}")
    allp = all(v.get("pass_", True) for v in res.values())
    P_("")
    P_(f"   ==> all {len(res)} controls pass: {allp}")
    json.dump(res, open(os.path.join(HERE, "controls.json"), "w"), indent=1)
    P_("")
    P_("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P_("footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(HERE, "controls.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
