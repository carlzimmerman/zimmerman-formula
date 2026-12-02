#!/usr/bin/env python3
"""XR item 5, part B -- one-field AQUAL external-field quadrupole Q2 with an independent
cylindrical (R, z) finite-volume solver and a Kacanov/Picard nonlinear scheme (xr5_cyl.py).

Stages (python3 xr5b_aqual_q2.py STAGE):
  validate : Newton (mu = 1) gives zero; QUMOND-mode solve vs the closed QUMOND quadrature of part A
             (record value 0.2748 a0/r_M at g_e/a0 = 2.479 canonical); AQUAL residual recomputed by an
             independent routine; extraction E1 (Green quadrature) vs E2 (harmonic fit).
  twin     : the planted bug (sign of the source flipped inside the linear assembly) must be caught.
  converge : resolution (NR = 60..480 at Rout = 50), outer radius (Rout = 25..200 at fixed near-origin
             spacing) and grid-scale c, at the primary canonical field.
  produce  : the six claimed cases (canonical / alt a0; g_e = 1.778e-10, 2.078e-10, 2.32e-10 m/s^2),
             Richardson-extrapolated in resolution, converted to SI: Q2 = 1.5 Q_zz a0/r_M,
             r_M = sqrt(GM/a0), GM = 6.67430e-11 * 1.98892e30; ratio to 5.2e-27 s^-2.
"""
import json
import sys
import time
import numpy as np
from xr5_cyl import Grid, Problem

HERE = __file__.rsplit("/", 1)[0]
GM = 6.67430e-11 * 1.98892e30
A0 = {"canonical": 9.36032483e-11, "alt": 1.13120354e-10}   # xr1_a0.out
FIELDS = {"p": 1.778e-10, "a": 2.078e-10, "t": 2.32e-10}
CEIL = 5.2e-27
CLAIM_Q2 = {("canonical", "p"): 3.19e-26, ("canonical", "a"): 3.63e-26, ("canonical", "t"): 3.96e-26,
            ("alt", "p"): 3.58e-26, ("alt", "a"): 4.12e-26, ("alt", "t"): 4.52e-26}
CLAIM_X = {("canonical", "p"): 6.13, ("canonical", "a"): 6.98, ("canonical", "t"): 7.61,
           ("alt", "p"): 6.89, ("alt", "a"): 7.92, ("alt", "t"): 8.69}
CLAIM_QZZ = {("canonical", "p"): 0.2705, ("canonical", "a"): 0.3078, ("canonical", "t"): 0.3355,
             ("alt", "p"): 0.2289, ("alt", "a"): 0.2628, ("alt", "t"): 0.2885}
QUMOND_QUAD = None   # filled from part A's json
RFIT = (0.03, 0.05, 0.08)   # harmonic region: 1 - mu < 1e-7 needs r < ~0.06 r_M (see xr5b_validate.out)


def load_qumond():
    with open(f"{HERE}/xr5a_qumond_quadrature.json") as f:
        d = json.load(f)
    return d["qumond_at_six_fields"]


def run(NR, Rout, eta, model="aqual", c=0.25, twin=False, verbose=False):
    t0 = time.time()
    g = Grid(NR, Rout, c)
    P = Problem(g, eta, model, twin_sign=twin)
    psi, info = P.solve(verbose=verbose)
    _, rn = P.residual(psi)
    out = dict(NR=NR, NZ=2 * NR, Rout=Rout, c=c, eta=eta, model=model, twin=twin,
               iterations=info.get("iterations"), seconds=round(time.time() - t0, 1),
               max_rel_residual=float(np.max(np.abs(rn))),
               qzz_green=float(P.qzz_green(psi)))
    for rf in RFIT:
        q, n = P.qzz_fit(psi, rf)
        out[f"qzz_fit_{rf}"] = float(q)
        out[f"nfit_{rf}"] = n
    out["h_origin"] = float(g.Rf[1])
    return out


def fmt(o):
    return (f"NR={o['NR']:4d} Rout={o['Rout']:6.1f} c={o['c']:.3f} h0={o['h_origin']:.4f} it={o['iterations']:>3}"
            f" t={o['seconds']:6.1f}s  res={o['max_rel_residual']:.1e}  E1(Green)={o['qzz_green']:+.6f}"
            + "".join(f"  E2(r<{rf})={o[f'qzz_fit_{rf}']:+.6f}" for rf in RFIT))


def rich(a, b):
    """second-order Richardson from h (a) and h/2 (b)."""
    return b + (b - a) / 3


def stage_validate():
    qq = load_qumond()
    res, checks = {}, {}
    eta_t = FIELDS["t"] / A0["canonical"]
    ref = qq[f"canonical_{FIELDS['t']:.3e}"]["qzz_qumond"]
    print(f"eta (canonical, g_e = 2.32e-10) = {eta_t:.5f};  QUMOND quadrature (part A) Q_zz = {ref:.6f}")
    for NR in (120, 240):
        for model in ("newton", "qumond", "aqual"):
            o = run(NR, 50.0, eta_t, model)
            res[f"{model}_{NR}"] = o
            print(f"{model:7s} " + fmt(o), flush=True)
    n = res["newton_240"]
    checks["V1_newton_zero"] = abs(n["qzz_green"]) < 1e-12 and all(abs(n[f"qzz_fit_{rf}"]) < 1e-9 for rf in RFIT)
    q1, q2 = res["qumond_120"], res["qumond_240"]
    rq = rich(q1["qzz_fit_0.05"], q2["qzz_fit_0.05"])
    rg = rich(q1["qzz_green"], q2["qzz_green"])
    print(f"QUMOND-mode solve, Richardson: E2 = {rq:+.6f}, E1 = {rg:+.6f};  quadrature {ref:+.6f};  record 0.2748")
    checks["V2_qumond_solver_matches_quadrature"] = abs(rq - ref) < 2e-4 and abs(rg - ref) < 2e-4
    checks["V3_qumond_matches_record_0p2748"] = abs(abs(rq) - 0.2748) < 1e-3
    a2 = res["aqual_240"]
    checks["V4_aqual_residual_small"] = a2["max_rel_residual"] < 1e-7
    checks["V5_E1_E2_agree"] = abs(a2["qzz_green"] - a2["qzz_fit_0.05"]) < 0.003 * abs(a2["qzz_fit_0.05"])
    for k, v in checks.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    return dict(runs=res, qumond_quadrature=ref, qumond_rich_E2=rq, qumond_rich_E1=rg,
                checks={k: bool(v) for k, v in checks.items()})


def stage_twin():
    qq = load_qumond()
    eta_t = FIELDS["t"] / A0["canonical"]
    ref = qq[f"canonical_{FIELDS['t']:.3e}"]["qzz_qumond"]
    res, caught = {}, {}
    for model in ("qumond", "aqual"):
        o = run(240, 50.0, eta_t, model, twin=True)
        res[model] = o
        print(f"TWIN {model:7s} " + fmt(o), flush=True)
    # the same validations as stage 'validate'
    caught["T1_qumond_mode_misses_quadrature"] = abs(res["qumond"]["qzz_fit_0.05"] - ref) > 1e-2
    caught["T2_aqual_true_residual_large"] = res["aqual"]["max_rel_residual"] > 1e-4
    caught["T3_qumond_true_residual_large"] = res["qumond"]["max_rel_residual"] > 1e-4
    caught["T4_E1_E2_disagree"] = all(abs(res[m]["qzz_green"] - res[m]["qzz_fit_0.05"]) > 0.01 for m in res)
    for k, v in caught.items():
        print(f"{k}: {'CAUGHT' if v else 'NOT CAUGHT'}")
    return dict(runs=res, qumond_quadrature=ref, caught={k: bool(v) for k, v in caught.items()})


def stage_converge():
    eta = FIELDS["p"] / A0["canonical"]
    res = {"resolution": [], "outer": [], "c_scale": []}
    print(f"primary canonical field: eta = {eta:.5f}")
    print("-- resolution at Rout = 50, c = 0.25")
    for NR in (60, 120, 240, 480):
        o = run(NR, 50.0, eta)
        res["resolution"].append(o)
        print(fmt(o), flush=True)
    r = res["resolution"]
    for key in ("qzz_green", "qzz_fit_0.05"):
        print(f"   Richardson {key}: " + ", ".join(f"{rich(r[i][key], r[i+1][key]):+.6f}" for i in range(3)))
    print("-- outer radius at fixed near-origin spacing (NR scaled with asinh(Rout/c)), c = 0.25")
    xi50 = np.arcsinh(50 / 0.25)
    for Rout in (25.0, 50.0, 100.0, 200.0):
        NR = int(round(240 * np.arcsinh(Rout / 0.25) / xi50))
        o = run(NR, Rout, eta)
        res["outer"].append(o)
        print(fmt(o), flush=True)
    print("-- grid scale c at Rout = 50, NR = 240")
    for c in (0.15, 0.25, 0.4):
        o = run(240, 50.0, eta, c=c)
        res["c_scale"].append(o)
        print(fmt(o), flush=True)
    return res


def stage_produce():
    qq = load_qumond()
    out = {}
    for foot, a0 in A0.items():
        rM = np.sqrt(GM / a0)
        unit = a0 / rM
        for tag, ge in FIELDS.items():
            eta = ge / a0
            o1 = run(240, 100.0, eta)
            o2 = run(480, 100.0, eta)
            qe2 = rich(o1["qzz_fit_0.05"], o2["qzz_fit_0.05"])
            qe1 = rich(o1["qzz_green"], o2["qzz_green"])
            q = 0.5 * (qe1 + qe2)
            spread = abs(qe1 - qe2)
            Q2 = 1.5 * abs(q) * unit
            qm = qq[f"{foot}_{ge:.3e}"]["qzz_qumond"]
            key = (foot, tag)
            rec = dict(eta=eta, r_M=rM, unit_a0_over_rM=unit, run240=o1, run480=o2,
                       qzz_E1_rich=qe1, qzz_E2_rich=qe2, qzz=q, qzz_spread=spread,
                       Q2_SI=Q2, ratio_to_ceiling=Q2 / CEIL, qzz_qumond=qm, aqual_over_qumond=q / qm,
                       claim_Q2=CLAIM_Q2[key], claim_ratio=CLAIM_X[key], claim_qzz=CLAIM_QZZ[key],
                       rel_dev_Q2=Q2 / CLAIM_Q2[key] - 1)
            out[f"{foot}_{tag}"] = rec
            print(f"{foot:9s} g_e={ge:.3e} eta={eta:.4f}: " + fmt(o2), flush=True)
            print(f"      Richardson E1={qe1:+.5f} E2={qe2:+.5f} -> |Q_zz| = {abs(q):.4f} (claim {CLAIM_QZZ[key]})"
                  f"  |Q2| = {Q2:.3e} s^-2 (claim {CLAIM_Q2[key]:.2e})  = {Q2/CEIL:.2f}x 5.2e-27 (claim {CLAIM_X[key]})"
                  f"  AQUAL/QUMOND = {abs(q/qm):.3f}", flush=True)
    return out


if __name__ == "__main__":
    stage = sys.argv[1]
    fn = {"validate": stage_validate, "twin": stage_twin, "converge": stage_converge, "produce": stage_produce}[stage]
    t0 = time.time()
    result = fn()
    print(f"stage {stage} done in {time.time() - t0:.0f} s")
    with open(f"{HERE}/xr5b_{stage}.json", "w") as f:
        json.dump(result, f, indent=1, default=float)
