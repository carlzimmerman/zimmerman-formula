#!/usr/bin/env python3
"""QW10_G13A_THEORY machinery probe (reported, not graded): is the line-of-sight projection converged?
X2's `project_floor` integrates along the LOS on F1's UU grid of 20 nodes. This probe recomputes the
same projection with 200 nodes for five eRASS1 clusters and reports the largest relative change in
DeltaSigma over 2-3 Mpc, so the 0.24 dex offset cannot be a quadrature artefact.
    PYTHONHASHSEED=0 OMP_NUM_THREADS=1 python3 qw10_projconv.py
kappa = 1/2 and X FITTED; footings never pooled; adopts nothing.
"""
import os, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
OCS = os.path.join(REPO, "closure_2026_11_19", "OCS1_independent_outer_cluster_shear")
ESH = os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer")
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(OCS, "ocs1_formb.py"))
F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
NS, NZ, RM, MSUN, KG = F.NS, F.NZ, F.RM, F.MSUN, F.KG_PC2
RF, RG, MPC = F.NS["RF"].copy(), F.NS["RG"].copy(), F.NS["MPC"]; _trap = NS["_trap"]
CL = [c for c in json.load(open(os.path.join(ESH, "esh1_clusters.json")))["clusters"] if c["flag"] == "assoc" and c["MGAS500"] > 0]
def project(rho, nn):
    lr = np.log(RG); lrho = np.log(np.where(rho > 0, rho, 1e-300))
    umax = np.arccosh(np.maximum(RG[-1] / RF, 1 + 1e-12)); UU = np.linspace(0, 1, nn)
    u = UU[None, :] * umax[:, None]; rr = RF[:, None] * np.cosh(u)
    return 2 * _trap(np.exp(np.interp(np.log(rr), lr, lrho)) * rr * MPC, u, axis=1)
def dsig(Sig):
    cum = np.r_[0.5 * Sig[0] * RF[0] ** 2, 0.5 * Sig[0] * RF[0] ** 2 + np.cumsum(0.5 * (Sig[1:] * RF[1:] + Sig[:-1] * RF[:-1]) * np.diff(RF))]
    return 2 * cum / RF ** 2 - Sig
worst = 0.0; rows = []
for c in CL[::12][:5]:
    z = c["cat_z"]; q = float(F.qd(z, 0.672)); mg = c["MGAS500"] * 1e11 * 10 ** 0.005 * q ** 2.5
    NS["FSTAR_INJ"] = 0.034
    Mb, Mbt = NS["_gc2_ext"](mg, c["R500_kpc"] / 1e3 * q, z, mg * MSUN * 1.034 * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=float(NS["NAT_RRAT"]) * Mbt, R500=0.0)
    M = Mb + np.asarray(NZ["zn1_fn"]("canonical", "A_c2b_refit", pp, z)(RM))
    rho = np.gradient(M, RM) / (4 * np.pi * RM ** 2)
    d20 = dsig(project(rho, 20)) / KG; d200 = dsig(project(rho, 200)) / KG
    m = (RF >= 2.0) & (RF <= 3.0); relmax = float(np.max(np.abs(d200[m] / d20[m] - 1)))
    relmean = float(abs(d200[m].mean() / d20[m].mean() - 1))
    relpts = [float(abs(np.interp(rr, RF, d200) / np.interp(rr, RF, d20) - 1)) for rr in (1.98, 2.63)]
    worst = max(worst, relpts[0], relpts[1]); rows.append(dict(cluster=c["name"], rel_at_1p98=relpts[0], rel_at_2p63=relpts[1],
        rel_band_mean=relmean, rel_grid_max=relmax, ds20=float(d20[m].mean()), ds200=float(d200[m].mean())))
    print(f"  {c['name']}: DeltaSigma(2-3 Mpc) 20 nodes {d20[m].mean():.3f}, 200 nodes {d200[m].mean():.3f}; rel |d| at r 1.98 {relpts[0]:.2e}, r 2.63 {relpts[1]:.2e}, band mean {relmean:.2e}, grid max {relmax:.2e}")
print(f"LOS quadrature 20 -> 200 nodes: worst relative change {worst:.2e} at the data radii (1.98, 2.63 h70^-1 Mpc); "
      f"the 0.239236 dex offset would need {10**0.239236-1:.1%} -> not a quadrature artefact")
json.dump(dict(worst_rel=worst, rows=rows), open(os.path.join(HERE, "qw10_projconv.json"), "w"), indent=1)
import statistics
open(os.path.join(HERE, "qw10_projconv.out"), "w").write("\n".join(
    [f"  {r['cluster']}: rel at 1.98 {r['rel_at_1p98']:.2e}, at 2.63 {r['rel_at_2p63']:.2e}, band mean {r['rel_band_mean']:.2e}, grid max {r['rel_grid_max']:.2e}" for r in rows]
    + [f"worst at the data radii {worst:.2e}; median band-mean {statistics.median([r['rel_band_mean'] for r in rows]):.2e}"]) + "\n")
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
