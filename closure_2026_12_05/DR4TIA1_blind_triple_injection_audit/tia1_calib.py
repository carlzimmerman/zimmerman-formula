#!/usr/bin/env python3
"""DR4TIA1 P-DR4 calibration (criteria section 3) and gate G0c. NON-VELOCITY: only the RUWE / ipd / NSS-stage rates are read.
The copy's frozen_cuts on the real stage A and the SF1 stage F (the registered build's inputs, read only) must reproduce the
registered flow through RUWE (13,141; 9,963). The pairs that reach cut 7 then get companion draws (DR4TR1 central shapes,
fraction scale sf) through this lane's detector terms (tia1_lib.star_state: H4's RUWE model), and sf_DR4 is the scale at which
the model's RUWE-cut removal rate equals DR4's 3,178 / 13,141. ipd and NSS-stage rates are printed as checks (not fitted).
  caffeinate -i nice -n 17 python3 -I -B tia1_calib.py
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time
import numpy as np
import tia1_lib as L

GRID = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0]
NDRAW = 8
TARGET = 3178 / 13141
SEED = 20261205600


def main():
    t0 = time.time()
    out = []

    def P(s=""):
        print(s, flush=True); out.append(s)
    P("DR4TIA1 P-DR4 calibration and G0c. " + L.HDR)
    A = np.load(os.path.join(L.EXT, "stage_A.npz"))
    cols = ("source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error",
            "phot_g_mean_mag", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error")
    S = {c: A[c] for c in cols}
    del A
    S["non_single_star"] = np.zeros(len(S["source_id"]), np.int8)
    F = np.load(os.path.join(L.SF1, "stage_F.npz"))
    a, b, R = F["a"], F["b"], F["R"]
    third = np.zeros(len(a), bool)
    _, flow, _ = L.B.frozen_cuts(S, a, b, R, {"third": third})
    d = dict(flow)
    g0c = "PASS" if (d["2<s<30 kAU"] == 13141 and d["RUWE<1.4 both"] == 9963) else "FAIL"
    P(f"G0c: copy frozen_cuts on real stage A / SF1 stage F: reach cut 7 {d['2<s<30 kAU']}, after RUWE {d['RUWE<1.4 both']} "
      f"(registered 13,141 / 9,963): {g0c}")
    # the pairs reaching cut 7: neutralise every later cut except mass range (which removes 6 at its own stage in the real flow)
    Sn = dict(S)
    Sn["ruwe"] = np.zeros_like(S["ruwe"]); Sn["ipd_frac_multi_peak"] = np.zeros_like(S["ipd_frac_multi_peak"])
    Sn["radial_velocity"] = np.full(len(S["source_id"]), np.nan)
    keep7, _, table = L.B.frozen_cuts(Sn, a, b, np.zeros(len(a)), {"third": third})
    idx = np.flatnonzero(keep7)
    ru = np.maximum(S["ruwe"][a[idx]], S["ruwe"][b[idx]])
    own_rate = float(np.mean(ru >= 1.4))
    P(f"calibration set: {len(idx)} pairs (cuts 1-6 and mass range; 13,141 reach cut 7 in the registered flow); its own real "
      f"RUWE-cut rate {own_rate:.4f} (registered 3,178 / 13,141 = {TARGET:.4f}, the frozen target)")
    M1, M2 = table["M1_msun"][idx], table["M2_msun"][idx]
    G1, G2 = S["phot_g_mean_mag"][a[idx]].astype(float), S["phot_g_mean_mag"][b[idx]].astype(float)
    dd, sau = table["d_pc"][idx], table["sep_kAU"][idx] * 1e3
    # real checks for the model's ipd / NSS-stage rates (sequential, registered flow): ipd 141 / 9,963; NSS 592 / 9,543
    real_ipd, real_nss = 141 / 9963, 592 / 9543
    mod = L.model()
    rows = []
    for gi, sf in enumerate(GRID):
        rr = []
        for k in range(NDRAW):
            rng = np.random.default_rng([SEED, gi, k])
            pop = L.T.pop_of("C"); pop["sf"] = sf
            r1 = L.star_state(M1, G1, dd, sau, rng, pop)
            r2 = L.star_state(M2, G2, dd, sau, rng, pop)
            z = rng.standard_normal((2, len(idx)))
            ruwe1 = np.sqrt(mod.ruwe0(G1 + r1["dG"], z[0]) ** 2 + r1["exc"])
            ruwe2 = np.sqrt(mod.ruwe0(G2 + r2["dG"], z[1]) ** 2 + r2["exc"])
            f7 = (ruwe1 >= 1.4) | (ruwe2 >= 1.4)
            f8 = (r1["ipd"] | r2["ipd"]) & ~f7
            nss = ((r1["exc"] > L._MOD["D_any"]) | (r2["exc"] > L._MOD["D_any"])) & ~f7 & ~f8
            rr.append((f7.mean(), f8.sum() / max((~f7).sum(), 1), nss.sum() / max((~f7 & ~f8).sum(), 1),
                       float(np.mean(r1["has"] | r2["has"]))))
        m = np.mean(rr, 0)
        rows.append(dict(sf=sf, ruwe_rate=float(m[0]), ipd_rate=float(m[1]), nss_rate=float(m[2]), pairs_with_companion=float(m[3]),
                         sd_ruwe=float(np.std([x[0] for x in rr], ddof=1))))
        P(f"  sf {sf:.2f}: model RUWE-cut rate {m[0]:.4f} (sd {rows[-1]['sd_ruwe']:.4f}); ipd-stage {m[1]:.4f} (DR4 {real_ipd:.4f}); "
          f"NSS-stage {m[2]:.4f} (DR4 {real_nss:.4f}); pairs holding a companion {m[3]:.3f}")
    x = np.array([r["sf"] for r in rows]); y = np.array([r["ruwe_rate"] for r in rows])
    # frozen rule (target 0.2418), then D2's target (RUWE rate among pairs whose two stars have a RUWE)
    def interp(target):
        if y.max() < target:
            return 4.0, "target not reached on the grid: 4"
        if y.min() > target:
            return 0.5, "model above the target at the grid's lowest point: 0.5"
        j = int(np.flatnonzero(y >= target)[0])
        return float(x[j - 1] + (target - y[j - 1]) * (x[j] - x[j - 1]) / (y[j] - y[j - 1])), f"between sf {x[j - 1]} and {x[j]}"
    fin = np.isfinite(S["ruwe"][a[idx]]) & np.isfinite(S["ruwe"][b[idx]])
    target_d2 = float(np.mean(ru[fin] >= 1.4))
    sf_frozen, how_frozen = interp(TARGET)
    P(f"pairs with a star lacking RUWE: {int((~fin).sum())} of {len(idx)}; D2 target (RUWE rate among the {int(fin.sum())} with both): "
      f"{int((ru[fin] >= 1.4).sum())} / {int(fin.sum())} = {target_d2:.4f}")
    P(f"frozen-rule sf (target {TARGET:.4f}) = {sf_frozen:.4f} ({how_frozen}); carried by T2 (sf 2.00), D2")
    TARGET_USED = target_d2
    if y.max() < TARGET_USED:
        sf_dr4, how = 4.0, "target not reached on the grid: sf_DR4 = 4 (criteria)"
    elif y.min() > TARGET_USED:
        sf_dr4, how = 0.5, "model above the target at the grid's lowest point: sf_DR4 = 0.5 (stated)"
    else:
        j = int(np.flatnonzero(y >= TARGET_USED)[0])
        sf_dr4 = float(x[j - 1] + (TARGET_USED - y[j - 1]) * (x[j] - x[j - 1]) / (y[j] - y[j - 1]))
        how = f"D2 target {TARGET_USED:.4f}, linear interpolation between sf {x[j - 1]} and {x[j]}"
    P(f"sf_DR4 = {sf_dr4:.4f} ({how}). Shapes: DR4TR1 central (periods, q, e not on disk for these stars; INVENTORY.md).")
    P(f"done ({time.time() - t0:.0f} s). " + L.HDR)
    L.jdump(dict(g0c=g0c, flow_real_copy=flow, calib_set=len(idx), own_rate=own_rate, target=TARGET, grid=rows, sf_dr4=sf_dr4,
                 how=how, target_d2=target_d2, sf_frozen_rule=sf_frozen, n_missing_ruwe=int((~fin).sum()),
                 real_veto_share_frozen=0.3201, real_veto_share_d2=1 - (1 - target_d2) * (9822 / 9963) * (9543 / 9816) * (8951 / 9543) * (8932 / 8951)), os.path.join(L.HERE, "tia1_calib.json"))
    open(os.path.join(L.HERE, "tia1_calib.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
