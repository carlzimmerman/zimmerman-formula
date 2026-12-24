#!/usr/bin/env python3
"""WBM7, step 3: the new pairs with WBM2's repairs (rules: FROZEN_CRITERIA.md, 310b8acd01).
  python3 -B wbm7_data.py OUT      -> OUT/pairs7.npz (N = wide, cN = strong pull), wbm7_data.json with K1 and the counts for the orbit sizes
Prints no speed and no direction.  Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, os
import numpy as np
import wbm7_inventory as I
sys.path.insert(0, os.path.join(I.ROOT, "closure_2026_12_23/WBM2_every_repair_at_once")); sys.path.insert(0, os.path.join(I.ROOT, "closure_2026_12_23/WBM3_orbit_sizes_from_positions"))
import wbm2_data as D  # noqa: E402
import wbm3 as T3  # noqa: E402
W = D.W
GEO = ("sv", "sn", "dd", "b1", "G1", "G2", "d", "sep", "gN", "dz", "mg1", "mg2")


def close_table():
    """pairs of the finder at 0.5 to 2 thousand au, at least 2 arcsec apart, in the inventory's form."""
    Z = np.load(os.path.join(I.EXT, "stage_A.npz")); S = {k: Z[k] for k in I.STAR}; F = np.load(os.path.join(I.SH, "stage_F/stage_F.npz")); av = np.load(os.path.join(I.EXT, "AV_sfd98.npz"))["av"]
    a, b, th = F["a"], F["b"], F["th"]; q = th / S["parallax"][a]; m = (q > .5) & (q < 2) & (th >= 2); a, b, th = a[m], b[m], th[m]; T = dict(I.derived(S, a, b, th), R=F["R"][m])
    for n, k in (("1", a), ("2", b)):
        for f in I.STAR:
            T[f + n] = S[f][k]
        T["av" + n] = av[k]
    e = np.hypot(T["radial_velocity_error1"], T["radial_velocity_error2"]); T["rv_bad"] = np.isfinite(T["radial_velocity1"]) & np.isfinite(T["radial_velocity2"]) & (np.abs(T["radial_velocity1"] - T["radial_velocity2"]) > np.maximum(3 * e, 3 * T["vc"]))
    T["nss"] = I.nss_flags(T["source_id1"], T["source_id2"]); old = set()
    for s in D.CLOSE:
        old |= {tuple(sorted((int(r["source_id1"]), int(r["source_id2"])))) for r in csv.DictReader(open(D.CLOSE[s]))}
    T["used"] = np.array([tuple(sorted(x)) in old for x in zip(T["source_id1"].tolist(), T["source_id2"].tolist())]); return T


def main(out):
    cU, sU = W.load("U"); bi = {int(r["source_id"]): float(r["tentative_parallax_bias"]) for r in csv.DictReader(open(W.BIAS))}; bU = {n: np.array([bi[i] for i in cU["source_id" + n]]) for n in "12"}; Z, J = {}, {}
    P = np.load(os.path.join(I.SHARED, "pairs.npz")); worst = 0.0                                                            # K1
    for s in "UR":
        st = D.stars(s, P[s + "_main|source_id1"], P[s + "_main|source_id2"]); c = D.pairs(st, {n: P["%s_main|bias%s" % (s, n)] for n in "12"})
        worst = max([worst] + [float(np.max(np.abs(c[k] - P["%s_main|%s" % (s, k)]))) for k in ("sep_kAU", "v_perp_kms", "q", "M1_msun", "M2_msun", "d_pc")])
    J["K1"] = dict(largest_difference=worst, ok=bool(worst < 1e-6)); print("K1", J["K1"])
    M = dict(np.load(os.path.join(out, "master.npz")))
    for s, T in (("N", M), ("cN", close_table())):
        m = I.chosen(T); st = D.stars("R", T["source_id1"][m], T["source_id2"][m]); assert all(np.isfinite(st["bp_rp" + n]).all() for n in "12"); b = W.predicted(sU, bU, st, False); z0 = {n: np.zeros(int(m.sum())) for n in "12"}
        for name, bb, kw in (("main", b, {}), ("mass2", b, dict(mass=D.second_mass)), ("noplx", z0, {}), ("plain", b, dict(vector=False))):
            for k, v in D.pairs(st, bb, **kw).items():
                Z["%s_%s|%s" % (s, name, k)] = v
            for n in "12":
                Z["%s_%s|bias%s" % (s, name, n)] = bb[n]
        for k in GEO:
            Z["%s_geo|%s" % (s, k)] = T[k][m]
        c = {k: Z[s + "_main|" + k] for k in ("sep_kAU", "M1_msun", "M2_msun")}; g = I.wbp.G * (c["M1_msun"] + c["M2_msun"]) * I.wbp.MSUN / (c["sep_kAU"] * I.wbp.KAU) ** 2
        J[s] = dict(pairs=int(m.sum()), below_a0={f: int((g < a).sum()) for f, a in I.FOOT.items()}, median_offset=float(np.median(np.r_[b["1"], b["2"]])), with_radial_speed=float(np.mean(np.isfinite(st["radial_velocity1"]) | np.isfinite(st["radial_velocity2"]))),
                    median_mass=float(np.median(c["M1_msun"] + c["M2_msun"])), median_distance=float(np.median(T["d"][m])), G=np.percentile(np.maximum(T["G1"], T["G2"])[m], [5, 50, 95]).tolist(), reasons={"G above 17": int((np.maximum(T["G1"], T["G2"])[m] >= 17).sum()), "10 to 15 degrees": int((abs(T["b1"][m]) < 15).sum()), "beyond 500 pc": int((T["d"][m] > 500).sum()),
                    "old cuts, distances 8 pc apart": int((I.oldlike(T) & (T["dd"] >= 8))[m].sum()), "old cuts, error too large": int((I.oldlike(T) & (T["dd"] < 8))[m].sum())}); print(s, J[s])
    # counts for the orbit sizes: G above 17, no cut on the error of the speed; unrelated pairs from the shifted skies
    X = dict(np.load(os.path.join(out, "shifted.npz"))); pick = lambda T: I.chosen(T, 1e9) & (np.maximum(T["G1"], T["G2"]) >= 17); h = lambda T: np.histogram(T["sep"][pick(T)], T3.EDGE[:12])[0]; n, r = h(M), h(X) / 30.
    J["counts"] = [[int(a), float(a - b), float(b)] for a, b in zip(n, r)]; print("counts at 2 to 30 kAU", n.tolist(), "unrelated", r.round(1).tolist())
    np.savez(os.path.join(out, "pairs7.npz"), **Z); json.dump(J, open(os.path.join(I.HERE, "wbm7_data.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
