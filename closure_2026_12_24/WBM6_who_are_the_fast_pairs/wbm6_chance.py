#!/usr/bin/env python3
"""WBM6: how many pairs of the catalogue could be two strangers, or two members of a loose group, that pass every cut and look fast?
Every good star's neighbours at 60 to 200 (and 200 to 600) thousand au that would pass the cuts and look fast if they stood at 2 to 30 thousand au, scaled by area.
Motions are compared as vectors in space (WBM2's `motion`). Also, for every catalogue pair, the number of stars moving alike within 0.3 to 1 pc, and the builder's own chance number R.
  python3 -B wbm6_chance.py SHARED OUT     -> OUT/chance.npz, wbm6_chance.json
No speed of a catalogue pair is read. Not taken into account: the builder's cut on R itself and on groups of pairs, so the counts are upper limits. Information only."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "WBM2_every_repair_at_once"))
import wbm2_data as D  # noqa: E402
W, H, wbp, K = D.W, D.H, D.wbp, D.K; SHARE = .2
F = ("ra", "dec", "parallax", "pmra", "pmdec", "pmra_error", "pmdec_error", "parallax_error", "phot_g_mean_mag", "radial_velocity", "radial_velocity_error")
unit = lambda a, d: np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1)


def near(T, U, d, i, ring, chunk=20000):
    """index pairs (i, j) with projected distance in the ring (thousand au)."""
    A, B = [], []
    for z in np.array_split(i, max(1, len(i) // chunk)):
        r = 2 * np.sin(ring[1] * 1e3 / d[z] / 206264.806 / 2); q = T.query_ball_point(U[z], r, workers=3, return_sorted=False); n = np.array([len(x) for x in q]); a = np.repeat(z, n); b = np.concatenate([np.asarray(x, int) for x in q]) if n.sum() else np.zeros(0, int)
        k = np.linalg.norm(U[a] - U[b], axis=1) * 206264.806 * d[a] / 1e3 > ring[0]; a, b = a[k], b[k]; k = np.abs(d[a] - d[b]) < 8; A.append(a[k]); B.append(b[k])
    return np.concatenate(A), np.concatenate(B)


def main(shared, out):
    Z = np.load(os.path.join(shared, "pairs.npz")); R, J = {}, {}; rng = np.random.default_rng(6)
    for s, (lo, hi) in (("U", (0, 250)), ("R", (250, 500))):
        S = np.load(os.path.join(W.EXT[s], "stage_A.npz")); g = {k: S[k] for k in F}; sid = S["source_id"]; ok = (g["phot_g_mean_mag"] < 17) & (g["parallax"] / g["parallax_error"] >= 40) & (S["ruwe"] < 1.4) & (S["ipd_frac_multi_peak"] <= 2) & (np.abs(S["b"]) > 15) & (np.load(os.path.join(W.EXT[s], "stage_B.npz"))["n_nbr"] <= 30)
        d = 1000 / g["parallax"]; ok &= (d > lo - 8) & (d < hi + 8); i0 = np.flatnonzero(ok); g = {k: v[i0].astype(float) for k, v in g.items()}; sid = sid[i0]; d = d[i0]; U = unit(np.radians(g["ra"]), np.radians(g["dec"])); T = cKDTree(U); print(s, "good stars", len(d), flush=True)

        def look(a, b, sep):
            """(allowed, fast) if star b stood at sep (thousand au) from star a."""
            st = {k + n: g[k][j] for k in F for n, j in (("1", a), ("2", b))}; Dm = (d[a] + d[b]) / 2; _, _, mu, _ = D.motion(st, Dm); e = {n: np.sqrt((st["pmra_error" + n] ** 2 + st["pmdec_error" + n] ** 2) / 2) for n in "12"}; sg = np.hypot(e["1"], e["2"])
            sd = np.hypot(1000 * st["parallax_error1"] / st["parallax1"] ** 2, 1000 * st["parallax_error2"] / st["parallax2"] ** 2); Mt = sum(wbp.mass_of_MG(st["phot_g_mean_mag" + n] - 5 * np.log10(Dm / 10)) for n in "12"); vc = 29.7847 * np.sqrt(Mt / (sep * 1e3)); v = K * mu * Dm / 1000 / vc; ev = K * sg * Dm / 1000 / vc
            return (np.abs(d[a] - d[b]) < np.minimum(4 * sd, 8)) & (Mt > .464) & (Mt < 4.31) & (Dm >= lo) & (Dm < hi) & (mu < .44428 * st["parallax1"] ** 1.5 * (sep * 1e3 / d[a]) ** -.5 + 2 * sg) & (ev <= .1 * np.maximum(1, v / 2)), v
        pick = np.flatnonzero(rng.random(len(d)) < SHARE); J[s] = dict(stars=len(d))
        for ring in ((60, 200), (200, 600)):
            p = pick if ring[0] == 60 else pick[:len(pick) // 4]; w = .5 * len(d) / len(p) * (30 ** 2 - 2 ** 2) / (ring[1] ** 2 - ring[0] ** 2); a, b = near(T, U, d, p, ring); n = [];
            for _ in range(8):
                sep = np.sqrt(rng.uniform(4, 900, len(a))); k, v = look(a, b, sep); f = k & (v > 1.2); n.append([f.sum(), k.sum(), (f & (sep < 10)).sum()])
            n = np.array(n).mean(0); J[s]["%d to %d" % ring] = dict(found=float(n[0]), fast=float(n[0] * w), fast_error=float(np.sqrt(max(n[0], 1)) * w), all=float(n[1] * w), fast_below_10kau=float(n[2] * w)); print(s, ring, J[s]["%d to %d" % ring], flush=True)
        o = np.argsort(sid); at = {}
        for n in "12":
            x = Z["%s_main|source_id%s" % (s, n)]; at[n] = o[np.minimum(np.searchsorted(sid[o], x), len(o) - 1)]; miss = sid[at[n]] != x; print("  catalogue stars outside the good list:", int(miss.sum()))
        a, b = near(T, U, d, at["1"], (62, 206)); st = {k + n: g[k][j] for k in F for n, j in (("1", a), ("2", b))}; Dm = (d[a] + d[b]) / 2; _, _, mu, _ = D.motion(st, Dm); sg = np.sqrt(sum(st["pm%s_error%s" % (c, n)] ** 2 for c in ("ra", "dec") for n in "12") / 2)
        sd = np.hypot(1000 * st["parallax_error1"] / st["parallax1"] ** 2, 1000 * st["parallax_error2"] / st["parallax2"] ** 2); k = (K * mu * Dm / 1000 < 1.5 + 2 * K * sg * Dm / 1000) & (np.abs(d[a] - d[b]) < 4 * sd); cnt = np.bincount(a[k], minlength=len(d)); R[s + "_alike"] = cnt[at["1"]]
        E = np.load(os.path.join(ROOT, json.load(open(os.path.join(D.REL, "G8_primary_build.json")))["stage_F_dir"] if s == "U" else os.path.join(D.SH, "stage_F"), "stage_F.npz")); q = S["source_id"]; key = {}
        i1, i2 = q[E["a"]], q[E["b"]]; r = E["R"]; keep = np.isin(i1, sid) & np.isin(i2, sid)
        for x, y, z in zip(i1[keep].tolist(), i2[keep].tolist(), r[keep].tolist()):
            key[(min(x, y), max(x, y))] = z
        R[s + "_R"] = np.array([key.get((min(x, y), max(x, y)), np.nan) for x, y in zip(Z[s + "_main|source_id1"].tolist(), Z[s + "_main|source_id2"].tolist())]); J[s]["R_all_pairs"] = [float(np.nansum(R[s + "_R"])), float(np.nanmax(R[s + "_R"])), int(np.isnan(R[s + "_R"]).sum())]; print(s, "sum of R, largest, missing", J[s]["R_all_pairs"], flush=True)
    np.savez(os.path.join(out, "chance.npz"), **R); json.dump(J, open(os.path.join(HERE, "wbm6_chance.json"), "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
