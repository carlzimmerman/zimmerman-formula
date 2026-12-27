"""WBM28 step 1: pairs of the pair finder whose two line-of-sight speeds are both precise. The DIFFERENCE of the two speeds goes into a separate locked file (locked_dv.npz) that only wbm28.py read opens; this program prints counts and errors only.
Cuts: those of WBM7's inventory (quality, base) but WITHOUT the cut on the two line-of-sight speeds, which would take out the very pairs looked for; 0.3 to 30 thousand au; 4 arcsec apart or more and RUWE under 1.10 as in WBM21 A1.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; R_ = H.parents[1]; O = R_ / "_external_data" / "wbm28"
sys.path.insert(0, str(R_ / "closure_2026_12_24" / "WBM7_pairs_never_used"))
import wbm7_inventory as I
from scipy.spatial import cKDTree
COL = [(.0, .0), (.5, .31), (.82, .49), (1., .585), (1.4, .76), (1.84, .93), (2.5, 1.18), (4., 1.6)]                    # BP-RP to G-RP on the main sequence, by hand; only used to place a star on the RVS scale


def grvs(G, c):
    x = np.interp(np.nan_to_num(c, nan=1.), *zip(*COL)); return G - x - .0397 - .2852 * x - .033 * x ** 2 - .0867 * x ** 3


def main():
    Z = np.load(Path(I.EXT) / "stage_A.npz"); S = {k: Z[k] for k in set(I.STAR) | {"pmra", "pmdec"}}; av = np.load(Path(I.EXT) / "AV_sfd98.npz")["av"]; F = np.load(Path(I.SH) / "stage_F/stage_F.npz"); a, b, th, R = (F[k] for k in ("a", "b", "th", "R"))
    s = th / S["parallax"][a]; e = np.hypot(S["radial_velocity_error"][a], S["radial_velocity_error"][b]); m = (s > .3) & (s < 30) & (th >= 4) & (e < 2); a, b, th, R = a[m], b[m], th[m], R[m]; print("finder's pairs, 0.3 to 30 kAU, 4 arcsec or more, joint error of the two speeds under 2 km/s:", len(a))
    sw = S["phot_g_mean_mag"][a] > S["phot_g_mean_mag"][b]; a, b = np.where(sw, b, a), np.where(sw, a, b); T = dict(I.derived(S, a, b, th), R=R)
    for n, k in (("1", a), ("2", b)):
        for f in I.STAR: T[f + n] = S[f][k]
        T["av" + n] = av[k]
    T["rv_bad"] = np.zeros(len(a), bool); T["nss"] = I.nss_flags(T["source_id1"], T["source_id2"]); Q = I.quality(T); Q.pop("radial speeds agree"); nss = ~Q.pop("not in Gaia's lists of double stars"); q = np.all(list(Q.values()), 0) & (T["sn"] >= 20) & (T["d"] < 550) & (T["av1"] < .5) & (T["av2"] < .5) & (T["ruwe1"] < 1.1) & (T["ruwe2"] < 1.1) & (T["sv"] < .1)
    print("after the cuts of A1's lists, without the cut on line-of-sight speeds:", int(q.sum()), "| of them with a solved star, left out of the main reading:", int((q & nss).sum()))
    er = np.hypot(T["radial_velocity_error1"], T["radial_velocity_error2"]); K = {k: v[q] for k, v in T.items() if k in ("d", "sep", "G1", "G2", "mg1", "mg2", "M1", "M2", "vc", "gN", "th", "R", "sv", "sn", "dd", "b1", "ruwe1", "ruwe2", "bp_rp1", "bp_rp2", "radial_velocity_error1", "radial_velocity_error2", "source_id1", "source_id2", "ra1", "dec1", "ra2", "dec2")}; K["nss"] = nss[q]; K["old"] = I.oldlike(T)[q]; K["fin"] = .44428 * S["parallax"][a][q] ** 1.5 * th[q] ** -.5
    for n in "12": K["grvs" + n] = grvs(K["G" + n], K["bp_rp" + n])
    # noise a quiet star of the same brightness, colour and place on the sky has: 40th percentile of its 100 most alike
    ok = np.isfinite(S["radial_velocity_error"]) & (S["ruwe"] < 1.1) & np.isfinite(S["bp_rp"]); g = grvs(S["phot_g_mean_mag"][ok], S["bp_rp"][ok]); k = g < 13.5; X = lambda g, c, r, d: np.stack([g / .15, c / .1, *(8 * np.array([np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]))], 1)
    tr = cKDTree(X(g[k], S["bp_rp"][ok][k], S["ra"][ok][k], S["dec"][ok][k])); ev = S["radial_velocity_error"][ok][k]; print("stars to learn the quiet noise from:", int(k.sum()))
    for n in "12": _, nn = tr.query(X(K["grvs" + n], K["bp_rp" + n], K["ra" + n], K["dec" + n]), 101, workers=2); K["e0" + n] = np.quantile(ev[nn[:, 1:]], .4, axis=1)
    # what the two directions of sight alone make of the shared motion
    vt = 4.74047e-3 * K["d"][:, None] * np.stack([(S["pmra"][a] + S["pmra"][b])[q] / 2, (S["pmdec"][a] + S["pmdec"][b])[q] / 2], 1); dr = np.radians((K["ra1"] - K["ra2"] + 180) % 360 - 180) * np.cos(np.radians(K["dec1"])); dd = np.radians(K["dec1"] - K["dec2"]); dv = (S["radial_velocity"][a] - S["radial_velocity"][b])[q] - (vt[:, 0] * dr + vt[:, 1] * dd)
    np.savez(O / "locked_dv.npz", dv=dv, source_id1=K["source_id1"], source_id2=K["source_id2"]); np.savez(O / "sample.npz", **K); s = er[q]
    for nm, w in (("without a solved star", ~K["nss"]), ("with a solved star", K["nss"])): print("%-24s" % nm, "joint error under", {x: int((w & (s < x)).sum()) for x in (.5, .7, 1, 1.5, 2)}, "| under 1 km/s by separation (0.3 to 1, 1 to 3, 3 to 10, 10 to 30 kAU):", np.histogram(K["sep"][w & (s < 1)], (.3, 1, 3, 10, 30))[0].tolist())
    w = ~K["nss"] & (s < 1); print("middle: G1 %.1f G2 %.1f, masses %.2f %.2f, distance %.0f, circular speed %.2f, error %.2f; RVS under 11 for both: %.2f" % (*[np.median(K[x][w]) for x in ("G1", "G2", "M1", "M2", "d", "vc")], np.median(s[w]), np.mean((K["grvs1"][w] < 11) & (K["grvs2"][w] < 11))))


if __name__ == "__main__": main()
