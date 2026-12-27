"""WBM30 step 1: the clean pairs of WBM21 A1 (4 arcsec apart or more, both RUWE under 1.10) whose motion is known in Gaia's third AND fourth release (WBJ4's tables, near U and far R).
The CHANGE of the motion goes into a locked file (locked_change.npz) that only wbm30.py read opens; this program prints counts, errors and the shares of slow and fast pairs only.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; R_ = H.parents[1]; O = R_ / "_external_data" / "wbm30"; sys.path.insert(0, str(R_ / "closure_2026_12_23" / "WBJ4_hidden_share_from_motion_changes"))
import wbj4 as C4
KM = 4.74047e-3; GC = 887.128                                              # G Msun / kAU in (km/s)^2


def main():
    Z = np.load(R_ / "_external_data/wbm_shared/pairs.npz"); S = np.load(R_ / "_external_data/wbm6/signs.npz"); P = np.load(R_ / "_external_data/wbm20/second/pairs_old.npz"); at = {tuple(sorted(p)): i for i, p in enumerate(zip(P["id1"].tolist(), P["id2"].tolist()))}; out, lock = [], []
    for s in "UR":
        raw = {"%s_raw|%s" % (s, k): Z["%s_main|%s" % (s, k)] for k in C4.W.COLS}; p = C4.pairs(s, raw); ok = p["ok"]; i1, i2 = (Z["%s_main|source_id%s" % (s, n)][ok] for n in "12"); j = np.array([at.get(tuple(sorted(x)), -1) for x in zip(i1.tolist(), i2.tolist())]); g = lambda a: S["%s_%s" % (s, a)][ok]
        r = g("ruwe"); q = (j >= 0) & (r.max(1) < 1.10) & (P["th"][j] >= 4); j = j[q]; sw = P["id1"][j] != i1[q]; G = np.stack([p["G12"][n][q] for n in "12"], 1); d, sep, M = P["d"][j], P["s"][j], P["M"][j]; vc = np.sqrt(GC / 1000 * M / sep); one, two = P["M1"][j], P["M2"][j]
        out.append(dict(d=d, sep=sep, M=M, M1=np.where(sw, two, one), M2=np.where(sw, one, two), vc=vc, x=np.hypot(*P["v"][j].T) / vc, ex=np.sqrt(np.einsum("nii->n", P["cov"][j]) / 2) / vc, fin=P["vmax"][j] / vc, G=G, MG=G - 5 * np.log10(d / 10)[:, None], ruwe=r[q], C=p["C"][q], C1=p["own"]["1"][1][q], C2=p["own"]["2"][1][q], th=P["th"][j], grp=P["group"][j], bp_rp=g("bp_rp")[q], id1=i1[q], id2=i2[q]))
        lock.append(dict(D=p["D"][q], D1=p["own"]["1"][0][q], D2=p["own"]["2"][0][q], id1=i1[q], id2=i2[q])); print(s, "pairs with both motions", int(ok.sum()), "| clean as in A1", int(q.sum()))
    K = {k: np.concatenate([o[k] for o in out]) for k in out[0]}; np.savez(O / "sample.npz", **K); np.savez(O / "locked_change.npz", **{k: np.concatenate([o[k] for o in lock]) for k in lock[0]})
    for nm, w in (("near", K["grp"] == 0), ("far", K["grp"] == 1)):
        e = np.sqrt(np.einsum("nii->n", K["C"][w]) / 2); print("%-5s %d pairs | middle: distance %.0f pc, separation %.1f kAU, G %.1f and %.1f, circular speed %.2f km/s, stated error of the change %.3f mas/yr = %.3f km/s | speed over circular under 1.2: %d, 1.2 to 1.7: %d, 1.7 to 1.9: %d, over 1.9: %d" % (nm, w.sum(), *[np.median(v[w]) for v in (K["d"], K["sep"], K["G"].min(1), K["G"].max(1), K["vc"])], np.median(e), np.median(e * KM * K["d"][w]), *np.histogram(K["x"][w], (0, 1.2, 1.7, 1.9, 99))[0]))


if __name__ == "__main__": main()
