"""step 4: planted tests of part B, before any real speed is read. Made-up Newton speeds on the real pairs.
Case 1: formula masses right. Case 2: true masses = formula x BMS1's steps x exp(0.7 excess). Each read before and after the correction of the rules (steps + 0.7 excess)."""
from s1_lib import *
import partB as BB
np.seterr(all="ignore"); P = load_pairs(); C = Colours(P); S = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz")); W = np.concatenate([np.load(os.path.join(EXT, "wbm11/wide_sky7_%02d.npy" % i)) for i in (0, 3, 6, 9)]).astype(float); cN = np.load(os.path.join(EXT, "wbm7/close_sky7.npy"), mmap_mode="r"); st = {l: P[l]["strong"] for l in LISTS}; res = {}
cor = {l: BB.corrected(P[l], C, b=.7) for l in LISTS}
for k in range(10):
    for case in (1, 2):
        Q, R = {}, {}
        for l in LISTS:
            s = S[l + "|N"][k].astype(float) if l[-1] != "N" else (W[k] if l == "N" else np.array(cN[k])); q, r = dict(P[l]), dict(cor[l]); q["v"] = r["v"] = s * (P[l] if case == 1 else cor[l])["vc"]; Q[l], R[l] = q, r
        for est in ("middle", "shape"): res.setdefault((case, "before", est), []).append(BB.five(Q, est, st)); res.setdefault((case, "after", est), []).append(BB.five(R, est, st))
        res.setdefault((case, "after, strong chosen anew", "middle"), []).append(BB.five(R, "middle"))
print("lists:", list(FIVE))
for k, v in sorted(res.items()): v = np.array(v); print("case", k, "mean", v.mean(0).round(3), "scatter of one", v.std(0).round(3))
