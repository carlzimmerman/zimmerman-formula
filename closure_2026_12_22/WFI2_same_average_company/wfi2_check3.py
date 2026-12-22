"""WFI2 frozen check 3: do the red classes fit their own curve? Errors from 200 redraws of the hosts, projected on the curve."""
import os, numpy as np, wfi2_lib as L, wfi2 as M
from scipy.stats import chi2 as CH
os.chdir(L.HERE); M.init("real"); out = []
for s in L.SM:
    P = M.SKY[s]; k = M.KP[s]; off = lambda r: np.log(r["sr"][k]) - np.polyval(r["p"], np.log(np.maximum(r["Kr"][k], 1e-3))); f = lambda m: off(L.table([P], [P["blue"]], [m], [0], 0., k)); o = f(np.ones(P["N"])); B = np.array([f(np.random.default_rng([5, i]).poisson(1., P["N"]).astype(float)) for i in range(200)]); B = B[np.isfinite(B).all(1)]; C = np.cov(B.T); w, v = np.linalg.eigh(C); g = np.argsort(w)[::-1][:k.sum() - 3]; c = float(((v[:, g].T @ o) ** 2 / w[g]).sum())
    out.append(f"check 3 {s}: chi-square {c:.1f} for {k.sum() - 3}, chance {CH.sf(c, k.sum() - 3):.3f}: {'PASS' if CH.sf(c, k.sum() - 3) > .01 else 'DOES NOT FIT, to be said'}"); print(out[-1])
open("wfi2_check3.out", "w").write("\n".join(out) + "\n")
