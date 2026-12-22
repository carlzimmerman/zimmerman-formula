"""WFI6, after the first read: are the errors from redrawn hosts large enough? Cell by cell against (a) sky patches left out, (b) labels shuffled inside star-mass cells. kappa = 1/2, 5.41 and L* are FITTED."""
import json, numpy as np, wfi6_lib as L
np.seterr(all="ignore"); out = []; say = lambda t: (print(t, flush=True), out.append(t)); P = L.sky(); M = L.draws(P, 200); one = [x[:1] for x in M]; LAB = np.repeat(range(3), 4)
def patches(n, seed, cell=12.):
    lab = [np.floor(p["ra"] / cell).astype(int) * 1000 + np.floor((np.sin(np.radians(p["de"])) + 1) * 96 / cell).astype(int) for p in P]; al = np.unique(np.concatenate([x[p["ok"]] for x, p in zip(lab, P)])); pt = np.array_split(np.random.default_rng(seed).permutation(al), n); return [np.vstack([np.ones(len(p["ok"]))] + [(~np.isin(x, q)).astype(float) for q in pt]).astype("f4") for x, p in zip(lab, P)], len(al)
rows = {}
m = L.measure(P, L.CL, M); yb, _ = L.pullratio(m); C = L.block(L.shrink(yb[1:].reshape(200, -1)), LAB); W = np.linalg.inv(C); w = W.sum(0) / W.sum(); say(f"mean ln R, one error from redrawn hosts {np.sqrt(w @ C @ w):.4f}")
V = {}
for cell in (12., 6.):
    for sd in (1, 2): J, n = patches(80, sd, cell); y, _ = L.pullratio(L.measure(P, L.CL, J)); y = y[1:].reshape(80, -1); d = y - y.mean(0); v = 79 / 80 * (d ** 2).sum(0); V[(cell, sd)] = v; say(f"patches {cell:g} deg ({n}), 80 groups, split {sd}: error of the mean {np.sqrt(79 / 80 * ((d @ w) ** 2).sum()):.4f}; cells, patch over host error, median {np.median(np.sqrt(v / np.diag(C))):.2f}")
import wfi6_colour as Q
p0 = Q.climb(L.measure(P, L.FB, M, match=False)); covs = Q.climb.C
for cell in (12., 6.): J, n = patches(80, 1, cell); mb = L.measure(P, L.FB, J, match=False); f = np.array([[x[0] for x in Q.climb(mb, covs=covs, rep=i)] for i in range(1, 81)]); s = np.sqrt(79 / 80 * ((f - f.mean(0)) ** 2).sum(0)); say(f"climb p red, blue, both: " + " ".join(f"{x[0]:.3f} +- {x[1]:.3f}" for x in p0) + f"; error from patches of {cell:g} deg alone " + " ".join(f"{x:.3f}" for x in s))
Z = []
for s in range(120):
    g = np.random.default_rng([45, s]); bl = []
    for p in P:
        b = p["blue"].copy(); f = np.where(p["ok"], np.clip(((p["lm"] - 10.6) / .05).astype(int), 0, 21), -1)
        for i in range(22): k = np.flatnonzero(f == i); b[k] = b[g.permutation(k)]
        bl.append(b)
    mm = L.measure(P, L.CL, one if s else M, blue=bl); y, _ = L.pullratio(mm)
    if s == 0: Cs = L.block(L.shrink(y[1:].reshape(200, -1)), LAB)
    Z.append(y[0].ravel())
Z = np.array(Z); say(f"shuffled labels, 120 tries: scatter of the mean {(Z @ w).std():.4f} against {np.sqrt(w @ Cs @ w):.4f} from redrawn hosts; cells, scatter over error, median {np.median(Z.std(0) / np.sqrt(np.diag(Cs))):.2f}: " + " ".join(f"{x:.2f}" for x in Z.std(0) / np.sqrt(np.diag(Cs))))
open("wfi6_errors.out", "w").write("\n".join(out) + "\n")
