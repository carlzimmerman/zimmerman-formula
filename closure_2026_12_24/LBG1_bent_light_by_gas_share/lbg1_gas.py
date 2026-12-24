"""LBG1 step 3: gas share from star mass, colour and star formation, learnt from hydrogen discs with the survey's detection limit in the sum. Reads no light. python3 -W ignore -B lbg1_gas.py"""
from lbg1_train import *; import json
OFFC = .38                                                                # CIGALE's star masses times 2.4, the size the motions ask for (CIG2)
def feats(c, i, kind, mass):
    """columns: 1, mass, mass^2, colour, colour x mass, (star formation per star, its square)"""
    lm = (c["lm"][i] if mass == "old" else c["cm"][i] + OFFC); m, g = lm - 10.3, c["gr"][i] - .55; o = [np.ones(len(m)), m, m * m, g, g * m]
    if kind == "sf": s = np.clip(c["sf"][i] - c["cm"][i], -11.8, -8.8) + 10.; o += [s, s * s]
    return lm, np.column_stack(o)
def fitgas(kind, mass, cut=7., trunc=True, sub=None):
    c, f, i, ok = train(cut); lm, X = feats(c, i, kind, mass); D70 = 1.
    ok = ok & (c["q"][i] == 0) & (lm > 9.) & (lm < 11.4) & np.isfinite(X).all(1) & (f["D"] > 25); ok &= True if sub is None else sub(len(ok)); X, lm = X[ok], lm[ok]; h = f["mhi"][ok] + np.log10(1.33); y = h - lm; lim = y - np.log10(f["snr"][ok] / cut)
    def nll(p): s = np.exp(p[-1]); u = X @ p[:-1]; return -(norm.logpdf((y - u) / s) - p[-1] - (norm.logsf((lim - u) / s) if trunc else 0.)).sum()
    b = np.linalg.lstsq(X, y, rcond=None)[0]; p = np.r_[b, np.log((y - X @ b).std())]
    for _ in range(3): p = minimize(nll, p, method="BFGS").x
    return p, dict(X=X, lm=lm, y=y, lim=lim, row=i[ok], fi=np.flatnonzero(ok))
def predict(p, c, rows, kind, mass): lm, X = feats(c, rows, kind, mass); return lm, X @ p[:-1]
if __name__ == "__main__":
    P = {}; g = np.random.default_rng(3)
    for mass in ("old", "cig"):
        for kind in ("col", "sf"):
            p, t = fitgas(kind, mass); s = np.exp(p[-1]); u = t["X"] @ p[:-1]; q, _ = fitgas(kind, mass, trunc=False)
            # how good: seen gas share against what the fit expects of a disc that is seen
            a = (t["lim"] - u) / s; e = u + s * np.exp(norm.logpdf(a) - norm.logsf(a)); T = np.column_stack([np.ones(len(e)), t["lm"], t["lm"] ** 2]); r = lambda v: v - T @ np.linalg.lstsq(T, v, rcond=None)[0]; h = g.random(len(e)) < .5
            half = fitgas(kind, mass, sub=lambda n: np.random.default_rng(1).random(n) < .5)[0]; P[f"{kind}_{mass}"] = p.tolist()
            print(f"{kind} {mass}: discs {len(u)}; own scatter {s:.3f} dex; coefficients " + " ".join(f"{v:+.3f}" for v in p[:-1]) + f" | without the limit " + " ".join(f"{v:+.3f}" for v in q[:-1]) + f" {np.exp(q[-1]):.3f}"); print(f"   at equal star mass: seen share on expected share, slope {np.polyfit(r(e), r(t['y']), 1)[0]:.3f}, correlation {np.corrcoef(r(e), r(t['y']))[0, 1]:.3f}; spread of prediction {r(u).std():.3f}; other half's coefficients " + " ".join(f"{v:+.3f}" for v in half[:-1]))
    json.dump(P, open(os.path.join(H, "lbg1_gas.json"), "w"), indent=1)
