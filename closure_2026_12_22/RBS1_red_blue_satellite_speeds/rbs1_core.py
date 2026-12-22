"""RBS1: from a sample to s, gamma, N, X and the word (FROZEN_CRITERIA.md)"""
from rbs1_lib import *
KF = (A0["canonical"] / A0["alt"]) ** .25; UP_RED, UP_X = 2.3, 2.0
def load(): z = np.load(os.path.join(W_, "cat.npz")); return {k: z[k] for k in z.files}
def table(shift=False): z = np.load(os.path.join(W_, "pairs_shift.npz" if shift else "pairs.npz")); return {k: z[k] for k in z.files}
def draws(S, nb, rng):
    """host multiplicities: first row the sample itself, then nb bootstrap draws of the hosts that have pairs"""
    H = np.unique(S["i"]); M = np.zeros((nb + 1, len(S["ok"]))); M[0, H] = 1
    for b in range(nb): M[b + 1] = np.bincount(H[rng.integers(0, len(H), len(H))], minlength=M.shape[1])
    return M
def measure(S, nb, rng, dv=None, dlm=(0., 0.), pairw=False, floor=None, red=None, s_only=False):
    """dlm: star mass shifts (red, blue). Returns per colour: s in canonical units (b), f (b x k), ring counts, gamma"""
    red = S["red"] if red is None else red; T = dict(S, red=red); dv = S["dv"] if dv is None else dv; M = draws(S, nb, rng); nk = len(S["rg"]) - 1; rk = np.clip(np.searchsorted(S["rg"], S["R"], side="right") - 1, 0, nk - 1); nh = np.bincount(S["i"], minlength=len(S["ok"])); CW = np.array([cellw(T, m) for m in M]); out = {}
    for nm, sel, d in (("red", red[S["i"]], dlm[0]), ("blue", ~red[S["i"]], dlm[1])):
        i = S["i"][sel]; w = CW[:, i] / (1 if pairw else nh[i]); w = w * (len(i) / w.sum(1, keepdims=True)); lm = S["lm"][i] + d; V = Vh(lm, "canonical"); fl = None if floor is None else floor[nm](np.abs(dv[sel])); s, f = fit(dv[sel] / V, V, S["W"], w, rk[sel], nk, fl)
        n = np.array([np.bincount(rk[sel], ww, nk) for ww in w]) * (1 - f); out[nm] = dict(s=s, f=f, n=n, g=gamma(n, S["rg"]), R=S["R"][sel], lm=lm, ws=w[0] * (1 - f[0][rk[sel]]), q=float(np.average(10 ** S["dl"][sel], weights=w[0])))
    return out
def grade(m, foot, beta=(0., 0.), dg=0., two=False, common=None):
    """N per colour (b), X (b)"""
    r, b = m["red"], m["blue"]; e = [x["g"][1:].std() for x in (r, b)]; same = abs(r["g"][0] - b["g"][0]) < 2 * np.hypot(*e) if common is None else common; wt = np.array([1 / max(e[0], .02) ** 2, 1 / max(e[1], .02) ** 2]); gc = (r["g"] * wt[0] + b["g"] * wt[1]) / wt.sum(); N = []
    for x, be in ((r, beta[0]), (b, beta[1])): t = slaw_table(x["R"], x["lm"], x["ws"], foot, be) * (np.sqrt(twobody(x["q"])) if two else 1); N.append(N_of(x["s"] * (1 if foot == "canonical" else KF), np.clip((gc if same else x["g"]) + dg, 1.4, 3.4), t))
    return N[0], N[1], N[0] / N[1], bool(same)
def ci(a): return [float(a[0])] + [float(q) for q in np.percentile(a[1:], [2.5, 16, 84, 97.5])]
def word(X):
    lo, hi = np.percentile(X[1:], [2.275, 97.725]); return "GAP CONFIRMED BY SPEEDS" if lo > UP_X else ("NO SUCH GAP, " + ("NONE AT ALL" if lo <= 1 <= hi else "A SMALLER ONE")) if hi < UP_X else "NOT SETTLED"
