"""words 1, 2, 3 of the lane from numbers (FROZEN_CRITERIA.md with AMENDMENT_A2.md)"""
from b_common import *
from scipy.stats import chi2
MOST = np.array([1.5] * 5 + [2.0]); BHALO = dict(canonical=1.64, alt=1.66)          # slopes quoted in A2
def heldraws(W, C, eC, n, rng, G0=0.9, esc=None):
    """W: draws x bins. Returns H draws and its parts; gas 0.9 with 0.3 common and 0.3 of each bin's own"""
    i = rng.integers(0, len(W), n); w = W[i]; w = w * 10 ** (rng.standard_normal((n, NB)) * (esc if esc is not None else 0)); c = C + eC * rng.standard_normal((n, NB)); g = G0 + .3 * rng.standard_normal((n, 1)) + .3 * rng.standard_normal((n, NB)); return w, c, np.maximum(w + c + g, .3)
def word1(N, sN, W, sW, C, sC):
    R = N - W - C; s = np.sqrt(sN ** 2 + sW ** 2 + sC ** 2); w = []
    for r, e, m in zip(R, s, MOST): w.append("SHORT" if r - 2 * e > m else "TOO HEAVY" if r + 2 * e < 0 else "COVERED" if e < .75 else "OPEN")
    bad = [x in ("SHORT", "TOO HEAVY") for x in w]; cov = [x == "COVERED" for x in w]
    if not any(bad) and w.count("OPEN") <= 1: word = "COVERED ALL THE WAY"
    else:
        word = "CANNOT TELL"
        for k in range(1, NB):
            if all(x == "SHORT" for x in w[k:]) and not any(bad[:k]) and w[:k].count("OPEN") <= 2: word = f"COVERED UP TO {EDGES[k]}"; break
        else:
            if w[0] == "SHORT" or sum(bad[i] and any(cov[i + 1:]) for i in range(NB)) >= 2: word = "NOT COVERED"
    return word, w, R, s
def line(lnN, lnH, lnM, sy, sx):
    x, y = lnH + lnM, lnN + lnM; w = 1 / (sy ** 2 + sx ** 2); x0 = .5 * (x[..., 0] + x[..., -1]); x0 = np.asarray(x0)[..., None]; X = x - x0
    S, Sx, Sy, Sxx, Sxy = w.sum(), (w * X).sum(-1), (w * y).sum(-1), (w * X * X).sum(-1), (w * X * y).sum(-1); b = (S * Sxy - Sx * Sy) / (S * Sxx - Sx ** 2); a = (Sy - b * Sx) / S - x0[..., 0]; return a, b
def word2(lnN, dN, H, dH, lnM, foot):
    """dN: draws x bins of ln N; dH draws x bins of H. a is measured as ln(N/H) at the middle of the range"""
    n = min(len(dN), len(dH)); sy = dN.std(0); sx = np.log(dH).std(0); a, b = line(lnN, np.log(H), lnM, sy, sx); A, B = line(dN[:n], np.log(dH[:n]), lnM, sy, sx); sb = B.std(); sa = np.hypot(A.std(), .10)
    if 3 * sb > BHALO[foot] - 1: w = "CANNOT TELL"
    elif b - 1 > 2 * sb: w = "NEED OUTRUNS"
    elif b - 1 < -2 * sb: w = "NEED LAGS"
    else: w = "IN STEP" if abs(a) <= 2 * sa else "IN STEP, WRONG LEVEL"
    return w, a, sa, b, sb
def chi(lnN, sN, lnmod, own, common):
    C = np.diag(sN ** 2 + own ** 2) + np.outer(common, common) + .01; r = lnN - lnmod; c = r @ np.linalg.solve(C, r); return c, chi2.sf(c, NB)
def word3(lnN, sN, H, sHown, lnNh, sNh=0.):
    """law: errors of W, C and G's own part in sHown, G's common part 0.3/H; halos: 0.15 per bin; 0.10 common on both sides"""
    cl, pl = chi(lnN, sN, np.log(H), sHown / H, .3 / H); ch, ph = chi(lnN, sN, lnNh, np.hypot(.15, sNh), np.zeros(NB)); D = cl - ch
    if D <= -9: w = "LAW'S LADDER" if pl > .01 else "NEITHER FITS"
    elif D >= 9: w = "ORDINARY HALOS' LADDER" if ph > .01 else "NEITHER FITS"
    else: w = "CANNOT TELL"
    return w, cl, pl, ch, ph, D
if __name__ == "__main__":        # known answers with typical errors: N = H, N = H (M/M0)^0.64
    rng = np.random.default_rng(0); M = np.log(10) * np.array([10.49, 10.77, 11., 11.19, 11.38, 11.58]); H = np.array([3.3, 3.2, 3.1, 3.1, 3.1, 3.3]); s = np.array([.2, .11, .09, .09, .1, .17]); sw = np.array([.06, .05, .05, .05, .06, .15])
    for nm, t in (("N = H", np.log(H)), ("slope 1.64, same middle", np.log(H) + .64 * (M - M.mean()))):
        c1, c2 = {}, {}
        for _ in range(400):
            Ht = H; y = t + s * rng.standard_normal(NB) ; dN = y + s * rng.standard_normal((400, NB)); w_, c_, dH = heldraws(H - 1 + sw * rng.standard_normal((400, NB)), np.full(NB, .1), .02, 400, rng); w = word2(y, dN, H, dH, M, "canonical")[0]; c1[w] = c1.get(w, 0) + 1
            w = word1(np.exp(y), np.exp(y) * s, H - 1, sw, np.full(NB, .1), .02)[0]; c2[w] = c2.get(w, 0) + 1
        print(nm, c1, c2)
