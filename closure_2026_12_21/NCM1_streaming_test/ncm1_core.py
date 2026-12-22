"""NCM1 core: the radial force balance with the streaming terms, and the kicked-disc fit. No data here. theta = azimuth in the direction of rotation (radians), u = mean outward speed.
Units kpc, km/s; times in Gyr outside, kpc/(km/s) inside. kappa = 1/2, 5.41, L* FITTED; footings never pooled."""
import math
import numpy as np
GYR = 1.0227121650537077            # kpc/(km/s) in one Gyr
EDG = [(8, 9), (9, 10), (10, 11), (11, 12), (12, 13), (13, 14), (14, 15), (15, 16.5), (16.5, 18)]
MEMBERS = [("P", float(op)) for op in range(-10, 46)] + [("W", s * math.sqrt(2) / m) for m in (1, 2, 3, 4) for s in (1, -1)]


def mean_slope(th, y, w=None, deg=3):
    """mean of y and the star-weighted mean of dy/dtheta, from a cubic in theta."""
    w = np.ones(len(y)) if w is None else w; s = np.sqrt(w); t0 = np.average(th, weights=w); t = th - t0
    c = np.linalg.lstsq(np.vander(t, deg + 1, increasing=True) * s[:, None], y * s, rcond=None)[0]
    return float(np.average(y, weights=w)), float(sum(j * c[j] * np.average(t ** (j - 1), weights=w) for j in range(1, deg + 1))), np.vander(t, deg + 1, increasing=True) @ c


def factor(mem, R, V):              # (V - Op R) / V for one pattern speed, or +- kappa / (m Omega) for free waves
    return 1 - mem[1] * R / V if mem[0] == "P" else mem[1]


def terms(b):                       # b: arrays over bins: R, V, u, g = mean du/dtheta, c = d sigma_Rtheta / dtheta, old2
    du = np.gradient(b["u"], b["R"]); return b["R"] * b["u"] * du, b["V"] * b["g"], b["c"]


def corrected(b, mem=None):         # circular speed per bin; mem None = the old estimate without the new terms
    if mem is None: return np.sqrt(b["raw2"])
    r, a, c = terms(b); return np.sqrt(np.maximum(b["old2"] - r - factor(mem, b["R"], b["V"]) * a - c, 0))


# ------------------------------------------------ kicked disc
FORMS = (1, 3)                      # radial forms (R / 15)^p of the kick, as frozen; only ncm1_posthoc.py changes them
def background(vc):                 # vc: callable; Omega, kappa and their radial slopes
    om = lambda R: vc(R) / R; e = .05
    def ka(R): return np.sqrt(np.maximum(4 * om(R) ** 2 + R * (om(R + e) ** 2 - om(R - e) ** 2) / (2 * e), 1e-6))
    return om, ka, lambda R: (om(R + e) - om(R - e)) / (2 * e), lambda R: (ka(R + .5) - ka(R - .5))


def kick_cols(R, th, T, bg, a):
    """columns of (u, w) for a kick T (Gyr) ago: m = 0, 1, 2, radial and forward, radial forms R and R^3; a = epicycle size of the tracer (kpc)."""
    T = T * GYR; om, ka, dO, dK = (f(R) for f in bg); q = 2 * om / ka; U_, W_ = [], []
    for m in (0, 1, 2):
        ep = np.exp(1j * ka * T - .5 * (T * np.abs(m * dO - dK) * a) ** 2); em = np.exp(-1j * ka * T - .5 * (T * np.abs(m * dO + dK) * a) ** 2); ph = np.exp(1j * m * (th - om * T))
        for U, W in ((1, 0), (0, 1)) + (((-1j, 0), (0, -1j)) if m else ()):
            u = (ph * .5 * ((U - 1j * q * W) * ep + (U + 1j * q * W) * em)).real; w = (ph * .5 * ((W + 1j / q * U) * ep + (W - 1j / q * U) * em)).real
            for p in FORMS: U_.append(u * (R / 15) ** p); W_.append(w * (R / 15) ** p)
    return np.array(U_), np.array(W_)


def kick_fit(c, T, bg, extra, prior, keep=None, floor=3.0, kick=True):
    """c: cells with R, th, u, E, C (n,2,2), a. extra: list of (u column, E column) nuisance terms with priors. First parameter = offset beyond 12 kpc. T None = no kick."""
    n = len(c["R"]); k = np.ones(n, bool) if keep is None else keep; cu, cw = [np.zeros(n)], [(c["R"] >= 12).astype(float)]; pr = [np.inf]
    for (x, y), p in zip(extra, prior): cu.append(x); cw.append(y); pr.append(p)
    if kick: a_, b_ = kick_cols(c["R"], c["th"], T, bg, c["a"]); cu += list(a_); cw += list(b_); pr += [30.] * len(a_)
    X = np.stack([np.array(cu).T, np.array(cw).T], 1)[k]; y = np.stack([c["u"], c["E"]], 1)[k]; Ci = np.linalg.inv(c["C"][k] + floor ** 2 * np.eye(2)); pr = np.array(pr)
    def solve(j0):
        A = X[:, :, j0:]; P = np.diag(1 / pr[j0:] ** 2); F = np.einsum("nia,nij,njb->ab", A, Ci, A) + P; r = np.einsum("nia,nij,nj->a", A, Ci, y); th = np.linalg.solve(F, r); res = y - A @ th
        return th, np.linalg.inv(F), float(np.einsum("ni,nij,nj->", res, Ci, res) + th @ P @ th)
    th, S, c2 = solve(0); _, _, c0 = solve(1); return dict(off=float(th[0]), se=float(math.sqrt(S[0, 0])), chi2=c2, chi2_no_offset=c0, n=2 * int(k.sum()), par=th)


def scan_ages(c, bg, extra, prior, ages, D):
    """word per age as frozen: offset still needed against its ten-sector jackknife error. Also the word with the larger of that and the formal error (scaled to chi2 per degree of freedom >= 1)."""
    sec = np.clip(((np.degrees(c["th"]) + 60) // 12).astype(int), 0, 9); out = []
    for T in ages:
        f = kick_fit(c, T, bg, extra, prior); jk = np.array([kick_fit(c, T, bg, extra, prior, sec != k)["off"] for k in range(10)]); sj = math.sqrt(.9 * np.sum((jk - jk.mean()) ** 2)); sf = f["se"] * math.sqrt(max(1, f["chi2"] / (f["n"] - 1 - len(prior))))
        wd = lambda s: "EXCLUDED" if f["off"] >= 2 * s else ("HIDES IT" if f["off"] <= D / 3 else "UNDECIDED")
        out.append(dict(T=float(T), off=f["off"], jk=sj, formal=sf, word=wd(sj), word_larger_error=wd(max(sj, sf)), chi2=f["chi2"], chi2_no_offset=f["chi2_no_offset"], n=f["n"], amp=f["par"][1 + len(extra):].tolist()))
    return out


def kick_word(scan, key="word"):
    h = [x["T"] for x in scan if x[key] == "HIDES IT"]; return ("NO KICK FOUND" if not h else ("A KICK COULD HIDE IT" if max(h) > .1 + 1e-9 else "ONLY A FRESH KICK")), h
