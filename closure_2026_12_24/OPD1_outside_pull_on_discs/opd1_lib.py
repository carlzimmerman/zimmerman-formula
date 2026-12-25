"""OPD1: does an outside pull slow a disc? Discs, distances, clean-up as RFS1 (10,728 radio discs), read by SUR1's joint robust fit.
Outside pull at each disc: sum over the 2M++ galaxies of SND2's catalogue (matter goes with light at the map's own strength), softened at SOFT Mpc/h, the even background taken off, the pull from outside the catalogue added; the disc's own entry left out. In units of 1.2e-10 m/s^2 (the scale the published rules use)."""
import os, sys; ME = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(ME, "..", "SUR1_what_a0_follows")); from sur1_lib import *; import snd2_map as SM; HERE = os.path.dirname(os.path.abspath(__file__)); OUT.clear()
PUB1 = os.path.join(HERE, "..", "..", "_external_data", "opd1"); G_ = 4.30091e-9; A0C = 1.2e-10; UN = 1e6 / (3.0857e22 / .7) / A0C   # (km/s)^2 per Mpc/h -> a0
FB = .157; SOFT = .7; R1 = 125.
def sources():
    f = PUB1 + "/src.npz"
    if not os.path.exists(f):
        c = SM.catalogue(); k = (c["cz"] > 100) & (c["cz"] < 26000) & (c["K"] <= np.where(c["deep"], 12.5, 11.5)); U, K, dp = c["u"][k], c["K"][k], c["deep"][k]; cp = np.where(dp & (K > 11.5), c["c12"][k], c["c11"][k]); cp = np.clip(np.where(cp > 0, cp, 1), .5, 1); cz0 = c["cz"][k]; cz = SM.groups(U, cz0); r = 10 ** MP.distance(U, cz, sig=300.); M = K - 5 * np.log10(r) - 25; lim = np.where(dp, 12.5, 11.5); w = SM.share(-19.) / SM.share(np.minimum(lim - 5 * np.log10(r) - 25, -19.)) * 10 ** (-.4 * (M - SM.MS)) / cp * (M < -19); q = (r < R1) & (w > 0); np.savez(f, X=(U * r[:, None])[q], u=U[q], w=w[q], cz=cz0[q], M=M[q], r=r[q])
    return np.load(f)
RHO = .3 * 2.775e11 * MP.beta / F_
def pull(u, D, cz=None, soft=SOFT, src=None, rmin=0.):
    """arrow of the outside pull (a0 units) at discs u, D (Mpc, h = 0.7)"""
    s = sources() if src is None else src; X = u * (np.asarray(D) * .7)[:, None]; Y, w = s["X"], s["w"]; nb = w.sum() / (4 / 3 * np.pi * R1 ** 3); o = np.zeros((len(X), 3)); near = np.zeros(len(X))
    for i in range(0, len(X), 200):
        d = Y[None] - X[i:i + 200, None]; r2 = (d ** 2).sum(2); W = w[None] / (r2 + soft ** 2) ** 1.5
        if cz is not None: own = ((u[i:i + 200] @ s["u"].T) > np.cos(np.radians(1 / 60))) & (np.abs(np.asarray(cz)[i:i + 200, None] - s["cz"][None]) < 300); W = np.where(own, 0, W)
        t = (d * W[..., None]).sum(1); o[i:i + 200] = t
    return UN * (G_ * RHO * (o / nb + 4 / 3 * np.pi * X) + 87.3 * MP.vext)
# ---- published rules: change of log speed made by an outside pull e (actual, a0 units) on a disc whose own ordinary pull is z
nu0 = lambda z: .5 + np.sqrt(.25 + 1 / z)
def c20(z, e): A, B_ = e * (1 + e / 2) / (1 + e), 1 + e; h = .5 - A / z; return .5 * np.log10((h + np.sqrt(h * h + B_ / z)) / nu0(z))   # Chae and others 2020, eq. 6
def cm22(z, eN, b=1.1, g=1.2): y = np.sqrt(z * z + (b * eN) ** 2); n = nu0(y); nh = -1 / (y * n * np.sqrt(1 + 4 / y)); return .5 * np.log10(n * (1 + np.tanh(b * eN / z) ** g * nh / 3) / nu0(z))   # Chae and Milgrom 2022, eq. 15
toN = lambda e: e * e / (1 + e); toA = lambda n: np.sqrt(n * n / 4 + n) + n / 2
def own(q, part=.5):
    """own ordinary pull (a0 units) at part of the hydrogen radius (Wang and others 2016)"""
    R = part * 10 ** (.506 * q.d.lmhi.values - 3.293) / 2; return 4.30091e-6 * 10 ** q.d.mb.values / R ** 2 / (A0C * 3.0857e19 / 1e6)
# ---- what a line width sees: a made-up disc of like stars and hydrogen, its curve under the law with and without the outside pull, its line, its width
KP = 4.30091e-6; AK = A0C * 3.0857e19 / 1e6   # (km/s)^2 kpc / Msun ; a0 in (km/s)^2 / kpc
def curve(lms, lmhi, n=140):
    RH = 10 ** (.506 * lmhi - 3.293) / 2; R = np.linspace(.03, 1.6, n) * RH; s = 1 / (np.exp((R / RH - .62) / .17) + 1); mg = np.cumsum(s * R) ; mg = 1.33 * 10 ** lmhi * mg / mg[-1]; Rd = 10 ** (.25 * (lms - 10) + .55); x = R / Rd; ms = 10 ** lms * (1 - (1 + x) * np.exp(-x)); return R, s, KP * (ms + mg) / R ** 2 / AK
def width(R, s, V, frac, sin=.85, sig=9., nv=600):
    v = np.linspace(-1.35, 1.35, nv) * (V.max() * sin + 30); ph = (np.arange(48) + .5) / 48 * np.pi; w = (s * R)[:, None] * np.ones(48); h = np.histogram((V[:, None] * sin * np.cos(ph)).ravel(), bins=nv, range=(v[0], v[-1]), weights=w.ravel())[0]; k = np.exp(-.5 * ((v - v[nv // 2]) / sig) ** 2); f = np.convolve(h, k, "same"); i = np.flatnonzero(f > frac * f.max()); a, b = i[0], i[-1]; t = frac * f.max(); lo = np.interp(t, [f[a - 1], f[a]], [v[a - 1], v[a]]) if a else v[0]; hi = np.interp(-t, [-f[b], -f[b + 1]], [v[b], v[b + 1]]) if b < nv - 1 else v[-1]; return hi - lo
LS, LH, LE = np.arange(7.5, 11.6, .5), np.arange(8., 10.9, .4), np.linspace(-3.5, -.2, 12)
def grid(rule, how="W20"):
    """change of log width on a grid of stars, hydrogen, log of the pull that goes into the rule"""
    f = PUB1 + f"/grid_{rule}_{how}.npy"
    if not os.path.exists(f):
        fr = .2 if how == "W20" else .5; g = np.zeros((len(LS), len(LH), len(LE)))
        for i, a in enumerate(LS):
            for j, b in enumerate(LH):
                R, s, z = curve(a, b); V0 = np.sqrt(z * nu0(z) * AK * R); w0 = width(R, s, V0, fr)
                for l, e in enumerate(LE): t = c20(z, 10 ** e) if rule == "c20" else cm22(z, 10 ** e); g[i, j, l] = np.log10(width(R, s, V0 * 10 ** t, fr) / w0)
        np.save(f, g)
    return np.load(f)
def effect(rule, lms, lmhi, e, how="W20"):
    from scipy.interpolate import RegularGridInterpolator as RI; I = RI((LS, LH, LE), grid(rule, how), bounds_error=False, fill_value=None); c = lambda v, a: np.clip(v, a[0], a[-1]); return .928 * I(np.c_[c(lms, LS), c(lmhi, LH), c(np.log10(np.maximum(e, 1e-6)), LE)])
RULES = {"A20": ("c20", lambda e: e), "M21": ("c20", lambda e: toA(FB * e)), "N21": ("c20", lambda e: toA(FB * e / 8)), "F22": ("cm22", lambda e: FB * e)}
def ready(ft="canonical", how="W20", **kw):
    Q = fill(sets(ft, how=how, **kw)); z = np.load(PUB1 + "/pull.npz"); T = np.concatenate
    for q in Q:
        q.gA = z[q.tag] if len(z[q.tag]) == len(q.e) else np.full((len(q.e), 3), .01); q.eA = np.linalg.norm(q.gA, axis=1); q.z = own(q)
    m = np.median(T([q.eA for q in Q]))
    for q in Q:
        q.le = np.log10(q.eA / m)
        for n, (r, f) in RULES.items(): a = effect(r, q.d.lms.values, q.d.lmhi.values, f(q.eA), how); b = effect(r, q.d.lms.values, q.d.lmhi.values, f(np.full(len(q.eA), m)), how); setattr(q, n, (a - b) / q.S); setattr(q, n + "0", b / q.S); setattr(q, n + "t", a)
    return Q
def pull_fast(u, D, soft=SOFT, reach=16., sm=4.):
    """the same pull in two parts: far part from the smooth map's streams, near part galaxy by galaxy (true kernel less the map's own smooth one). For turned maps, where the direct sum is too slow; no own entry to leave out there"""
    from scipy.spatial import cKDTree; from scipy.special import erf; s = sources(); w = s["w"]; nb = w.sum() / (4 / 3 * np.pi * R1 ** 3); X = u * (np.asarray(D) * .7)[:, None]
    if not hasattr(pull_fast, "T"): pull_fast.T = cKDTree(s["X"]); pull_fast.Y = s["X"]
    L_ = pull_fast.T.query_ball_point(X, reach); n = np.array([len(l) for l in L_]); i = np.repeat(np.arange(len(X)), n); j = np.concatenate([np.asarray(l, int) for l in L_]); d = pull_fast.Y[j] - X[i]; r2 = np.maximum((d ** 2).sum(1), 1e-6); r = np.sqrt(r2); k = 1 / (r2 + soft ** 2) ** 1.5 - (erf(r / sm / 2 ** .5) / r - np.sqrt(2 / np.pi) / sm * np.exp(-r2 / 2 / sm ** 2)) / r2; t = d * (k * w[j])[:, None]
    return UN * (87.3 * vel(u, D) + G_ * RHO / nb * np.stack([np.bincount(i, t[:, a], len(X)) for a in range(3)], 1))
def turn(rng):
    while True:
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        if 2 * np.degrees(np.arccos(abs(q[0]))) > 30: break
    a, b, c, d = q; return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])
def set_pull(Q, e, how="W20"):
    """put pull sizes e (dict by set) into the sets and make each rule's column: effect at the disc's own pull less effect at the middle pull, in units of log a0"""
    m = np.median(np.concatenate([e[q.tag] for q in Q]))
    for q in Q:
        q.eA = e[q.tag]; q.le = np.log10(q.eA / m); q.LP = q.le / q.S
        for n, (r, f) in RULES.items(): setattr(q, n, (effect(r, q.d.lms.values, q.d.lmhi.values, f(q.eA), how) - effect(r, q.d.lms.values, q.d.lmhi.values, f(np.full(len(q.eA), m)), how)) / q.S)
    return Q
def soft_pull(k): z = np.load(PUB1 + ("/pull.npz" if k == .7 else f"/pull_soft{k:.0f}.npz")); return {t: np.linalg.norm(z[t], axis=1) for t in z.files}
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")   # added after the reading: the borrowed one wrote into SUR1's folder
