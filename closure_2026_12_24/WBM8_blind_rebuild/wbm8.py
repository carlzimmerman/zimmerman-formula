#!/usr/bin/env python3
"""WBM8 engine: made-up skies on the real pairs, orbit shapes from directions, orbit sizes from counts, the registered gamma, the reading.
Written from the rules of WBM2, WBM3, WBJ1 without sight of their programs. Information only; adopts nothing; no gate word moves;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
import wide_binary_pipeline as P
OUT = REPO / "_external_data" / "wbm8"
K = 4.74047
A0 = {"can": P.A0_CAN, "alt": P.A0_ALT}
TARGET = {"can": P.GAMMA_TARGET, "alt": P.GAMMA_TARGET_ALT}
SYS = {"U": {"can": 0.0412, "alt": 0.0300}, "R": {"can": 0.0200, "alt": 0.0279}}
CORN = np.log(np.array([0.6, 2.5, 8.0, 20.0]))
QED = np.array([0.3, 0.6, 1.2, 2, 3, 4.5, 7, 11, 30])
AGRID = np.array([-0.8, -0.4, 0, 0.5, 1, 1.5, 2, 2.5, 3, 4])
YR = 365.25 * 86400.0
T66 = 5.5 * YR


def load(smp):
    z = np.load(OUT / "pairs8.npz")
    D = {k.split("|p|")[1]: z[k] for k in z.files if k.startswith(smp + "|p|")}
    D["wide"] = not smp.startswith("c")
    D["uo"] = np.stack([-D["u"][:, 1], D["u"][:, 0]], 1)
    D["kd"] = K * D["d"] / 1e3                                          # km/s per mas/yr
    D["fin"] = 0.44428 * D["p1"] ** 1.5 * D["th"] ** -0.5
    D["vc"] = np.sqrt(P.G * D["M"] * P.MSUN / (D["s"] * P.KAU)) / 1e3
    D["gN"] = P.G * D["M"] * P.MSUN / (D["s"] * P.KAU) ** 2
    L11 = np.sqrt(D["ca"]); L21 = D["cx"] / L11
    D["L"] = (L11, L21, np.sqrt(np.maximum(D["cd"] - L21 ** 2, 0)))
    return D


class Size:
    """orbit sizes a^-x, x changing at 5 and 15 kAU without a jump; h = a p(a)"""
    def __init__(self, x=(1.6, 1.6, 1.6), amax=60.0, amin=0.05):
        g = np.linspace(np.log(amin), np.log(amax), 4001)
        x1, x2, x3 = x
        l5, l15 = np.log(5.0), np.log(15.0)
        h = (1 - x1) * np.minimum(g, l5) + (1 - x2) * (np.clip(g, l5, l15) - l5) + (1 - x3) * (np.maximum(g, l15) - l15)
        self.g, self.h, self.top = g, h, np.maximum.accumulate(h[::-1])[::-1]

    def acc(self, a, s):
        la = np.log(a)
        r = np.exp(np.interp(la, self.g, self.h) - np.interp(np.log(s / 2), self.g, self.top))
        return np.where((la >= self.g[0]) & (la <= self.g[-1]), r, 0.0)


def alpha_of(s, c):
    return np.interp(np.log(s), CORN, c)


def alpha_pub(s, c):
    return np.where(s < 3.2, c[0], np.where(s < 10, c[1], c[2]))


def translate(al, x, n=2000000):
    """the alpha that gives, with orbits weighted by size at one separation (law a^-x), the mean cos 2 psi that alpha al gives without that weight"""
    rng = np.random.default_rng(8)

    def q(al_, p):
        e = np.minimum(rng.random(n) ** (1 / (1 + al_)), 0.99); E = rng.uniform(0, 2 * np.pi, n); w = 1 - e * np.cos(E); b = np.sqrt(1 - e * e)
        X, Y, U, V = np.cos(E) - e, b * np.sin(E), -np.sin(E) / w, b * np.cos(E) / w
        c = rng.uniform(-1, 1, n); s = np.sqrt(1 - c * c); h = rng.uniform(0, 2 * np.pi, n); a1, a2 = s * np.cos(h), s * np.sin(h)
        r2 = X * X + Y * Y - (X * a1 + Y * a2) ** 2; v2 = U * U + V * V - (U * a1 + V * a2) ** 2
        d = X * U + Y * V - (X * a1 + Y * a2) * (U * a1 + V * a2); W_ = w * np.maximum(r2, 0) ** (0.5 * p)
        return np.sum(W_ * (2 * d * d / (r2 * v2) - 1)) / W_.sum()
    g = np.arange(0.4, 3.3, 0.2)
    return float(np.interp(q(al, 0.0), np.array([q(k, x - 1) for k in g]), g))


def kepler(M, e):
    E = M + e * np.sin(M) / (1 - np.sin(M + e) + np.sin(M))
    E = np.where(np.isfinite(E), E, M)
    lo, hi = np.zeros_like(M), np.full_like(M, 2 * np.pi)
    E = np.clip(E, lo, hi)
    for _ in range(40):
        f = E - e * np.sin(E) - M
        lo = np.where(f < 0, E, lo); hi = np.where(f >= 0, E, hi)
        En = E - f / (1 - e * np.cos(E))
        E = np.where((En > lo) & (En < hi), En, 0.5 * (lo + hi))
    return E


def hidden(s, M2, rng, slow=False):
    """published hidden third star (arXiv:2612.01848 by way of TRIP1's list): kick on the sky along two axes, km/s"""
    n = len(s); q, a, w = np.zeros(n), np.zeros(n), np.zeros(n); todo = np.arange(n)
    while len(todo):                                                    # masses and size; again until slow enough, if only slow ones are asked for
        m = len(todo); q[todo] = rng.uniform(0.02, 1, m)
        eo = np.minimum(rng.random(m) ** (1 / 2.3), 0.975)
        amax = np.maximum(0.342 * (1 - eo) ** 2, 0.01) * s[todo] * P.KAU
        a[todo] = np.exp(rng.uniform(np.log(0.1 * P.AU), np.log(amax)))
        w[todo] = np.sqrt(P.G * M2[todo] * (1 + q[todo]) * P.MSUN / a[todo] ** 3)
        todo = todo[2 * np.pi / w[todo] <= 30 * YR] if slow else todo[:0]
    fpb = np.abs(q ** 4 / (1 + q ** 4) - q / (1 + q))
    e = np.sqrt(rng.random(n)); m0 = rng.uniform(0, 2 * np.pi, n)
    E0, E1 = kepler(m0, e), kepler(np.mod(m0 + w * T66, 2 * np.pi), e)
    dx, dy = a * (np.cos(E1) - np.cos(E0)), a * np.sqrt(1 - e * e) * (np.sin(E1) - np.sin(E0))
    mag = fpb * np.hypot(dx, dy) / T66 / 1e3
    c = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); sn = np.sqrt(1 - c * c)
    return mag[:, None] * np.stack([sn * np.cos(ph), sn * np.sin(ph)], 1)


def sky(D, alpha, size, rng, grav=None, f=0.179, slow=False, precut=False, efix=False):
    """one made-up velocity vector per real pair (km/s, east and north). grav = None (Newton) or (gamma target, a0)"""
    n = len(D["s"]); out = np.full((n, 2), np.nan)
    hid = rng.random(n) < f
    todo = np.arange(n); efx = np.minimum(rng.random(n) ** (1 / (1 + alpha)), 0.99)
    for it in range(300):
        if not len(todo):
            break
        i = todo; m = len(i)
        eps = D["eps"][i] * rng.standard_normal(m)
        st = D["s"][i] * (1 + eps)
        e = efx[i] if efix else np.minimum(rng.random(m) ** (1 / (1 + alpha[i])), 0.99)
        E = rng.uniform(0, 2 * np.pi, m); cE, sE = np.cos(E), np.sin(E); w = 1 - e * cE; b = np.sqrt(1 - e * e)
        x, y = cE - e, b * sE
        c = rng.uniform(-1, 1, m); ph = rng.uniform(0, 2 * np.pi, m); sn = np.sqrt(1 - c * c)
        l = np.stack([sn * np.cos(ph), sn * np.sin(ph), c], 1)
        zr = x * l[:, 0] + y * l[:, 1]
        rho = np.sqrt(np.maximum(w * w - zr * zr, 1e-12))
        a = st / rho
        good = rng.random(m) * 2 < w                              # phase even in time
        good &= rng.random(m) < size.acc(a, st)
        g = np.flatnonzero(good)
        if not len(g):
            continue
        i, a, e, w, b, cE, sE, x, y, l, zr, rho, eps = [q_[g] for q_ in (i, a, e, w, b, cE, sE, x, y, l, zr, rho, eps)]
        m = len(i)
        Mt = D["M"][i] * (1 + 0.05 * rng.standard_normal(m))
        vk = np.sqrt(P.G * Mt * P.MSUN / (a * P.KAU)) / 1e3
        if grav is not None:
            gt = P.G * Mt * P.MSUN / (a * w * P.KAU) ** 2
            vk = vk * P.gamma_of_y(gt / grav[1], grav[0], P.y_extN(grav[1]))
        vx, vy = -sE / w * vk, b * cE / w * vk
        e1 = np.stack([x - zr * l[:, 0], y - zr * l[:, 1], -zr * l[:, 2]], 1) / rho[:, None]
        e2 = np.cross(l, e1)
        va, vb = vx * e1[:, 0] + vy * e1[:, 1], vx * e2[:, 0] + vy * e2[:, 1]
        v = va[:, None] * D["u"][i] + vb[:, None] * D["uo"][i]
        v -= D["Vp"][i] * (zr * a / 206.264806 / D["d"][i])[:, None]    # one star deeper than the other
        if precut:
            h = np.flatnonzero(rng.random(m) < f)
        else:
            h = np.flatnonzero(hid[i])
        if len(h):
            v[h] += hidden(D["s"][i[h]], D["M2"][i[h]], rng, slow)
        z1, z2 = rng.standard_normal(m), rng.standard_normal(m)
        L = D["L"]; kd = D["kd"][i]
        v = v / (1 + eps)[:, None] + kd[:, None] * np.stack([L[0][i] * z1, L[1][i] * z1 + L[2][i] * z2], 1)
        raw = v + D["pers"][i]; mu = raw / kd[:, None]; dm = np.hypot(mu[:, 0], mu[:, 1])
        sg = np.sqrt(D["ca"][i] * mu[:, 0] ** 2 + D["cd"][i] * mu[:, 1] ** 2) / dm
        ok = dm < D["fin"][i] + 2 * sg
        if D["wide"]:
            vt = dm * K * D["d0"][i] / 1e3 / D["vc0"][i]
            S2 = D["S"][i] ** 2 + D["fr2"][i] * (vt ** 2 - D["vt0"][i] ** 2)
            ok &= S2 <= (0.1 * np.maximum(1, vt / 2)) ** 2
        out[i[ok]] = v[ok]
        done = np.zeros(n, bool); done[i[ok]] = True
        todo = todo[~done[todo]]
    D["left"] = len(todo)
    return out


def q_of(D, v):
    p, t = np.sum(v * D["u"], 1), np.sum(v * D["uo"], 1)
    return (p * p - t * t) / (p * p + t * t)


# ------------------------------------------------------------------ shapes
def q_table(D, size, seed, nrep, **kw):
    rng = np.random.default_rng(seed)
    T = np.zeros((len(AGRID), len(D["s"])))
    for j, al in enumerate(AGRID):
        for _ in range(nrep):
            T[j] += np.nan_to_num(q_of(D, sky(D, np.full(len(D["s"]), al), size, rng, **kw)))
    return T / nrep


def q_bins(sets, vs):
    """mean q and error, 8 bins; sets = (wide, close) of one sample"""
    s = np.concatenate([D["s"] for D in sets]); q = np.concatenate([q_of(D, v) for D, v in zip(sets, vs)])
    ok = np.isfinite(q); b = np.clip(np.digitize(s, QED) - 1, 0, 7)
    return np.array([[q[ok & (b == k)].mean(), q[ok & (b == k)].std() / np.sqrt((ok & (b == k)).sum())] for k in range(8)])


def fit_shape(datas, setss, tabs):
    """datas: list (per sample) of q_bins; returns corners, covariance, chi2, model"""
    pre = []
    for sets, tb in zip(setss, tabs):
        s = np.concatenate([D["s"] for D in sets]); T = np.concatenate(tb, 1)
        cf = np.linalg.pinv(np.vander(AGRID, 6, increasing=True)) @ T   # smooth curve in alpha through the ten made-up tables
        pre.append((s, cf, np.clip(np.digitize(s, QED) - 1, 0, 7)))
    dat = np.concatenate([d[:, 0] for d in datas]); err = np.concatenate([d[:, 1] for d in datas])

    def model(c):
        o = []
        for s, cf, b in pre:
            al = np.clip(alpha_of(s, c), AGRID[0], AGRID[-1])
            q = sum(cf[k] * al ** k for k in range(cf.shape[0]))
            o.append(np.bincount(b, q, 8) / np.bincount(b, minlength=8))
        return np.concatenate(o)
    r = least_squares(lambda c: (model(c) - dat) / err, [1.2, 1.2, 1.2, 1.2], bounds=(-0.8, 4), diff_step=0.05)
    return r.x, np.linalg.inv(r.jac.T @ r.jac), 2 * r.cost, model(r.x)


def draw_corners(c, C, n, seed):
    return np.clip(np.random.default_rng(seed).multivariate_normal(c, C, n), -0.8, 4)


# ------------------------------------------------------------------ gamma
def model_medians():
    f = OUT / "model_medians.npz"
    if not f.exists():
        rng = np.random.default_rng(20261216)                           # as the pipeline's own main()
        pop = P.make_population(3_000_000, rng, dr4=True)
        a = P.model_medians(pop, P.A0_CAN, P.GRID, rng); b = P.model_medians(pop, P.A0_ALT, P.GRID, rng)
        np.savez(f, a0=a[0], a1=a[1], b0=b[0], b1=b[1])
    z = np.load(f)
    return {"can": (z["a0"], z["a1"]), "alt": (z["b0"], z["b1"])}


def gamma(gN, vt, foot, mod, seeds):
    ly = np.log10(gN / A0[foot]); o = []
    for k in seeds:
        md, sg, _ = P.bin_medians(ly, vt, boot=200, rng=np.random.default_rng(k))
        r = P.fit_gamma(md, sg, mod[foot], P.GRID); o.append((r[0], r[4]))
    return np.mean(o, 0)


def value(D, v, foot, mod, seeds):
    return gamma(D["gN"], np.hypot(v[:, 0], v[:, 1]) / D["vc"], foot, mod, seeds)[0]


def skies(Ds, corners, size, mod, n, seed, shape=alpha_of, **kw):
    """G[sample][grav][foot] arrays of n; corners = {sample: array n x k}; grav N, B. kw values may be dicts by sample"""
    G = {x: {"N": {"can": [], "alt": []}, "B": {"can": [], "alt": []}} for x in Ds}
    for x, D in Ds.items():
        k2 = {k: (v[x] if isinstance(v, dict) else v) for k, v in kw.items()}
        for i in range(n):
            al = shape(D["s"], corners[x][i]); sd = (4 if x == "U" else 5) * 10 ** 7 + seed * 10 ** 4 + i * 10
            v = sky(D, al, size, np.random.default_rng(sd), None, **k2)
            for ft in A0:
                G[x]["N"][ft].append(value(D, v, ft, mod, range(900, 904)))
                w = sky(D, al, size, np.random.default_rng(sd + 1 + (ft == "alt")), (TARGET[ft], A0[ft]), **k2)
                G[x]["B"][ft].append(value(D, w, ft, mod, range(900, 904)))
    return {x: {g: {ft: np.array(G[x][g][ft]) for ft in A0} for g in "NB"} for x in G}


def read(Gr, G, foot, which=("U", "R"), sysf=1.0, lower=0.0):
    """Gr = {sample: real value}; joint residuals, distances and share of the boost, as WBJ1 section 5"""
    sy = {x: SYS[x][foot] * sysf for x in which}
    sd = {x: np.sqrt(0.5 * (G[x]["N"][foot].var(ddof=1) + G[x]["B"][foot].var(ddof=1))) for x in which}
    w = {x: 1 / (sd[x] ** 2 + sy[x] ** 2) for x in which}; t = sum(w.values()); w = {x: w[x] / t for x in w}
    J = {g: sum(w[x] * G[x][g][foot] for x in which) for g in "NB"}
    j = sum(w[x] * Gr[x] for x in which); s = sum(w[x] * sy[x] for x in which)
    eN, eB = np.hypot(J["N"].std(ddof=1), s), np.hypot(J["B"].std(ddof=1), s)
    mN, mB = J["N"].mean(), J["B"].mean() - lower
    sep = mB - mN; e = np.sqrt(0.5 * (eN ** 2 + eB ** 2))
    return dict(zN=(j - mN) / eN, zB=(j - mB) / eB, share=(j - mN) / sep, err=e / sep, sep=sep / e, stat=np.sqrt(e * e - s * s) / sep,
                sky={x: (G[x]["N"][foot].mean(), G[x]["B"][foot].mean() - lower, sd[x]) for x in which})


def word(r):
    """WBM2's words from both footings"""
    def side(z):
        if all(abs(q["zN"]) < 2 and abs(q["zB"]) >= z for q in r.values()):
            return "NEWTON"
        if all(abs(q["zB"]) < 2 and abs(q["zN"]) >= z for q in r.values()):
            return "THE BOOST"
    if side(3):
        return "FAVOURS " + side(3)
    if side(2):
        return "LEANS " + ("NEWTON" if side(2) == "NEWTON" else "TO THE BOOST")
    return "CANNOT TELL"


# ------------------------------------------------------------------ sizes
SED = np.exp(np.linspace(np.log(2), np.log(60), 13))


def rho_draws(alpha, n=400000, seed=5):
    rng = np.random.default_rng(seed)
    e = np.minimum(rng.random(n) ** (1 / (1 + alpha)), 0.99); E = rng.uniform(0, 2 * np.pi, n)
    m = rng.random(n) * 2 < 1 - e * np.cos(E); e, E = e[m], E[m]
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    c = rng.uniform(-1, 1, len(e)); sn = np.sqrt(1 - c * c); ph = rng.uniform(0, 2 * np.pi, len(e))
    z = sn * (x * np.cos(ph) + y * np.sin(ph))
    return np.sqrt(np.maximum(x * x + y * y - z * z, 1e-12))


class Counts:
    def __init__(self, alpha):
        lr = np.log(rho_draws(alpha)); self.dl = 0.01
        self.la = np.arange(np.log(1.0), np.log(200.0), self.dl)
        # share of orbits of size a seen in each bin
        ls = np.log(SED); srt = np.sort(lr)
        cdf = lambda v: np.searchsorted(srt, v) / len(srt)
        self.Kb = np.array([cdf(ls[k + 1] - self.la) - cdf(ls[k] - self.la) for k in range(12)])

    def __call__(self, x):
        l5, l15 = np.log(5), np.log(15); g = self.la
        h = (1 - x[0]) * (np.minimum(g, l5) - l5) + (1 - x[1]) * (np.clip(g, l5, l15) - l5) + (1 - x[2]) * (np.maximum(g, l15) - l15)
        return np.einsum('ij,j->i', self.Kb, np.exp(h)) * self.dl

    def fit(self, raws, chs, out=None):
        """raws, chs: lists of counts and chance pairs in 12 bins; one law, one shared chance error"""
        err = [np.sqrt(np.maximum(r, 1) + (0.03 * r) ** 2) for r in raws]

        if out:                                                         # bins left out: (sample, bin)
            for i, k in out:
                err[i][k] = 1e9

        def f(p):
            m = self(p[:3]); o = [[p[3]]]
            for r, c, e, A in zip(raws, chs, err, p[4:]):
                o.append((np.exp(A) * m / m.sum() + c * (1 + 0.5 * p[3]) - r) / e)
            return np.concatenate(o)
        p0 = [1.6, 1.7, 1.8, 0] + [np.log(max((r - c).sum(), 10)) for r, c in zip(raws, chs)]
        r = least_squares(f, p0, x_scale=[1, 1, 1, 1] + [0.1] * len(raws)); C = np.linalg.inv(r.jac.T @ r.jac)
        return r.x[:3], np.sqrt(np.diag(C))[:3], 2 * r.cost, r.x[3]
