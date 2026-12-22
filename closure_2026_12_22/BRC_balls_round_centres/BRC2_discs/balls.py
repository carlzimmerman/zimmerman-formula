"""BRC2: the energy of ../FROZEN_CRITERIA.md, own program (no law code from the quick look). Units kpc, km/s, Msun; pulls inside in units of a0.
A body is a set of cells (R, z, m) that is even in angle and in z, plus round shells. One centre, at the origin.
  python3 -B balls.py [MUTATE] -> checks.out, checks_MUTATE.out      MUTATE: H's deep end times 2/3; the point-mass check must fail, exit 1
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
G = 4.30091e-6; CONV = 1e6 / 3.0857e19; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; A0K = {f: a / CONV for f, a in FOOT.items()}      # (km/s)^2/kpc
RHOB = 0.0493 * 3 * (67.4e-3) ** 2 / (8 * math.pi * G); RHOM = RHOB * (1 + 5.41)          # cosmic means today, ordinary and all matter, Msun/kpc^3
Q, F3, XB, XM, SIGMA, LCUT = 0.5, 3.0, 100.0, 1.0, 0.05, 0.03                              # set by hand: power, blur s = r^2/F3, X of T1 and T2, sigma, L in kpc
np.seterr(all="ignore")
law = lambda b: 0.5 * b + np.sqrt(0.25 * b * b + b)
xlaw = lambda b: 2 * b / np.maximum(b + np.sqrt(b * b + 4 * b), 1e-300)                    # law(b) - b without cancellation


class Kernel:
    """K(y) for a term whose energy density is (a0^2 r^2/G) Int [K ..] dy, solved so that a lone point mass feels target(y) with the push from D counted:
    K + push = target, push(y) = q sqrt(2F) Int t^-1/2 (1 - t) exp(-t) W(2 t y/F) dt, W(y) = Int_0^y K / y. K is never below zero."""
    def __init__(s, target, q=Q, F=F3, floor=False, mut=False, dx=0.02):
        s.q, s.F = q, F; s.x = np.arange(math.log(1e-13), math.log(1e10), dx); s.y = np.exp(s.x); s.tgt = target(s.y); K = s.tgt.copy()
        lt = np.arange(math.log(1e-14), math.log(60.), 0.04); t = np.exp(lt); s.lt, s.w = lt, 0.04 * np.sqrt(t) * (1 - t) * np.exp(-t) * q * math.sqrt(2 * F)
        for s.n in range(400):
            new = s.tgt - s.push(K)
            if floor: new = np.maximum(new, 0)
            d = np.abs(new - K).max() if floor else np.abs(new / np.maximum(s.tgt, 1e-300) - 1 * K / np.maximum(s.tgt, 1e-300))[300:-300].max(); K = 0.5 * (K + new)
            if d < 1e-10: break
        if mut: K = K * (2 / 3 + s.y / (1 + s.y) / 3)
        s.K = K; s.I = s.cum(K); s.left = K + s.push(K) - s.tgt; s.high = float(np.interp(math.log(1e9), s.x, K))
        d = np.sign(np.diff(np.where(s.y < 1e6, K, K[np.searchsorted(s.y, 1e6)]))); j = [0]; cur = d[0]                                     # stretches that rise or fall (waves above 1e6 a0 are under 1 per cent and are ironed out)
        for i_, v in enumerate(d):
            if v != 0 and cur != 0 and v != cur: j.append(i_)
            if v != 0: cur = v
        s.K = K = np.where(s.y < 1e6, K, K[np.searchsorted(s.y, 1e6)]); s.I = s.cum(K); s.br = list(zip(j, j[1:] + [len(K) - 1]))
    def cum(s, K):
        yK = s.y * K; g = np.zeros_like(K); a, b = yK[:-1], yK[1:]; ok = (a > 0) & (b > 0); p = np.where(ok, np.log(np.maximum(b, 1e-300) / np.maximum(a, 1e-300)), 0.); d = s.x[1] - s.x[0]
        g[1:] = np.where(ok & (np.abs(p) > 1e-6), (b - a) / np.where(np.abs(p) > 1e-6, p, 1.) * d, .5 * (a + b) * d); return np.cumsum(g) + yK[0] / 1.5
    def push(s, K):                                                                          # W on an even grid in ln y, so the sum over t is one convolution (weights split between grid neighbours)
        W = s.cum(K) / s.y; d = s.x[1] - s.x[0]; u = (s.lt + math.log(2 / s.F)) / d; j = np.floor(u).astype(int); n0, n1 = -j.min(), j.max() + 1; c = np.zeros(n0 + n1 + 1); np.add.at(c, j + n0, s.w * (1 - (u - j))); np.add.at(c, j + n0 + 1, s.w * (u - j))
        E = np.concatenate([W[0] * np.exp(-.5 * d * np.arange(n0, 0, -1)), W, np.full(n1, W[-1])]); return np.convolve(E, c[::-1], "valid")
    def at(s, T, x, lo, hi):                                                                 # below the grid a power law, above it the end value
        return np.where(x < s.x[0], T[0] * np.exp(lo * (x - s.x[0])), np.where(x > s.x[-1], hi, np.interp(x, s.x, T)))
    def k(s, y): return s.at(s.K, np.log(np.maximum(y, 1e-300)), 0.5, s.K[-1])
    def i(s, y): x = np.log(np.maximum(y, 1e-300)); return np.where(x < s.x[0], s.I[0] * np.exp(1.5 * (x - s.x[0])), np.where(x > s.x[-1], s.I[-1] + s.K[-1] * (np.exp(np.minimum(x, 700)) - s.y[-1]), np.interp(x, s.x, s.I)))
    def beside(s, yb, t):
        """[K(yb) - t]_+ and Int_0^yb [K - t]_+ dy. K rises, then falls and rises again in ever smaller waves: each rising or falling stretch is cut at its own root"""
        yb, t = np.broadcast_arrays(np.asarray(yb, float), np.asarray(t, float)); J = np.zeros(yb.shape); s.open = np.zeros(yb.shape)                    # s.open: how much of y is open
        for lo, hi in s.br:
            K, y = s.K[lo:hi + 1], s.y[lo:hi + 1]; up = K[-1] >= K[0]; o = np.interp(t, K, y) if up else np.interp(t, K[::-1], y[::-1])
            if lo == 0: o = np.where(t <= K[0], (np.maximum(t, 0) / max(K[0], 1e-300)) ** 2 * y[0], o)
            a, b = (o, y[-1]) if up else (y[0], o)
            if up: a = np.where(t >= K[-1], y[-1], a)
            else: b = np.where(t >= K[0], y[0], b)
            if lo == 0 and not up: a = 0.
            if hi == len(s.y) - 1: b = np.where(b >= y[-1], np.inf, b)
            b = np.minimum(b, yb); on = b > a; b = np.where(on, b, 1.); a = np.where(on, a, 1.); s.open += b - a; J += np.where(on, s.i(b) - np.where(a > 0, s.i(a), 0.) - t * (b - a), 0.)
        return np.maximum(s.k(yb) - t, 0), np.maximum(J, 0)


_KS = {}
def kernels(q=Q, F=F3, sigma=SIGMA, mut=False):
    k = (q, F, sigma, mut)
    if k not in _KS:
        _KS[k] = (Kernel(xlaw, q, F, mut=mut), Kernel(lambda y: np.maximum(law(sigma * y) - y, 0), q, F, floor=True) if sigma else None)
    return _KS[k]


def rgrid(L, hi, d=0.02): n = int(math.ceil(math.log(hi / L) / d)); return L * np.exp(np.linspace(0, math.log(hi / L), n + 1))
def wts(r): d = math.log(r[1] / r[0]); w = r * d; w[0] *= .5; w[-1] *= .5; return w


def moments(R, z, ms, r, F=F3, chunk=64):
    """Sum m e^(-x^2/2s) times 1, R^2, z^2 at the centre for s = r^2/F; ms: one mass array, or a list on the same cells (then first index = which)"""
    one = not isinstance(ms, (list, tuple)); ms = [np.asarray(m, float).ravel() for m in ([ms] if one else ms)]; k = np.any([m != 0 for m in ms], axis=0); R2, z2 = np.asarray(R, float).ravel()[k] ** 2, np.asarray(z, float).ravel()[k] ** 2
    B = np.vstack([x for m in ms for x in (m[k], m[k] * R2, m[k] * z2)]).T; x2 = R2 + z2; out = np.zeros((B.shape[1], len(r)))
    for i in range(0, len(r), chunk): out[:, i:i + chunk] = (np.exp(-x2[None] * F / 2 / r[i:i + chunk, None] ** 2) @ B).T
    return out if one else out.reshape(len(ms), 3, len(r))


def shellmoments(a, m, r, F=F3):
    e = np.exp(-a[None] ** 2 * F / 2 / r[:, None] ** 2); return np.array([e @ m, e @ (m * a * a * 2 / 3), e @ (m * a * a / 3)])


class Term:
    """one term round one centre. M: mass that drives, C: cold mass beside it (zero for T2), both inside r; mom: moments of the matter the term reads."""
    def __init__(s, r, M, C, mom, ker, a0, X, rhom, q=Q, F=F3):
        s.r, s.q, s.F, s.a0 = r, q, F, a0; s2 = r * r / F; S = np.maximum(mom[0], 1e-300); s.AR = 1 - mom[1] / S / (2 * s2); s.Az = 1 - mom[2] / S / s2; f = 1.0 if not X else S * (2 * math.pi * s2) ** -1.5; f = f / (f + X * rhom) if X else 1.0 + 0 * r
        s.f = f; s.ok = (s.AR > 1e-12) & (s.Az > 1e-12) & (mom[0] > 0); AR, Az = np.where(s.ok, s.AR, 1.), np.where(s.ok, s.Az, 1.); s.D = np.where(s.ok, (AR * AR * Az) ** q * f ** 1.5, 0.); s.AR_, s.Az_ = AR, Az
        yb, t = G * M / r ** 2 / a0, G * C / r ** 2 / a0; s.p, i = ker.beside(yb, t); s.V = i * a0 * a0 * r * r / G; s.open = ker.open * a0; s.S, s.s2 = S, s2; s.w = wts(r); s.energy = -(s.w * s.D * s.V).sum()
    def pull(s, R, z=0., parts=False):
        """inward pulls (toward the axis, toward the plane)"""
        R, z = np.broadcast_arrays(np.atleast_1d(np.asarray(R, float)), np.atleast_1d(np.asarray(z, float))); x = np.sqrt(R * R + z * z); d = np.where(x >= s.r[0], np.interp(np.log(x), np.log(s.r), s.D * s.p), 0.) * s.a0
        R_, z_ = R[:, None], z[:, None]; k = s.w * s.D * s.V / s.S * np.exp(-(R_ ** 2 + z_ ** 2) / 2 / s.s2) / s.s2; B = s.q * (2 * (1 - R_ ** 2 / 2 / s.s2) / s.AR_ + (1 - z_ ** 2 / s.s2) / s.Az_ - 3) + 1.5 * (1 - s.f)
        pR, pz = R * (k * (B + 2 * s.q / s.AR_)).sum(1), z * (k * (B + 2 * s.q / s.Az_)).sum(1)
        return ((d * R / x, d * z / x), (pR, pz)) if parts else (d * R / x + pR, d * z / x + pz)


def plummer_total(y, L, r_eval, a0=1.0, sigma=SIGMA, q=Q, F=F3, X=(0., 0.), ks=None, parts=False, n=700, dr=0.02, hi=3e4):
    """a Plummer body of scale 1 with g_N/a0 = y at the scale (G M = y a0), alone, no cold matter; the sums start at L (in scales). a0 = 1 units"""
    kb, km = ks or kernels(q, F, sigma); a = np.concatenate([[0.], np.geomspace(1e-3, 3e3, n)]); m = np.diff(a ** 3 / (1 + a * a) ** 1.5) * y / G; m[-1] += y / G - m.sum(); am = np.sqrt(np.maximum(a[1:] * a[:-1], .6 * a[1:] ** 2 * (a[:-1] == 0)))
    r = rgrid(max(L, 2e-3), hi, dr); M = y / G * r ** 3 / (1 + r * r) ** 1.5; mom = shellmoments(am, m, r, F); T = [Term(r, M, 0 * r, mom, kb, a0, X[0], RHOB, q, F)]
    if km is not None: T.append(Term(r, M, 0 * r, mom, km, a0, X[1], RHOM, q, F))
    gN = y * r_eval / (1 + r_eval ** 2) ** 1.5; p = [t.pull(r_eval, 0., parts) for t in T]
    return gN, p if parts else [q_[0] for q_ in p]


if __name__ == "__main__":
    MUT = "MUTATE" in sys.argv[1:]; O = open(os.path.join(HERE, f"checks{'_MUTATE' if MUT else ''}.out"), "w"); BAD = 0
    def P(t): print(t, flush=True); print(t, file=O, flush=True)
    def ck(ok, t):
        global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + t)
    P("BRC2 checks of the law's program." + (" MUTATE: H's deep end times 2/3." if MUT else "") + " kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    kb, km = kernels(mut=MUT); at = [1e-6, 1e-4, 1e-2, 1., 1e2, 1e4]; P("H over law(b) - b at b/a0 = 1e-6, 1e-4, .01, 1, 100, 1e4: " + ", ".join(f"{kb.k(np.array(v)) / xlaw(v):.4f}" for v in at))
    if not MUT: ck(abs(kb.high * (1 + Q * math.sqrt(6) * (math.gamma(.5) - math.gamma(1.5))) - 1) < 2e-3, f"high end by hand: H = a0/{1 + Q * math.sqrt(6) * (math.gamma(.5) - math.gamma(1.5)):.4f}, program {kb.high:.4f} at 1e9 a0 (it swings round that value in waves that die out)")
    # a lone point mass through the body program, X = 0
    x = np.geomspace(1e-2, 1e3, 41); r = rgrid(1e-4, 1e6, .02); one = np.ones_like(r); T = Term(r, one / G, 0 * r, np.array([one / G, 0 * r, 0 * r]), kb, 1., 0., RHOB); e = np.abs(T.pull(x)[0] / xlaw(1 / x ** 2) - 1); ck(e.max() < 1e-3, f"T1, lone point mass: law(b) - b for g_N/a0 1e-6 to 1e4, largest error {e.max():.1e}")
    e = np.abs(T.pull(x * .6, x * .8)[1] / xlaw(1 / x ** 2) / .8 - 1); ck(e.max() < 1e-3, f"the same off the plane, pull toward the plane: {e.max():.1e}")
    T2 = Term(r, one / G, 0 * r, np.array([one / G, 0 * r, 0 * r]), km, 1., 0., RHOM); x2 = np.geomspace(1, 300, 33); tg = np.maximum(law(SIGMA / x2 ** 2) - 1 / x2 ** 2, 0); g = T2.pull(x2)[0]; ys = SIGMA / (1 - SIGMA); far = 1 / x2 ** 2 < .55 * ys; e = np.abs(g / np.maximum(tg, 1e-300) - 1)[far]
    P(f"T2 opens for a point mass where g_N is under sigma/(1 - sigma) = {ys:.4f} a0"); ck(e.max() < 5e-3, f"T2, lone point mass well outside that: law(sigma b) - b, largest error {e.max():.1e}")
    P(f"     T2's leak inside, where nothing is wanted: at most {km.left.max() :.4f} a0, {np.max(km.left / km.y):.3f} of Newton's pull, largest at g_N/a0 {km.y[np.argmax(km.left / km.y)]:.3f}; H2's excess is zero from g_N/a0 {km.y[np.argmax((km.K <= 0) & (km.y > 1e-3))]:.4f} up")
    # stronger pull wins for a point mass beside cold matter spread evenly in ln r is not a round number; check V against direct sums instead
    rng = np.random.default_rng(1); ok = 0.
    for _ in range(200):
        yb, t = 10 ** rng.uniform(-4, 3), 10 ** rng.uniform(-4, .3) * .4; yy = np.linspace(0, yb, 200001)[1:]; d = np.maximum(kb.k(yy) - t, 0).sum() * yb / 200000; v = float(kb.beside(np.array(yb), np.array(t))[1]); ok = max(ok, abs(v - d) / max(float(kb.i(np.array(yb))), 1e-300))
    ck(ok < 1e-3, f"energy density beside cold matter against direct sums, 200 random pairs: {ok:.1e} of the full one")
    # an off-round body with cold matter: pull = slope of the energy, everything on (X, D, V), T1 and T2
    a0 = 2890.; R, z = np.meshgrid(np.geomspace(.05, 20, 60), np.geomspace(.02, 2, 24), indexing="ij"); m = np.exp(-R / 2.5 - z / .3) * R * np.gradient(np.geomspace(.05, 20, 60))[:, None] * np.gradient(np.geomspace(.02, 2, 24))[None]; m = m / m.sum() * 2e10; hole = np.where(R < 2, .1, 1.) * m
    r = rgrid(.05, 5e3, .01); ha = np.geomspace(.05, 200, 400); hm = np.gradient(1.5e11 * (np.log1p(ha / 20) - ha / (20 + ha)) / 1.5)
    def terms(cells, extra=None):
        Rc, zc, mc = cells; mo = moments(Rc, zc, mc, r); rr = np.sqrt(Rc ** 2 + zc ** 2).ravel(); o = np.argsort(rr); edge = lambda r_, a_, m_: np.interp(np.log(r_), np.log(a_), np.cumsum(m_), left=0.)
        Mb = edge(r, rr[o], mc.ravel()[o]); C = edge(r, ha, hm); return mo, Mb, C
    for lab, cells in (("disc", (R, z, m)), ("disc with a hole", (R, z, hole))):
        mo, Mb, C = terms(cells); hmo = shellmoments(ha, hm, r); w = []
        for kind in (0, 1):
            if kind == 0: mk = lambda dM, dm: Term(r, Mb + dM, C, mo + dm, kb, a0, XB, RHOB)
            else: mk = lambda dM, dm: Term(r, Mb + C + dM, 0 * r, mo + hmo + dm, km, a0, XM, RHOM)
            T0 = mk(0, 0)
            for (Rp, zp) in ((3., 0.), (8., 1.1), (15., 0.)):
                mu = 2e4; h_ = .03; U = lambda Rq, zq: [mk(sg * mu * .5 * (1 + np.tanh((np.log(r) - math.log(math.hypot(Rq, zq))) / .03)), sg * moments(np.array([Rq]), np.array([zq]), np.array([mu]), r)).energy for sg in (1, -1)]
                n = math.hypot(Rp, zp); a, b = U(Rp * (1 + h_ / 2), zp * (1 + h_ / 2)), U(Rp * (1 - h_ / 2), zp * (1 - h_ / 2)); num = ((a[0] - a[1]) - (b[0] - b[1])) / (2 * mu * h_ * n); g = T0.pull(Rp, zp); an = (g[0][0] * Rp + g[1][0] * zp) / n; w.append((num, an, abs(num / an - 1) if abs(an) > 1e-3 * a0 * .02 else abs(num - an) / (a0 * .02)))
        ck(max(q_[2] for q_ in w) < .01, f"{lab} beside a halo: pull outward from the energy's slope for an added speck against the formula, T1 then T2, three places: " + ", ".join(f"{q_[0]:.3f}/{q_[1]:.3f}" for q_ in w) + " (km/s)^2/kpc")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
