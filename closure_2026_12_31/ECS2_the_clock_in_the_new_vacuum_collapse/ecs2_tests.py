#!/usr/bin/env python3
"""ECS2: the tests N1 to N5 of FROZEN_CRITERIA.md, and three checks added for the proof (N6, N7, N8; see DEPARTURES.md).

Signs and constants only. Nothing here proves anything.
Units G = c = 1. Run:  nice -n 10 python3 ecs2_tests.py            (all tests)
                       nice -n 10 python3 ecs2_tests.py --sabotage  (two signs turned round; both must be seen)
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar

SAB = "--sabotage" in sys.argv
ok_all = True


def line(name, ok, text):
    global ok_all
    ok_all = ok_all and ok
    print(f"{'ok  ' if ok else 'MISS'}  {name}: {text}")


# ---------------------------------------------------------------- N1 known answers
def n1():
    T = quad(lambda s: 1 / np.sqrt(1 + s**4), 0, np.inf)[0]
    line("N1a", abs(T - 1.8540746773) < 1e-8, f"flat slice held at a point, far time {T:.10f} sqrt(C)")
    f = lambda r: -r**2 * np.sqrt(2 / r - 1)
    r = minimize_scalar(f, bounds=(1.01, 1.99), method="bounded", options=dict(xatol=1e-12))
    line("N1b", abs(-r.fun - 3 * np.sqrt(3) / 4) < 1e-10 and abs(r.x - 1.5) < 1e-5,
         f"largest pull of a hole {-r.fun:.8f} M^2 at R = {r.x:.6f} M (3 sqrt3/4 = {3*np.sqrt(3)/4:.8f})")

    # far time of the slice with pull C < Cmax:  T(C) = - PV int_{rC} C dr / ((1-2/r) sqrt(r^4 - 2 r^3 + C^2))
    # the e-folding time is  - dT / d ln(rC - 3/2)  as rC -> 3/2.  With r = rC + x^2 the root and the pole come out by hand.
    def T_of(rc):
        C = rc**2 * np.sqrt(2 / rc - 1)
        P3 = lambda r: r**3 + (rc - 2) * (r**2 + rc * r + rc**2)           # (r^4 - 2 r^3 + C^2) / (r - rC)
        x2 = np.sqrt(2 - rc)
        k = lambda x: -2 * C * (rc + x * x) / ((x + x2) * np.sqrt(P3(rc + x * x)))
        m = np.sqrt(rc - 1.5)
        a1 = quad(lambda x: k(x) / (x - x2), 0, 10 * m, limit=400, epsabs=1e-12, epsrel=1e-12)[0]
        a2 = quad(k, 10 * m, 3 * x2, weight="cauchy", wvar=x2, limit=400, epsabs=1e-12, epsrel=1e-12)[0]
        b = quad(lambda x: k(x) / (x - x2), 3 * x2, np.inf, limit=400, epsabs=1e-12, epsrel=1e-12)[0]
        return a1 + a2 + b
    d1, d2 = 1e-4, 1e-5
    ef = (T_of(1.5 + d2) - T_of(1.5 + d1)) / np.log(d1 / d2)
    line("N1c", abs(ef - 1.8371173) < 2e-3, f"slowing by e in {ef:.5f} M (3 sqrt6/4 = {3*np.sqrt(6)/4:.5f})")


# ---------------------------------------------------------------- N2 the engine on round slices
def solve_pot(Phi, pot, r0, r1, f0=1.0, z0=0.0, breaks=()):
    """(1/r^2) sqrt(Phi) (r^2 sqrt(Phi) f')' = pot f.  Returns the flux r^2 sqrt(Phi) f' far out divided by f(infinity),
    the integral of (Phi f'^2 + pot f^2) r^2 / sqrt(Phi) dr over f(infinity)^2, and the least and largest f / f(infinity)."""
    sgn = -1.0 if SAB else 1.0
    def rhs(r, y):
        s = np.sqrt(Phi(r))
        return [y[1] / (r * r * s), sgn * pot(r) * y[0] * r * r / s, y[1]**2 / (r * r * s) + pot(r) * y[0]**2 * r * r / s]
    pts = [r0] + [b for b in breaks if r0 < b < r1] + [r1]
    y = [f0, z0, 0.0]
    F = []
    for a, b in zip(pts[:-1], pts[1:]):
        s = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-11, atol=1e-14)
        y = s.y[:, -1]
        F.append(s.y[0])
    F = np.concatenate(F)
    finf = y[0] + y[1] / r1
    return y[1] / finf, y[2] / finf**2, F.min() / finf, F.max() / finf


def engine(Phi, Rsc, r0, breaks=(), f0=1.0, z0=0.0, r1=1e7):
    b, I, lo, hi = solve_pot(Phi, lambda r: Rsc(r) / 8, r0, r1, f0, z0, breaks)
    a = solve_pot(Phi, Rsc, r0, r1, f0, z0, breaks)[0] if z0 == 0.0 else np.nan
    return b, a, I, lo, hi


def n2():
    worst_b, worst_a = 0.0, 0.0
    rows = []
    # (a) even ball of cold matter at rest, radius a (units M = 1)
    for a in (2.02, 2.25, 3.0, 5.0, 10.0, 50.0):
        Phi = lambda r, a=a: 1 - 2 * np.where(r < a, (r / a)**3, 1.0) / r
        Rs = lambda r, a=a: np.where(r < a, 12 / a**3, 0.0)
        b, A, I, lo, hi = engine(Phi, Rs, 1e-6, (a,))
        rows.append((f"ball at rest, radius {a:g} M", b, A, I, lo, hi))
    # (b) ball in motion: pull C(r) = C (r/a)^p inside, and matter of even density rho >= 0 that makes up the mass
    def moving(a, C, p):
        s = lambda r: np.where(r < a, (r / a)**p, 1.0)
        Iin = lambda r: 1.5 * C**2 * r**(2 * p - 3) / (a**(2 * p) * (2 * p - 3))      # (3/2) int_0^r C^2/r^4 dr
        mrho = 1 - C**2 / (2 * a**3) - Iin(a)
        mu = lambda r: np.where(r < a, mrho * (r / a)**3 + Iin(r), 1 - C**2 / (2 * r**3))
        Phi = lambda r: 1 - 2 * mu(r) / r
        Rs = lambda r: np.where(r < a, 12 * mrho / a**3, 0.0) + 6 * (C * s(r))**2 / r**6
        rr = np.geomspace(1e-5, 50, 200001)
        return mrho, Phi(rr).min(), Phi, Rs
    cm = 3 * np.sqrt(3) / 4
    for a, C, p in ((6.0, 3.0, 4), (3.0, 2.0, 4), (2.0, 1.3, 4), (1.6, 1.35, 6)):
        mrho, pmin, Phi, Rs = moving(a, C, p)
        b, A, I, lo, hi = engine(Phi, Rs, 1e-3, (a,))
        rows.append((f"moving ball, a = {a:g} M, C = {C:g} M^2 (matter {mrho:.3f} M, least Phi {pmin:.3f})", b, A, I, lo, hi))
        assert mrho > 0 and pmin > 0
    # (c) late slices: a long neck near R = 1.5 M, pull just above 3 sqrt3/4, closed by matter inside a = 1.25 M
    for eps in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
        mrho, pmin, Phi, Rs = moving(1.25, cm * (1 + eps), 10)
        b, A, I, lo, hi = engine(Phi, Rs, 1e-2, (1.25, 1.5))
        rows.append((f"late slice, neck at 1.5 M, pull {1+eps:g} of the largest (matter {mrho:.3f} M, least Phi {pmin:.1e})", b, A, I, lo, hi))
        assert mrho > 0 and pmin > 0
    for t, b, A, I, lo, hi in rows:
        print(f"      {t}: b/M = {b:.6f}, a/M = {A:.6f}, integral form of b {I:.6f}, v from {lo:.4f} to {hi:.4f}")
        worst_b, worst_a = max(worst_b, b), max(worst_a, A)
    good = all(0 <= r[1] <= 0.5 + 1e-9 and 0 <= r[2] <= 4 + 1e-9 and r[2] <= 8 * r[1] + 1e-9 and r[5] <= 1 + 1e-9
               and abs(r[1] - r[3]) < 1e-5 for r in rows)
    line("N2a", good, f"regular slices: largest b/M = {worst_b:.5f} (must be <= 1/2), largest a/M = {worst_a:.5f} (<= 4), a <= 8b, identity holds")
    # (d) flat slice held at a point, C = 1, M = 0
    Phi = lambda r: 1 + 1 / r**4
    Rs = lambda r: 6 / r**6
    r0 = 1e-3
    b, _, I, lo, hi = engine(Phi, Rs, r0, (), f0=r0**1.5, z0=1.5 * r0**0.5, r1=1e6)
    line("N2b", b > 0.1, f"flat slice held at a point (M = 0): b = {b:.6f} sqrt(C) > 0 = M/2: the bound fails there, as it must")
    print(f"      a held slice of far time T would need M >= 2b = {2*b/1.8540747:.5f} T; turned round: T <= {1.8540747/(2*b):.4f} M")
    return b


# ---------------------------------------------------------------- N3 the identity for the tilt
def n3(seed=12):
    rng = np.random.default_rng(seed)
    eta = np.diag([-1.0, 1, 1, 1])
    worst, worst_flip = 0.0, 0.0
    for trial in range(40):
        nw = 5
        kk = rng.normal(size=(nw, 4)); ph = rng.uniform(0, 2 * np.pi, nw)
        A = rng.normal(size=(nw, 4, 4)); A = 0.03 * (A + A.transpose(0, 2, 1))
        kv = rng.normal(size=(3, 4)); pv = rng.uniform(0, 2 * np.pi, 3); Av = 0.1 * rng.normal(size=(3, 4))
        kf = rng.normal(size=(4, 3)); pf = rng.uniform(0, 2 * np.pi, 4); af = 0.12 * rng.normal(size=4)
        g = lambda X: eta + np.einsum("a,aij->ij", np.sin(kk @ X + ph), A)
        dg = lambda X: np.einsum("a,am,aij->mij", np.cos(kk @ X + ph), kk, A)
        Vf = lambda X: np.array([1.0, 0, 0, 0]) + np.sin(kv @ X + pv) @ Av
        dV = lambda X: np.einsum("a,am,ai->mi", np.cos(kv @ X + pv), kv, Av)
        f = lambda x: np.sin(kf @ x + pf) @ af
        df = lambda x: (np.cos(kf @ x + pf) * af) @ kf
        ddf = lambda x: -np.einsum("a,ai,aj->ij", np.sin(kf @ x + pf) * af, kf, kf)
        def normal(x):
            X = np.concatenate([[f(x)], x]); G = g(X)
            nl = np.concatenate([[-1.0], df(x)]); Gi = np.linalg.inv(G)
            nu = Gi @ nl; nn = nl @ nu
            n = nu / np.sqrt(-nn)
            if n[0] < 0: n = -n
            return X, G, Gi, n
        gam = lambda x: -(lambda q: Vf(q[0]) @ q[1] @ q[3])(normal(x))
        x = rng.normal(size=3)
        X, G, Gi, n = normal(x)
        D = dg(X)
        Gam = 0.5 * np.einsum("ma,abc->mbc", Gi, D.transpose(1, 0, 2) + D.transpose(1, 2, 0) - D)
        F = np.zeros((3, 4)); F[:, 0] = df(x); F[:, 1:] = np.eye(3)
        nl = G @ n
        K = -(nl[0] * ddf(x) + np.einsum("m,mab,ia,jb->ij", nl, Gam, F, F))
        V = Vf(X); ga = gam(x)
        W = V - ga * n
        h = F @ G @ F.T
        Tj = np.linalg.solve(h, F @ G @ W)
        nabV = F @ dV(X) + np.einsum("mab,ia,b->im", Gam, F, V)
        sgn = -1.0 if SAB else 1.0
        rhs = -K @ Tj - sgn * nabV @ G @ n
        hh = 1e-3
        lhs = np.array([(-gam(x + 2 * hh * e) + 8 * gam(x + hh * e) - 8 * gam(x - hh * e) + gam(x - 2 * hh * e)) / (12 * hh)
                        for e in np.eye(3)])
        worst = max(worst, np.abs(lhs - rhs).max())
        worst_flip = max(worst_flip, np.abs(lhs - (-K @ Tj + nabV @ G @ n)).max())
    line("N3", worst < 1e-6, f"d gamma = -K(e,V_tan) - g(nabla_e V, n), 40 random graphs in random metrics: worst miss {worst:.1e} (sign turned round: {worst_flip:.1e})")


# ---------------------------------------------------------------- N4 Vaidya: outgoing radiation
def n4():
    M, dm, w = 1.0, 0.3, 2.0
    for u0 in (-15.0, -30.0):
        m = lambda u: M - dm * 0.5 * (1 + np.tanh((u - u0) / w))
        mp = lambda u: -dm * 0.5 / w / np.cosh((u - u0) / w)**2
        # even slice u(r) from r = 6 outward, pull C0 there. P = r^2 (-F u' - 1)/sqrt(Q) = -C, Q = -F u'^2 - 2u'
        def up(r, u, C):
            F = 1 - 2 * m(u) / r; k = -C / r**2
            # (-F u' - 1) = k sqrt(-F u'^2 - 2 u'):  with X = -F u' - 1,  Q = (1 - X^2)/F
            X = k / np.sqrt(F + k * k)
            return -(X + 1) / F
        def rhs(r, y):
            u, C = y
            F = 1 - 2 * m(u) / r; q = up(r, u, C); Q = -F * q * q - 2 * q
            return [q, r * r * (-2 * mp(u) / r) * q * q / (2 * np.sqrt(Q))]
        s = solve_ivp(rhs, (6.0, 200.0), [0.0, 4.0], rtol=1e-11, atol=1e-12, dense_output=True, max_step=0.2)
        # independent check of trK = 0 from the geometry: trK = (1/r^2 sqrt Q) d/dr[...] is replaced by K_ll + 2 n^r/r with K_ll by differences
        def nvec(r):
            u, C = s.sol(r); F = 1 - 2 * m(u) / r; q = up(r, u, C); Q = -F * q * q - 2 * q
            # unit normal: n_mu ~ (1, -q) in (u, r); inverse metric g^{ur} = -1, g^{rr} = F
            nu, nr = 1.0, -q
            nU, nR = -nr, -nu + F * nr
            nn = nu * nU + nr * nR
            c = 1 / np.sqrt(-nn)
            if nU < 0: c = -c
            return np.array([nU, nR]) * c, np.array([q, 1.0]) / np.sqrt(Q), u, F, Q
        bad = 0.0
        for r in np.linspace(8, 190, 60):
            h = 2e-3
            (n, e, u, F, Q) = nvec(r)
            dn = (-nvec(r + 2*h)[0] + 8*nvec(r + h)[0] - 8*nvec(r - h)[0] + nvec(r - 2*h)[0]) / (12*h) / np.sqrt(Q)   # d n / dl
            Fu, Fr = -2 * mp(u) / r, 2 * m(u) / r**2
            # Christoffels of ds2 = -F du2 - 2 du dr (lower-index form):  G_uuu = -Fu/2, G_uur = G_uru = -Fr/2, G_ruu = Fr/2
            low_u = -0.5 * Fu * e[0] * n[0] - 0.5 * Fr * (e[0] * n[1] + e[1] * n[0])
            low_r = 0.5 * Fr * e[0] * n[0]
            dl = np.array([-F * dn[0] - dn[1] + low_u, -dn[0] + low_r])
            Kll = dl @ e
            bad = max(bad, abs(Kll + 2 * n[1] / r))
        C = s.sol(np.linspace(6, 200, 2000))[1]
        line(f"N4 (burst at u = {u0:g})", bad < 1e-6 and np.all(np.diff(C) > -1e-9) and C[-1] > C[0] + 1e-3,
             f"Vaidya: the slice is even to {bad:.0e}; its pull grows outward from {C[0]:.4f} to {C[-1]:.4f} M^2")


# ---------------------------------------------------------------- N5 a radiating far zone without symmetry
def n5():
    """h_ij(t,x) = int B_ij(w) G(t - w.x) dw / (2 pi), B transverse and trace-free for each w, G a bump of width 1:
    an exact solution of the linear vacuum equations (each w gives a plane wave), regular everywhere, no symmetry."""
    rng = np.random.default_rng(3)
    E = rng.normal(size=(3, 3)); E = E + E.T; E -= np.eye(3) * np.trace(E) / 3
    c1 = rng.normal(size=3)
    def B(w):                                  # w: (...,3)
        P = np.eye(3) - w[..., :, None] * w[..., None, :]
        PE = P @ E @ P
        tr = np.einsum("...ii->...", PE)
        return (PE - 0.5 * P * tr[..., None, None]) * (1 + 0.5 * (w @ c1))[..., None, None]
    G = lambda s: np.where(np.abs(s) < 1, np.exp(-1 / np.maximum(1 - np.minimum(s * s, 1 - 1e-12), 1e-12) + 1), 0.0)
    dG = lambda s: np.where(np.abs(s) < 1, G(s) * (-2 * s) / np.maximum(1 - np.minimum(s * s, 1 - 1e-12), 1e-12)**2, 0.0)
    xs, ws = np.polynomial.legendre.leggauss(60)
    def dh(t, x):
        """all first derivatives: d_mu h_ij (4,3,3)"""
        r = np.linalg.norm(x); n = x / r
        a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
        e1 = np.cross(n, a); e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
        lo, hi = max(-1.0, (t - 1) / r), min(1.0, (t + 1) / r)
        if lo >= hi: return np.zeros((4, 3, 3))
        mu = 0.5 * (hi - lo) * xs + 0.5 * (hi + lo); wm = 0.5 * (hi - lo) * ws
        ph = np.arange(12) * 2 * np.pi / 12
        sn = np.sqrt(np.maximum(1 - mu**2, 0))
        w = mu[:, None, None] * n + sn[:, None, None] * (np.cos(ph)[None, :, None] * e1 + np.sin(ph)[None, :, None] * e2)
        Bw = B(w)
        gg = dG(t - r * mu) * wm
        k = np.concatenate([np.ones(w.shape[:2] + (1,)), -w], axis=-1)
        return np.einsum("m,mpa,mpij->aij", gg, k, Bw) * (2 * np.pi / 12) / (2 * np.pi)
    dirs = rng.normal(size=(40, 3)); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    tab = []
    for r in (20.0, 80.0, 320.0, 1280.0):
        near = max(np.abs(dh(r + u, r * n)).max() for n in dirs for u in np.linspace(-0.9, 0.9, 7))
        off = max(np.abs(dh(0.5 * r, r * n)).max() for n in dirs[:12])
        tab.append((r, near * r, off * r**2))
    for r, a, b in tab: print(f"      r = {r:6.0f}: r |dh| near the cone {a:.4f};  r^2 |dh| at t = r/2 {b:.4f}")
    near = [a for _, a, _ in tab]
    line("N5a", max(near) / min(near) < 1.3, "the derivatives of the wave fall as 1/r near the light cone")
    # sum of |dh|^2 over the part of a slice that meets the wave.  (i) slices that are not steep there: on the ray n the slice is
    # t = rc + s (r - rc), slope s between -0.5 and 0.85, other on every ray; (ii) steep ones, slope 1 - 5/T, that follow the wave
    slopes = rng.uniform(-0.5, 0.85, len(dirs))
    def total(T, steep):
        """sum of |dh|^2 over the slice, and the largest sum of |dh| dr along one ray"""
        tot, ray = 0.0, 0.0
        for n, sl in zip(dirs, slopes):
            rc = 0.6 * T; sl = 1 - 5 / T if steep else sl
            lo, hi = max(0.2 * T, rc - 1 / (1 - sl)), min(T, rc + 1 / (1 - sl))
            r = np.linspace(lo, hi, 81); r = 0.5 * (r[1:] + r[:-1]); dr = (hi - lo) / 80
            sq = np.array([(np.abs(dh(rc + sl * (q - rc), q * n))**2).sum() for q in r])
            tot += (sq * r * r).sum() * dr * np.sqrt(1 - sl * sl) * 4 * np.pi / len(dirs)
            ray = max(ray, np.sqrt(sq).sum() * dr)
        return tot, ray
    raw = [(T, total(T, False), total(T, True)) for T in (100.0, 400.0, 1600.0)]
    res = [(T, a[0], b[0]) for T, a, b in raw]
    for T, a, b in res: print(f"      T = {T:6.0f}: sum of |dh|^2, slices not steep at the wave {a:10.2f};  measured on the light cone, slices that follow the wave {b / np.sqrt(1 - (1 - 5 / T)**2):10.2f}")
    line("N5b", max(a for _, a, _ in res) / min(a for _, a, _ in res) < 1.3 and res[2][2] / np.sqrt(1 - (1 - 5 / 1600)**2) > 8 * res[0][2] / np.sqrt(1 - (1 - 5 / 100)**2),
         "where a slice is not steep the sum of |dh|^2 over the wave stays bounded as T grows; only steep parts could make it grow like T")
    rays = [(T, T * a[1], b[1]) for T, a, b in raw]
    for T, a, b in rays: print(f"      T = {T:6.0f}: largest sum of |dh| dr along one ray: not steep {a:8.2f} / T;  slices that follow the wave {b:8.3f}")
    line("N5c", max(a for _, a, _ in rays) / min(a for _, a, _ in rays) < 1.3 and rays[2][2] > 0.5 * rays[0][2],
         "along each ray the sum of |dh| over a part that is not steep falls like 1/T (this is what step 2 of the proof uses); along steep parts it does not fall")


# ---------------------------------------------------------------- N6 the barrier, N7 the slope
def n6():
    """lower barrier w(r), r in units of T: w(2) = 0, w(infinity) = 0.95, w' = C/sqrt(r^4 + C^2) with the pull growing outward,
    C(r) = C0 + mu r^(1-k)/(1-k); its bending is then exactly mu r^(-2-k) > 0."""
    kap, mu = 0.4, 0.02
    Cr = lambda r, C0: C0 + mu * r**(1 - kap) / (1 - kap)
    wp = lambda r, C0: Cr(r, C0) / np.sqrt(r**4 + Cr(r, C0)**2)
    far = lambda C0: quad(wp, 2, 50, args=(C0,))[0] + quad(lambda s: wp(1 / s, C0) / s**2, 0, 1 / 50)[0]
    C0 = brentq(lambda c: far(c) - 0.95, 1e-3, 50)
    r = np.geomspace(2, 1e5, 4000); h = 1e-4 * r
    flux = lambda r: r * r * wp(r, C0) / np.sqrt(1 - wp(r, C0)**2)
    H = (flux(r + h) - flux(r - h)) / (2 * h) / r**2 * r**(2 + kap)
    w4 = quad(wp, 2, 4, args=(C0,))[0]
    line("N6a", abs(H - mu).max() < 1e-4 and w4 > 0.3, f"lower barrier: bending times r^(2+k) from {H.min():.5f} to {H.max():.5f} (mu = {mu}), slope at 2T {wp(2.0, C0):.3f}, height at 4T = {w4:.3f} T, not 0")
    # the first barrier written down in this lane, kept as a warning: w = w_C - mu (r^-k - 2^-k)
    C1 = 2.3; wq = lambda r: C1 / np.sqrt(r**4 + C1 * C1) + 0.05 * kap * r**(-kap - 1)
    fl = lambda r: r * r * wq(r) / np.sqrt(1 - wq(r)**2)
    H1 = (fl(r + h) - fl(r - h)) / (2 * h) / r**2
    print(f"      (the first barrier tried bends the wrong way near 2T: {H1.min():.4f}; replaced, see DEPARTURES.md)")
    # the same barrier in the field of a mass M = T/1000 (isotropic radius): sign of d/dr [A^2 r^2 a^2 W' / sqrt(A^2 - a^2 W'^2)]
    m = 1e-3
    A = lambda r: (1 + m / (2 * r))**2; al = lambda r: (1 - m / (2 * r)) / (1 + m / (2 * r))
    G = lambda r: A(r)**2 * r * r * al(r)**2 * wp(r, C0) / np.sqrt(A(r)**2 - al(r)**2 * wp(r, C0)**2)
    Hg = (G(r + h) - G(r - h)) / (2 * h) / r**2 * r**(2 + kap)
    line("N6b", Hg.min() > 0.5 * mu, f"the same barrier round a mass T/1000 still bends the right way: least {Hg.min():.5f}")


def n7():
    line("N7", abs(np.sqrt(3) / 2 - 0.8660254) < 1e-6, f"gamma <= 2 means slope <= {np.sqrt(3)/2:.4f}: t - r falls by at least {1-np.sqrt(3)/2:.4f} per unit of r")


# ---------------------------------------------------------------- N8 the far-zone bound out of the double-null form
def n8():
    """g = y^-2 h,  h = 2 f du dy + sig_AB (dth^A - b^A du)(dth^B - b^B du),  N = (d_u + b)/f,  L = -d_y,  V = N + (y^2/2) L.
    |nabla V| measured with g + 2 V V, for a boundary where the first y-derivatives exist (and the Hessian of y vanishes),
    for a rougher one (square-root terms), and for flat space."""
    import sympy as sp
    u, y, t1, t2 = X = sp.symbols("u y t1 t2", real=True)
    q = sp.diag(1, sp.sin(t1)**2)
    def S(k):
        a = sp.sin(k * u + t1) + sp.Rational(1, 3) * sp.cos(2 * t2 + k); c = sp.cos(u - k * t2) / 2
        return sp.Matrix([[a, c * sp.sin(t1)], [c * sp.sin(t1), (-a + sp.Rational(1, 5) * sp.sin(u + k)) * sp.sin(t1)**2]])
    F, b1, b2 = sp.sin(2 * u + t1) * sp.cos(t2), sp.cos(u + t2), sp.sin(u - t1)
    h32, h12 = sp.Rational(3, 2), sp.Rational(1, 2)
    cases = {
        "flat space": (sp.Integer(1), (0, 0), q * (1 - u * y / 2)**2),
        "derivatives up to the boundary": (1 + y**h32 * F, (y**h32 * b1, y**h32 * b2), q * (1 - u * y / 2)**2 + y * S(1) + y**h32 * S(2)),
        "square-root class": (1 + y**h12 * F, (y**h32 * b1, y**h32 * b2), q * (1 - u * y / 2)**2 + y**h12 * S(1)),
    }
    out = {}
    for name, (f, b, sig) in cases.items():
        b = sp.Matrix(b)
        h = sp.zeros(4)
        h[0, 1] = h[1, 0] = f
        bl = sig * b
        h[0, 0] = (b.T * sig * b)[0]
        for A in range(2):
            h[0, 2 + A] = h[2 + A, 0] = -bl[A]
            for B in range(2):
                h[2 + A, 2 + B] = sig[A, B]
        g = h / y**2
        V = sp.Matrix([1 / f, -y**2 / 2, b[0] / f, b[1] / f])
        gf = sp.lambdify(X, g, "mpmath"); dgf = [sp.lambdify(X, g.diff(x), "mpmath") for x in X]
        Vf = sp.lambdify(X, V, "mpmath"); dVf = [sp.lambdify(X, V.diff(x), "mpmath") for x in X]
        vals = []
        for yy in ("1e-2", "1e-3", "1e-4", "1e-5"):
            import mpmath as mp
            mp.mp.dps = 40
            pt = (mp.mpf("-1.3"), mp.mpf(yy), mp.mpf("1.1"), mp.mpf("0.7"))
            G, dG, v, dv = gf(*pt), [d(*pt) for d in dgf], Vf(*pt), [d(*pt) for d in dVf]
            Gi = G**-1
            Gam = [[[sum(Gi[m, e] * (dG[i][e, j] + dG[j][e, i] - dG[e][i, j]) for e in range(4)) / 2 for j in range(4)] for i in range(4)] for m in range(4)]
            DV = mp.matrix(4, 4)
            for i in range(4):
                for m in range(4):
                    DV[i, m] = dv[i][m] + sum(Gam[m][i][j] * v[j] for j in range(4))
            vl = G * v
            unit = (v.T * vl)[0]
            E = G + 2 * vl * vl.T; Ei = E**-1
            n2 = (Ei * DV * E * DV.T)
            vals.append((float(mp.mpf(yy)), float(mp.sqrt(sum(n2[i, i] for i in range(4)))), float(abs(unit + 1))))
        out[name] = vals
        print("      " + name + ": " + "; ".join(f"y = {a:.0e}: |nabla V| = {c:.3e}, over y {c / a:.3f}, over sqrt(y) {c / a**0.5:.4f}" for a, c, _ in vals))
    # the three lines for nabla V in section 3 of RESULT.md, as identities, at a point where nothing is small
    import mpmath as mp
    worst = mp.mpf(0)
    for name in ("derivatives up to the boundary", "square-root class"):
        f, b, sig = cases[name]
        b = sp.Matrix(b); h = sp.zeros(4); h[0, 1] = h[1, 0] = f; h[0, 0] = (b.T * sig * b)[0]
        for A in range(2):
            h[0, 2 + A] = h[2 + A, 0] = -(sig * b)[A]
            for B in range(2):
                h[2 + A, 2 + B] = sig[A, B]
        V = sp.Matrix([1 / f, -y**2 / 2, b[0] / f, b[1] / f])
        pt = (mp.mpf("-1.3"), mp.mpf("0.2"), mp.mpf("1.1"), mp.mpf("0.7"))
        num = lambda e: sp.lambdify(X, e, "mpmath")(*pt)
        def chris(met):
            G, D = num(met), [num(met.diff(x)) for x in X]; I = G**-1
            return G, [[[sum(I[m, e] * (D[i][e, j] + D[j][e, i] - D[e][i, j]) for e in range(4)) / 2 for j in range(4)] for i in range(4)] for m in range(4)]
        _, Gg = chris(h / y**2); H0, Gh = chris(h)
        v, dv = num(V), [num(V.diff(x)) for x in X]
        DV = [[dv[i][m] + sum(Gg[m][i][j] * v[j] for j in range(4)) for m in range(4)] for i in range(4)]
        yy, ff, bb = pt[1], num(f), num(b); dlf = [num(sp.diff(sp.log(f), x)) for x in (t1, t2)]; dyb = num(b.diff(y))
        sg = num(sig); si = sg**-1
        N = [1 / ff, mp.mpf(0), bb[0] / ff, bb[1] / ff]; L = [mp.mpf(0), mp.mpf(-1), mp.mpf(0), mp.mpf(0)]
        psi = -Gh[1][1][1]; ze = [Gh[1][1][2 + A] for A in range(2)]
        HAB = [[-Gh[1][2 + A][2 + B] for B in range(2)] for A in range(2)]
        chi = [[-sum(H0[2 + B, m] * Gh[m][2 + A][1] for m in range(4)) for B in range(2)] for A in range(2)]
        W = [(dlf[A] + sum(sg[A, B] * dyb[B] for B in range(2)) / ff) / 2 for A in range(2)]
        up = lambda w: [mp.mpf(0), mp.mpf(0)] + [sum(si[A, B] * w[B] for B in range(2)) for A in range(2)]
        lin = lambda *t: [sum(c * w[m] for c, w in t) for m in range(4)]
        left = [lin(*[(N[i], DV[i]) for i in range(4)]), lin(*[(L[i], DV[i]) for i in range(4)]), DV[2], DV[3]]
        right = [lin((yy**2 / 2, up(W))), lin((-psi, N), (1, up(ze)), (yy**2 * psi / 2, L))]
        for A in range(2):
            right.append(lin((1, up([HAB[A][B] + yy / 2 * sg[A, B] + yy**2 / 2 * chi[A][B] for B in range(2)])), (-ze[A], N), (yy**2 * ze[A] / 2, L)))
        worst = max([worst] + [abs(a - c) for p, q_ in zip(left, right) for a, c in zip(p, q_)])
    line("N8b", worst < 1e-30, f"the three lines for nabla V in section 3 of the page hold as identities: worst miss {float(worst):.0e}")
    fl, sm, ro = out["flat space"], out["derivatives up to the boundary"], out["square-root class"]
    good = all(c < 1e-25 for _, c, _ in fl) and abs(sm[-1][1] / sm[-1][0] / (sm[-2][1] / sm[-2][0]) - 1) < 0.05 \
        and abs(ro[-1][1] / ro[-1][0]**0.5 / (ro[-2][1] / ro[-2][0]**0.5) - 1) < 0.05 and all(e < 1e-30 for r in out.values() for *_, e in r)
    line("N8a", good, "V is a unit vector, constant in flat space; |nabla V| falls like y = 1/r when first derivatives exist at the boundary, like sqrt(y) in the rougher class")


if __name__ == "__main__":
    print("ECS2 tests" + (" WITH TWO SIGNS TURNED ROUND (must be seen)" if SAB else ""))
    n1(); n2(); n3(); n4()
    if not SAB:
        n5(); n6(); n7(); n8()
        print("ALL OK" if ok_all else "SOMETHING MISSED")
    else:
        print("the sabotage is seen where a line says MISS")
