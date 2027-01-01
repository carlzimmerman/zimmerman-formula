"""RFF1 second script, other methods (section 8 of the page). Same author, not blind.

    python3 -B rff1_check2.py FOOTING

Lapse: Nystrom solution of the integral equation N = 1 - Int G (Q - Q0) N with the periodic Green's function of
-d^2 + Q0, no finite differences. Separatrix: sheets moved by a fourth-order Runge-Kutta step (the first script uses
leapfrog), lapse by Fourier transform. Jump conditions: plain root-finding from random starts on random states.
a0 does not enter; it is printed. Information only; adopts nothing; no gate word moves.
"""
import sys
import numpy as np
from scipy.optimize import fsolve

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, C, MPC = 6.674e-11, 2.998e8, 3.0857e22
H0 = 70e3 / MPC
RHO_BAR = 0.3 * 3 * H0**2 / (8 * np.pi * G)


def green(x, q0, L):
    s = np.sqrt(q0)
    return np.cosh(s * (np.abs(x) - L / 2)) / (2 * s * np.sinh(s * L / 2))


def nystrom(n, q0=10.0, L=1.0, xc=0.3, width=0.1, amp=1.0):
    edges = np.linspace(0, L, n + 1)
    xm = 0.5 * (edges[:-1] + edges[1:])
    a = np.clip(edges[:-1] - xc, 0, width)
    b = np.clip(edges[1:] - xc, 0, width)
    w = q0 * (amp * 2 * (np.sqrt(b) - np.sqrt(a)) - (L / n) * 2 * amp * np.sqrt(width) / L)  # Int over cell of Q - Q0
    dx = (xm[:, None] - xm[None, :] + L / 2) % L - L / 2
    K = green(dx, q0, L) * w[None, :]
    N = np.linalg.solve(np.eye(n) + K, np.ones(n))
    return xm, N, w


def slope(xe, xm, N, w, q0=10.0, L=1.0):
    """N'(x) = -Int G'(x - x') (Q - Q0) N dx', G' bounded: evaluated at points xe."""
    s = np.sqrt(q0)
    dx = (xe[:, None] - xm[None, :] + L / 2) % L - L / 2
    Gp = np.sign(dx) * s * np.sinh(s * (np.abs(dx) - L / 2)) / (2 * s * np.sinh(s * L / 2))
    return -(Gp * (w * N)[None, :]).sum(axis=1)


def part_lapse():
    print("lapse, Nystrom:")
    res = {}
    for n in (2000, 4000, 8000):
        xm, N, w = nystrom(n)
        res[n] = (xm, N, w)
        print(f"  n = {n}: min N {N.min():.7f}, max N {N.max():.7f}")
    xm, N, w = res[8000]
    N4 = res[4000][1]
    print(f"  n = 4000 against 8000 (cell pairs): {np.max(np.abs(N.reshape(-1, 2).mean(axis=1) - N4) / N4):.2e}")
    jumps = []
    for d in (1e-2, 1e-3, 1e-4):
        sl = slope(np.array([0.3 - d, 0.3 + d]), xm, N, w)
        jumps.append(sl[1] - sl[0])
        print(f"  slope jump across 0.3 -+ {d:g}: {sl[1] - sl[0]:+.5e}")
    print(f"  fall per factor 10: {jumps[0] / jumps[1]:.3f}, {jumps[1] / jumps[2]:.3f}")
    ok = jumps[0] / jumps[1] >= 2.5 and jumps[1] / jumps[2] >= 2.5
    print("  word:", "CLOCK SINGLE-VALUED AT A FOLD" if ok else "CLOCK FOLDS")
    # maximum principle on random sources nowhere below their background
    rng = np.random.default_rng(7)
    worst = -1.0
    for _ in range(50):
        n = 400
        xm = (np.arange(n) + 0.5) / n
        w = rng.random(n) ** 3 * 50 / n
        dx = (xm[:, None] - xm[None, :] + 0.5) % 1 - 0.5
        N = np.linalg.solve(np.eye(n) + green(dx, 10.0, 1.0) * w[None, :], np.ones(n))
        worst = max(worst, N.max())
    print(f"  maximum principle, 50 random sources >= background: largest N {worst:.6f} (<= 1)")
    return ok


def accel(x, mu):
    o = np.argsort(x, kind="stable")
    cm = np.cumsum(mu[o]) - 0.5 * mu[o] - mu.sum() / 2
    g = np.empty_like(x)
    g[o] = -4 * np.pi * G * (cm - RHO_BAR * x[o])
    return g


def part_separatrix(ns=2048):
    print("separatrix, RK4 sheets, Fourier lapse:")
    L = MPC
    eps = 0.5
    om = np.sqrt(4 * np.pi * G * RHO_BAR)
    tc = np.arccosh(1 / eps) / om
    k = 2 * np.pi / L
    q = (np.arange(ns) + 0.5) * L / ns - L / 2
    mu = np.full(ns, RHO_BAR * L / ns)
    t0 = 0.97 * tc
    x = q - eps * np.cosh(om * t0) * np.sin(k * q) / k
    v = -eps * om * np.sinh(om * t0) * np.sin(k * q) / k
    order = np.argsort(x, kind="stable")
    crossed = np.zeros(ns, bool)
    dt = tc / 15000
    snaps = {}
    while crossed.mean() < 0.6:
        k1x, k1v = v, accel(x, mu)
        k2x, k2v = v + 0.5 * dt * k1v, accel(x + 0.5 * dt * k1x, mu)
        k3x, k3v = v + 0.5 * dt * k2v, accel(x + 0.5 * dt * k2x, mu)
        k4x, k4v = v + dt * k3v, accel(x + dt * k3x, mu)
        x = x + dt * (k1x + 2 * k2x + 2 * k3x + k4x) / 6
        v = v + dt * (k1v + 2 * k2v + 2 * k3v + k4v) / 6
        o = np.argsort(x, kind="stable")
        if not np.array_equal(o, order):
            mv = np.nonzero(o != order)[0]
            crossed[np.unique(np.concatenate([o[mv], order[mv]]))] = True
            order = o
        for tg in (0.1, 0.3, 0.5):
            if tg not in snaps and crossed.mean() >= tg:
                snaps[tg] = (x.copy(), v.copy(), crossed.copy())
    allok = True
    ng = 4096
    kk = 2 * np.pi * np.fft.fftfreq(ng, d=L / ng)
    q0 = 4 * np.pi * G * RHO_BAR / C**2
    for tg in (0.1, 0.3, 0.5):
        xs, vs, cr = snaps[tg]
        feed = (~cr) & crossed
        b2 = (vs / C) ** 2
        wgt = mu * (1 + b2) / (1 - b2)
        dens, _ = np.histogram(xs, bins=ng, range=(-L / 2, L / 2), weights=wgt)
        dens = dens / (L / ng)
        dq = 4 * np.pi * G * (dens - RHO_BAR) / C**2
        dN = np.real(np.fft.ifft(-np.fft.fft(dq) / (kk**2 + q0)))        # first order in Q - Q0 (it is 1e-8 of Q0 L^2)
        xg = (np.arange(ng) + 0.5) * L / ng - L / 2
        for norm in ("A", "B"):
            d = dN if norm == "A" else dN - dN.mean()
            r = np.interp(xs, xg, d, period=L) - b2 / 2
            ff = np.mean(r[feed] >= 0)
            ft = np.mean(r[cr] < 0)
            allok &= ff >= 0.95 and ft >= 0.95
            print(f"  crossed {tg}: norm {norm}: falling with rate >= 1 {ff:.4f} ({feed.sum()} sheets), trapped with rate < 1 {ft:.4f}")
    print("  word:", "SEPARATES" if allok else "DOES NOT SEPARATE")


def part_jump():
    print("jump conditions, root-finding from random starts:")
    rng = np.random.default_rng(11)
    worst_sig, worst_n, roots = 0.0, 0.0, 0
    for _ in range(300):
        e, n, v = rng.random() + 0.1, rng.random() + 0.1, rng.uniform(-0.9, 0.9)
        g2 = 1 / (1 - v * v)

        def f(z):
            V, s, m = z
            return [-V * (s - e * g2) - e * g2 * v, V * e * g2 * v - e * g2 * v * v, -V * (m - n * np.sqrt(g2)) - n * np.sqrt(g2) * v]
        for _ in range(5):
            z, info, ier, msg = fsolve(f, rng.normal(size=3), full_output=True)
            if ier == 1 and np.max(np.abs(f(z))) < 1e-10:
                roots += 1
                worst_sig = max(worst_sig, abs(z[1]))
                worst_n = max(worst_n, abs(z[2]))
    print(f"  one velocity (a fold): {roots} roots found; largest |sigma| {worst_sig:.1e}, largest |n'| {worst_n:.1e}")
    word = "NO FRONT AT THE FOLD" if worst_sig < 1e-8 and worst_n < 1e-8 else "A FRONT AT THE FOLD"
    print("  word:", word)
    good = 0
    for _ in range(300):
        e1, e2 = rng.random(2) + 0.1
        v1, v2 = rng.uniform(0, 0.01), -rng.uniform(0, 0.01)
        g1, g2 = 1 / (1 - v1 * v1), 1 / (1 - v2 * v2)

        def f2(z):
            V, s, m = z
            return [-V * (s - e1 * g1 - e2 * g2) - (e1 * g1 * v1 + e2 * g2 * v2),
                    V * (e1 * g1 * v1 + e2 * g2 * v2) - (e1 * g1 * v1**2 + e2 * g2 * v2**2),
                    -V * (m - e1 * np.sqrt(g1) - e2 * np.sqrt(g2)) - (e1 * np.sqrt(g1) * v1 + e2 * np.sqrt(g2) * v2)]
        z, info, ier, msg = fsolve(f2, [0.005, 1.0, 1.0], full_output=True, xtol=1e-13)
        if ier == 1 and z[1] > 0 and z[2] > 0 and abs(z[0]) < 1:
            good += 1
    print(f"  two counter-streams: fronts with sigma > 0, n' > 0, |V| < 1 found in {good} of 300")


if __name__ == "__main__":
    foot = sys.argv[1]
    print(f"RFF1 second script, footing {foot}: a0 = {A0[foot]:.5g} m/s^2 does not enter\n")
    part_lapse()
    part_separatrix()
    part_jump()
