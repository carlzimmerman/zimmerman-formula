"""LCC18: are there worlds made of flat sheets, not uniform, with a push that acts and a gravity wave that RUNS? BY NUMBERS, not in Lean. Written after the proofs; no part of what was frozen.
The theorems speak of every world that meets the conditions, not of whether there is one. The example in Lean has no running wave. If the conditions asked for too much, H1 and H2 would speak of such examples alone.
So: two kinds of cold matter in a box of side 2 (units: 8 pi G = 1, light's speed 1, the rate of expansion H = 1 at the start), spread like cosines, moving, one or both with calm charge, and a wave: the two lengths along the sheets are b e^psi and b e^-psi, psi uneven. This is lcc15_world.py with the wave let in, and with a0 = 0.2 instead of 0.3 in the second world (why: see 4). The threshold does not change here with the charge; on record it reads the mean charge. The push's numbers are not the record's: eps is 0.5 and 1 instead of 0.003, so that the grid can follow the push where it sets in, a0 is 0.2 cH, the threshold 0.05 and 0.1.
Given are the ratio r of the length across to the mean length along the sheets at each height, places and momenta, psi and its beat Pi, the even bending and the box's unequal growth. From these a slice is SOLVED with the equations that the Lean files draw from the action (energy, clock, momentum, charge, push: LCC18_Flat2, _Flat3, _Coer2). Everything then has its rate (LCC18_Rate2 to _Rate5, _Wave2).
TESTS, the same for two worlds:
1 to 3: equations that were NOT used to build the slice hold by themselves. Momentum: its condition ties the unequal growth at each height to the momentum of matter and wave; its rate must agree with the rate that the action gives at that height. Its sum over the height is used, how it changes from height to height is not. Volume: how fast it grows by the slices themselves, and by the even bending. Balance: the momentum of all matter and that of the wave, each measured on the spot and counted times the mean length along the sheets, stay equal and opposite.
4 and 5: the world is followed for 0.2 / H and back again. The push's rule bends at two sizes of the flux, at the threshold and at 1 + eps/(1 - D0) thresholds. The flux passes both at as many places at every moment looked at, and with a clear slope (by hand: then the fields are as smooth as `Motion` asks). With a0 = 0.3, as in LCC15's second world, two peaks of the flux sink through the second bend on the way, and at those moments the clock's rate has no second slope in time (lcc18_bends.py): a reader found this.
6: at every moment looked at it is within the limits of H1 and H2 (`Within`: `Reach` and `Shallow` of LCC13, the length of the box by LCC13's G3 (a)).
7: the slice solved again from other first guesses is the same one. H2 says that near it there is no other.
8 and 9, which carry the weight: the action itself is summed over the world, and one field after the other is changed a little: length across, each length along, clock, helper, drift, potential, flux, the even number nu, places. To first order the action must not change; with an error of one per cent in any one term of it, it would.
10: the wave runs. Its two halves, Pi + b^2 psi'/r and Pi - b^2 psi'/r, are looked for after 0.2 / H where light would have carried them, the first down and the second up. Each must be found there more closely than where it was, and than where light going the other way would have come. The waves are long and light goes only 0.18 of the box's 2 in that time: a wave up to 1.3 times as fast would pass too.
11: so a short packet of one half of the wave is put into the same matter, and the pace is measured at which it is most like itself after 0.2 / H.
The changes in 8 are flat ones with straight axes. The others change nothing to first order, by hand, because such a world stays the same when it is shifted along the sheets or mirrored in either direction along them. Fields not changed in 8: mu is charge over volume; with a constant threshold kap and Xi are zero; Q and Z exist because what they must spread sums to nothing.
A reader made 43 equations wrong, one at a time, in both worlds: at least two tests failed every time; 5, 6 and 7 never did, so they do not notice a wrong equation.
It shows that nothing is asked twice in these two worlds, to the size of the rests. It proves nothing. Run: python3 -B lcc18_world.py ; with MUTATE=1 one number in one rate of the wave is made wrong, and six of the eleven tests of each world must fail.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled."""
import os, sys, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
warnings.filterwarnings("ignore")
MUT = os.environ.get("MUTATE") == "1"
G, PI = 1 / (8 * np.pi), np.pi


class World:
    def __init__(s, M, A, a0, th, eps, f, Lam=2.0):
        s.M, s.A, s.a0, s.th, s.eps, s.f, s.Lam = M, A, a0, th, eps, f, Lam
        s.Mq = 2 * M; s.x = np.arange(M) * A / M; s.q = np.arange(s.Mq) * A / s.Mq; s.dx, s.dq = A / M, A / s.Mq
        s.n = np.fft.fftfreq(M, 1 / M); ik = 2j * PI / A * s.n; ik[M // 2] = 0; I = np.eye(M); F = np.fft.fft(I, axis=0)
        s.D = np.real(np.fft.ifft(ik[:, None] * F, axis=0))                                                       # slope
        s.J = np.real(np.fft.ifft(np.where(ik == 0, 0, 1 / np.where(ik == 0, 1, ik))[:, None] * F, axis=0)); s.F = F   # sum along the height, mean taken off

    def at(s, X):
        """the matrix that reads a function of the height at the places X"""
        ph = np.exp(2j * PI / s.A * np.outer(X, s.n)); ph[:, s.M // 2] = np.cos(PI / s.A * s.M * X); return np.real(ph @ s.F) / s.M

    def pull(s, p):
        """the push's rule (LCC1): 4 pi G p / a0 = max(th, E / (1 + E)) + eps E, pull g = a0 E, nothing below the threshold; and its energy"""
        D = 4 * PI * G * np.abs(p) / s.a0; e1 = s.th / (1 - s.th); b = 1 + s.eps - D
        E = np.where(D <= s.th, 0, np.where(D <= s.th + s.eps * e1, (D - s.th) / s.eps, (-b + np.sqrt(b * b + 4 * s.eps * D)) / (2 * s.eps)))
        W = E * D - np.where(E <= e1, s.th * E + s.eps * E**2 / 2, s.th * e1 + s.eps * E**2 / 2 + E - np.log1p(E) - e1 + np.log1p(e1))
        return np.sign(p) * s.a0 * E, s.a0**2 / (4 * PI * G) * W

    def slice(s, st, u=None):
        """solve one slice; unknown: log b, clock's rate, one number of the flux, one number c1"""
        r, k, M, D, dx, Z = st["r"], st["k"], s.M, s.D, s.dx, st["Z"]; T = [s.at(X) for X in st["X"]]; dz = D @ st["z"]; U = dz / r
        den = lambda per: sum(t.T @ v for t, v in zip(T, per)) * s.dq / dx                                        # so much per bit -> per height
        Q = st["S"] / s.A + s.J @ (Z * dz - 4 * PI * G * den([m * w for m, w in zip(st["m"], st["w"])])); nh = den([f * m for f, m in zip(s.f, st["m"])]); ka = k * k / 3 - s.Lam

        def all_of(u):
            B, N, P0, c1 = u[:M], u[M:2 * M], u[-2], u[-1]; b = np.exp(B); v = r * b**3; V = v.sum() * dx; nu = nh.sum() * dx / V
            p = (P0 + s.J @ (nu * v - nh)) / b**2; g, W = s.pull(p); dY = N * r * b * g; Y = s.J @ dY; Y = Y - (v * Y).sum() * dx / V
            ga = [np.sqrt(1 + w**2 / np.exp(t @ B)**2) for t, w in zip(T, st["w"])]
            return dict(B=B, N=N, c1=c1, b=b, p=p, v=v, V=V, nu=nu, g=g, W=W, H=g * p - W, dY=dY, Y=Y, ga=ga, Q=Q, T=T, den=den, ka=ka, U=U, dz=dz)

        def rest(u):
            z = all_of(u); b, N, v, dB = z["b"], z["N"], z["v"], D @ z["B"]
            energy = -4 * (D @ (b * dB / r)) + 2 * b / r * dB**2 - r * ((6 * Q**2 + 2 * Z**2) / b**3 + 2 * b * U**2 - 2 * ka * b**3 + 16 * PI * G * b**3 * z["W"]) - 16 * PI * G * den([m * g for m, g in zip(st["m"], z["ga"])])
            clock = 2 * (D @ (b / r * (D @ N))) - v * (2 * N * (ka + (6 * Q**2 + 2 * Z**2) / b**6) - z["c1"] + 24 * PI * G * z["nu"] * z["Y"] + 16 * PI * G * N * z["H"]) - 8 * PI * G * den([m * (2 * g - 1 / g) * (t @ N) for m, g, t in zip(st["m"], z["ga"], T)])
            return np.concatenate([energy, clock, [10 * z["dY"].sum() * dx, ((N - 1) * v).sum() * dx]])
        if u is None:
            rho = sum(m.sum() for m in st["m"]) * s.dq / s.A; u = np.concatenate([np.full(M, np.log(rho / ka) / 3), np.ones(M), [0, 3 * ka]])
        R = rest(u); Jac = None
        for it in range(40):
            if np.abs(R).max() < 1e-11: break
            if it % 3 == 0: Jac = np.array([(rest(u + 1e-7 * e) - R) / 1e-7 for e in np.eye(len(u))]).T
            u = u - np.linalg.solve(Jac, R); R = rest(u)
        z = all_of(u); z["u"] = u; z["rest"] = np.abs(R).max(); return z

    def rates(s, st, z):
        r, N, b, Q, D, Z, U = st["r"], z["N"], z["b"], z["Q"], s.D, st["Z"], z["U"]; dN, dB = D @ N, D @ z["B"]; X, w = [], []
        for t, wi, g, f in zip(z["T"], st["w"], z["ga"], s.f):
            n, bb, rr = t @ N, np.exp(t @ z["B"]), t @ r
            X.append(n * wi / (bb**2 * rr * g))
            w.append(-g / rr * (t @ dN) - f * (t @ z["dY"]) / rr - 3 * n * (t @ Q) * wi / bb**3 + n * wi**2 * (t @ dB) / (rr * bb**2 * g))
        own = (-z["c1"] / 6 * b**3 + z["ka"] / 2 * N * b**3 - 1.5 * N * Q**2 / b**3 - b / (2 * r**2) * (N * dB**2 + 2 * dN * dB) + 4 * PI * G * b**3 * (z["nu"] * z["Y"] - N * z["W"]) + N / 2 * (Z**2 / b**3 + b * U**2)
               + 4 * PI * G * z["den"]([m * (t @ (N / r)) * (g - 1 / g) for m, t, g in zip(st["m"], z["T"], z["ga"])]))           # rate of Q at each height
        beat = (D @ (N * b * U)) / r - (2 if MUT else 3) * N * Q / b**3 * Z                                                       # the wave: rates of psi and Pi
        return dict(r=3 * N * Q / b**3 * r, X=X, w=w, k=-z["c1"] / 2, S=own.sum() * s.dx, own=own, V=st["k"] * (z["v"] * N).sum() * s.dx, z=N * Z / b**3, Z=beat)


def balance(W, st):
    """the momentum of all matter less that of the wave, times 4 pi G: zero on every slice"""
    return 4 * PI * G * sum((m * w).sum() for m, w in zip(st["m"], st["w"])) * W.dq - (st["Z"] * (W.D @ st["z"])).sum() * W.dx


def start(W, amp, ph, drift, rough, S, wave, beat, tilt):
    c = 2 * PI / W.A; m = [0.3 * (1 + amp[0] * np.cos(c * W.q + ph[0])), 0.7 * (1 + amp[1] * np.cos(c * W.q + ph[1]))]
    some = lambda x, a: sum(q * np.cos(n * c * x + p) for n, q, p in a)
    w = [drift * np.sin(c * W.q + 0.5), -0.4 * drift * np.sin(c * W.q + 0.2)]; st = dict(r=1 + rough * np.cos(c * W.x + 0.3), X=[W.q, W.q], w=w, m=m, k=3.0, S=S, z=tilt + some(W.x, wave), Z=some(W.x, beat))
    w[1] = w[1] - balance(W, st) / (4 * PI * G * m[1].sum() * W.dq); return st                                                   # matter and wave push against each other


def step(st, d, h):
    q = {n: st[n] + h * d[n] for n in ("r", "k", "S", "z", "Z")}; q.update({n: [a + h * b for a, b in zip(st[n], d[n])] for n in ("X", "w")}); q["m"] = st["m"]; return q


def follow(W, st, T, n, seen=None):
    """n steps of fourth order; the volume by its own rate goes along; seen: a list that takes every moment's slice"""
    h = T / n; z = W.slice(st); V = z["V"]
    for _ in range(n):
        ds, now = [], st
        for c in (h / 2, h / 2, h, None):
            z = W.slice(now, z["u"]); ds.append(W.rates(now, z))
            if seen is not None and len(ds) == 1: seen.append((st, z))
            if c: now = step(st, ds[-1], c)
        mix = lambda a, b, c, d: (a + 2 * b + 2 * c + d) / 6
        mean = {q: mix(*(d[q] for d in ds)) for q in ("r", "k", "S", "V", "z", "Z")}; mean.update({q: [mix(*f) for f in zip(*(d[q] for d in ds))] for q in ("X", "w")})
        st = step(st, mean, h); V += h * mean["V"]
    z = W.slice(st, z["u"])
    if seen is not None: seen.append((st, z))
    return st, z, V


def limits(W, st, z):
    """how much of each limit is used up (below 1: within): growth, clock's rate, depth, the two conditions `thin`"""
    L = [st["r"] * z["b"], z["b"] * np.exp(st["z"]), z["b"] * np.exp(-st["z"])]; lo_l = min(q.min() for q in L); q = max(q.max() for q in L) / lo_l; C = np.sqrt(1.5 * q**5) * lo_l * W.A
    lo, hi, d = z["N"].min(), z["N"].max(), np.ptp(z["Y"]); mass = sum(m.sum() for m in st["m"]) * W.dq / z["V"]; calm = sum(f * m.sum() for f, m in zip(W.f, st["m"])) * W.dq / z["V"]
    return dict(growth=3 * W.Lam / st["k"]**2, clock=2 * (hi / lo - 1), depth=8 * d / lo, reach=9 * PI * G * calm**2 * hi * (C * d)**2 / (lo**3 * mass), shallow=(17 * calm * d + 16 * (W.a0 * W.th * d)**2 / (PI * G * lo)) / (3 * lo * mass), eps=W.eps)


TERMS = ("K_ij K_ij", "k squared", "slope of the lengths", "slope of the clock", "Lambda", "flux times slope", "the push's energy", "even number", "rest mass", "charge", "helper")


def action(W, F, wt, Dt, c=(1,) * 11):
    """the action of a flat world with straight axes over a stretch of time and the box, piece by piece (each moment and place): gravity with clock and helper; push; the two kinds of matter. b, d: the two lengths along the sheets. This is the density of lcc18_known.py, with nothing drawn from it. c: a factor on each term, 1 in the action"""
    a, b, d, N, l, V, Y, P, D = (*(F[q] for q in ("a", "b", "d", "N", "l", "V", "Y", "P")), W.D.T); dx = lambda f: f @ D
    v = a * b * d; s = c[10] * dx(l) / v; k1 = ((Dt @ a - V * dx(a)) / a - dx(V) - s) / N; k2, k3 = (((Dt @ y - V * dx(y)) / y - s) / N for y in (b, d))
    space = (N * v * (c[0] * (k1**2 + k2**2 + k3**2) - c[1] * (k1 + k2 + k3)**2) + v * (c[2] * 2 * N * dx(b) * dx(d) / (a**2 * b * d) + c[3] * 2 * dx(N) * (dx(b) / b + dx(d) / d) / a**2) - c[4] * 2 * W.Lam * N * v) / (16 * PI * G)
    out = [wt[:, None] * f * W.dx for f in (space, c[5] * v * P * dx(Y), -c[6] * v * N * W.pull(a * P)[1], c[7] * v * Y * F["nu"][:, None])]
    for X, m, f in zip(F["X"], F["m"], W.f):
        Xt = Dt @ X; T = [W.at(x) for x in X]; out += [-c[8] * w * W.dq * m * np.sqrt((t @ n)**2 - (t @ q)**2 * (u + t @ e)**2) for w, t, n, q, u, e in zip(wt, T, N, a, Xt, V)] + [-c[9] * w * W.dq * m * f * (t @ y) for w, t, y in zip(wt, T, Y)]
    return np.concatenate([o.ravel() for o in out])


def stationary(W, st, T=0.1, n=8, cs=((1,) * 11,)):
    """the world is followed over n + 1 moments (Chebyshev's), and the sum taken again with every field changed a little, one field after the other, by smooth changes that end within the stretch of time, 1e-5 in size (ten times larger ones are no longer first order for the places: rest 7e-6). For each field: how much of the first-order change is left when all pieces are added, over the sum of their sizes; the worst of three changes. One such list for each set of factors cs"""
    j = np.arange(n + 1); y = np.cos(PI * j / n)[::-1]; t = T * (1 + y) / 2; c = np.where((j == 0) | (j == n), 2.0, 1) * (-1.0)**j
    Dt = np.outer(c, 1 / c) / (y[:, None] - y[None] + np.eye(n + 1)); Dt = (Dt - np.diag(Dt.sum(1))) * 2 / T
    wt = np.linalg.solve(np.vander(y, n + 1, increasing=True).T, [(1 - (-1)**(i + 1)) / (i + 1) for i in range(n + 1)]) * T / 2
    sts, zs = [st], [W.slice(st)]
    for h in np.diff(t): q, z, _ = follow(W, sts[-1], h, 2); sts.append(q); zs.append(z)
    g = lambda q: np.array([z[q] for z in zs]); f = lambda q: np.array([y[q] for y in sts]); r, b, N, k, psi = f("r"), g("b"), g("N"), f("k")[:, None], f("z")
    F = dict(a=r * b, b=b * np.exp(psi), d=b * np.exp(-psi), N=N, V=0 * b, Y=g("Y"), P=g("p") / (r * b), nu=g("nu"), X=[np.array([q["X"][i] for q in sts]) for i in (0, 1)], m=st["m"])
    F["l"] = (r * b**3 * ((Dt @ b) / b - N * (k / 3 - g("Q") / b**3))) @ W.J.T
    rng = np.random.default_rng(18); c = 2 * PI / W.A; bump = (t * (T - t) / T**2 * 4)**2
    wave = lambda x: np.outer(bump, 0 * x) + bump[:, None] * sum(rng.uniform(-1, 1) * np.cos(m * c * x + rng.uniform(0, 6)) for m in (0, 1, 2, 3)) * (1 + rng.uniform(-1, 1) * (t / T)[:, None])
    left = [{} for _ in cs]
    for q, name in (("a", "length across"), ("b", "one length along"), ("d", "the other"), ("N", "clock"), ("l", "helper"), ("V", "drift"), ("Y", "potential"), ("P", "flux"), ("nu", "even number"), (0, "places, kind 1"), (1, "places, kind 2")):
        for _ in range(3):
            d = wave(W.x) if isinstance(q, str) else wave(W.q); d = d[:, 0] if q == "nu" else d; H = []
            for e in (1e-5, -1e-5): H.append({**F, **({q: F[q] + e * d} if isinstance(q, str) else {"X": [X + e * d * (i == q) for i, X in enumerate(F["X"])]})})
            for L, fac in zip(left, cs):
                one = (action(W, H[0], wt, Dt, fac) - action(W, H[1], wt, Dt, fac)) / 2e-5; L[name] = max(L.get(name, 0), abs(one.sum()) / np.abs(one).sum())   # nothing is left if the action allows this world
    return left


def edges(W, z):
    """at how many places the flux passes each of the two bends of the push's rule on the slice: the threshold (the push's edges), and LCC1's `edge`, where max(th, E / (1 + E)) changes over; and the least slope there of flux over threshold"""
    y = np.arange(4000) * W.A / 4000; D = 4 * PI * G * np.abs(W.at(y) @ z["p"]) / W.a0 / W.th; e = [np.nonzero((D > q) != (np.roll(D, -1) > q))[0] for q in (1, 1 + W.eps / (1 - W.th))]
    return tuple(len(q) for q in e), min(np.abs(np.gradient(D, W.A / 4000)[np.concatenate(e)]), default=0)


def carried(W, seen):
    """each half of the wave at the end against itself at the start: carried by light, not moved, carried the wrong way (1: the same up to its size). Light's path dx/dt = N/a up or down is summed over the moments seen"""
    half = lambda i, g: seen[i][0]["Z"] + g * seen[i][1]["b"]**2 * seen[i][1]["U"]; like = lambda a, b: np.corrcoef(a, b)[0, 1]; out = []
    for g, name in ((1, "down"), (-1, "up")):
        x = W.x.copy(); h = 0.2 / (len(seen) - 1); pace = lambda i, x: -g * W.at(x) @ (seen[i][1]["N"] / (seen[i][0]["r"] * seen[i][1]["b"]))
        for i in range(len(seen) - 1): v = pace(i, x); x = x + h / 2 * (v + pace(i + 1, x + h * v))
        a, b = half(0, g), half(-1, g); out.append((name, np.abs(x - W.x).mean(), like(a, W.at(x) @ b), like(a, b), like(a, W.at(2 * W.x - x) @ b)))
    return out


def packet(W, sk, g, waves=8, steps=24, T=0.2):
    """a short packet of one half of the wave (g = 1 down, -1 up) in the same matter: how like itself it is after T along 0.9, 1 and 1.1 times light's path, and where it was; and the pace at which it is most like itself, in light's"""
    st = start(W, **{**sk, "tilt": 0.0, "wave": ((1, 0.0, 0.0),), "beat": ((1, 0.0, 0.0),)}); w1 = st["w"][1]; d = W.x - W.A / 2; st["z"] = 0.015 * np.exp(-d**2 / 0.065) * np.cos(2 * PI * waves / W.A * d); z = W.slice(st)
    for _ in range(6):
        st["Z"] = g * z["b"]**2 * z["U"]; st["w"][1] = w1; st["w"][1] = w1 - balance(W, st) / (4 * PI * G * st["m"][1].sum() * W.dq); z = W.slice(st, z["u"])
    seen = []; follow(W, st, T, steps, seen); half = lambda i: seen[i][0]["Z"] + g * seen[i][1]["b"]**2 * seen[i][1]["U"]; h = T / steps
    def like(c):
        x = W.x.copy(); pace = lambda i, x: -g * c * W.at(x) @ (seen[i][1]["N"] / (seen[i][0]["r"] * seen[i][1]["b"]))
        for i in range(steps): v = pace(i, x); x = x + h / 2 * (v + pace(i + 1, x + h * v))
        return np.corrcoef(half(0), W.at(x) @ half(-1))[0, 1]
    a, b, c = like(0.99), like(1.0), like(1.01); return like(0.9), b, like(1.1), like(0.0), 1 + 0.005 * (c - a) / (2 * b - a - c)


cases = {"matter and cold dark energy": (dict(A=2.0, a0=0.2, th=0.05, eps=0.5, f=(0.0, 1.0)), dict(amp=(0.8, 0.6), ph=(0.0, 1.0), drift=0.3, rough=0.3, S=0.2, tilt=0.05, wave=((1, 0.08, 0.7), (2, 0.05, 2.0)), beat=((1, 0.25, 2.2), (2, 0.2, 0.4)))),
         "charge on both": (dict(A=2.0, a0=0.2, th=0.1, eps=1.0, f=(0.2, 1.0)), dict(amp=(0.5, 0.8), ph=(0.4, 2.0), drift=0.2, rough=0.2, S=-0.3, tilt=-0.1, wave=((1, 0.05, 1.0), (3, 0.03, 0.0)), beat=((0, 0.1, 0.0), (1, -0.2, 0.3), (3, 0.15, 1.5))))}


def run(name):
    kw, sk = cases[name]; out, miss = [], []; line = lambda n, ok, say: out.append((bool(ok), f"{'PASS' if ok else 'FAIL'}  {n}: {say}"))
    for M in (32, 64, 128):
        W = World(M, **kw); st = start(W, **sk); z = W.slice(st); d = W.rates(st, z); vol = []
        for h in (2e-4, 1e-4):
            a, b = W.slice(step(st, d, h), z["u"]), W.slice(step(st, d, -h), z["u"]); vol.append(abs((a["V"] - b["V"]) / (2 * h) - d["V"])); mom = np.abs((a["Q"] - b["Q"]) / (2 * h) - d["own"]).max()
        bal = (balance(W, step(st, d, 1e-4)) - balance(W, step(st, d, -1e-4))) / 2e-4; miss.append((mom / np.abs(d["own"]).max(), vol[0] / d["V"], vol[1] / d["V"], abs(bal)))
    e = (z["v"] * z["N"]).sum(); heavy = 16 * PI * G * z["den"]([m * g for m, g in zip(st["m"], z["ga"])]).sum(); waves = (st["r"] * (2 * st["Z"]**2 / z["b"]**3 + 2 * z["b"] * z["U"]**2)).sum()
    out.append((None, f"{name}: the push acts on {100 * np.mean(z['g'] != 0):.0f} per cent of the height, depth {np.ptp(z['Y']):.3f}; clock's rate {z['N'].min():.3f} to {z['N'].max():.3f}, mean length along the sheets {z['b'].min():.3f} to {z['b'].max():.3f}, across {np.min(st['r'] * z['b']):.2f} to {np.max(st['r'] * z['b']):.2f}; the two lengths along are in the ratio {np.exp(2 * st['z']).min():.2f} to {np.exp(2 * st['z']).max():.2f}; the wave's energy is {100 * waves / heavy:.0f} per cent of matter's; rest of the solved equations {z['rest']:.0e}"))
    a, b, c = miss
    line("momentum, at each height", c[0] < 5e-5 and c[0] < a[0] / 4, f"two rates of the unequal growth differ by {a[0]:.0e}, {b[0]:.0e}, {c[0]:.0e} of it with 32, 64, 128 heights")
    line("volume", c[2] < 3e-7 and c[2] < 0.4 * c[1], f"two rates differ by {c[1]:.0e}, {c[2]:.0e} of it for steps in time of 2e-4, 1e-4")
    line("matter's momentum against the wave's", c[3] < 1e-5 and c[3] < a[3], f"the rate of their sum is {a[3]:.0e}, {b[3]:.0e}, {c[3]:.0e} with 32, 64, 128 heights")
    W = World(32, **kw); st = start(W, **sk); z0 = W.slice(st); seen = []; s1, z1, V1 = follow(W, st, 0.2, 10, seen); s0, zz, _ = follow(W, s1, -0.2, 10); E = [edges(W, z) for _, z in seen]
    C = carried(W, seen); dense = max((1 / (1 + np.gradient(X - W.q, W.dq))).max() for X in s1["X"])
    line("followed for 0.2 of the time 1/H", abs(z1["V"] / V1 - 1) < 1e-5 and z1["rest"] < 1e-10 and len({n for n, _ in E}) == 1 and min(q for _, q in E) > 1 and dense < 2, f"volume {z0['V']:.3f} to {z1['V']:.3f}, by its own rate the same to {abs(z1['V'] / V1 - 1):.0e}; the push acts on {100 * np.mean(z1['g'] != 0):.0f} per cent of the height; matter nowhere pressed together more than {dense:.2f} times; the push keeps its {E[0][0][0]} edges and the {E[0][0][1]} places where its rule bends a second time, and the flux passes through all of them with a slope of at least {min(q for _, q in E):.1f} thresholds per length")
    line("and back again", np.abs(zz["B"] - z0["B"]).max() < 1e-5 and np.abs(zz["N"] - z0["N"]).max() < 1e-5 and np.abs(s0["z"] - st["z"]).max() < 1e-5, f"lengths to {np.abs(zz['B'] - z0['B']).max():.0e}, clock's rate to {np.abs(zz['N'] - z0['N']).max():.0e}, the wave to {np.abs(s0['z'] - st['z']).max():.0e}, places to {max(np.abs(a - b).max() for a, b in zip(s0['X'], st['X'])):.0e}")
    line("the wave runs", all(c[2] > 0.9 and c[2] > max(c[3:]) + 0.1 for c in C), f"in that time light goes {C[0][1]:.2f} of the box's {W.A:.0f}. " + "; ".join(f"the half that runs {n}, looked for where light carries it, is like itself to {a:.2f}, where it was to {b:.2f}, the other way to {c:.2f}" for n, _, a, b, c in C))
    K = [packet(World(64, **kw), sk, g) for g in (1, -1)]
    line("a short packet of it runs at light's pace", all(abs(k[4] - 1) < 0.005 and k[1] > 0.99 and max(k[0], k[2], k[3]) < 0.9 for k in K), "; ".join(f"{n}: like itself to {k[1]:.4f} along light's path, to {k[0]:.2f} and {k[2]:.2f} along 0.9 and 1.1 times that, where it was to {k[3]:.2f}; most like itself at {k[4]:.4f} of light's pace" for n, k in zip(("down", "up"), K)))
    most = {q: max(limits(W, *x)[q] for x in seen) for q in ("growth", "clock", "depth", "reach", "shallow", "eps")}
    line("within the limits of H1 and H2", max(most.values()) <= 1, f"at {len(seen)} moments, the most that is used up of each: " + ", ".join(f"{q} {v:.2g}" for q, v in most.items()))
    far, c = 0, 2 * PI / W.A * W.x; rng = np.random.default_rng(18)
    for _ in range(6):
        e = rng.uniform(-0.1, 0.1, 6); u = z0["u"].copy(); u[:32] += e[0] + e[1] * np.cos(c) + e[2] * np.sin(2 * c); u[32:64] *= 1 + e[3] * np.cos(c) + e[4] * np.sin(c); u[-2] += e[5]
        y = W.slice(st, u); far = max(far, np.abs(y["u"] - z0["u"]).max() if y["rest"] < 1e-9 else np.inf)
    line("six other first guesses, up to 0.2 away", far < 1e-8, f"the same slice to {far:.0e}")
    L, *wrong = stationary(W, st, cs=[[1 + 0.01 * (i == j) for i in range(11)] for j in range(-1, 11)])
    line("the action itself does not change to first order", max(v for q, v in L.items() if "places" not in q) < 1e-6 and max(L.values()) < 5e-6, "left over, of the pieces that cancel, when one field is changed: " + ", ".join(f"{q} {v:.0e}" for q, v in L.items()))
    seen = {n: max(w.values()) for n, w in zip(TERMS, wrong)}; times = min(max(w[q] / max(L[q], 1e-9) for q in L) for w in wrong)
    line("an error of one per cent in any one term of the action would show", times > 30, f"in some field the rest grows at least {times:.0f} times; the largest rest then: " + ", ".join(f"{n} {v:.0e}" for n, v in seen.items()))
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool: res = [x for r in pool.map(run, cases) for x in r]
    print("\n".join(s for _, s in res)); bad = sum(ok is False for ok, _ in res)
    print("ALL PASS" if bad == 0 else f"{bad} of {sum(ok is not None for ok, _ in res)} FAIL")
