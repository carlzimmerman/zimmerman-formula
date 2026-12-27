"""LCC19: worlds of flat sheets, with one gravity wave let in, at the moment the push sets in out of silence. NUMBERS, NOT A PROOF.
Asked here: do such worlds go smoothly through that moment, and how smoothly? Two worlds are built whose flux of calm charge just reaches the threshold at the moment 0, at its highest peak and at its lowest
trough at once (the pull, summed over the box, is zero, so it cannot set in on one side only). They are followed a stretch back, where the push is silent, and a stretch on, where it acts in two thin layers, with
the slices and rates of LCC18's program (lcc18_world.py, which must lie in the neighbouring folder of LCC18); what the push adds is summed on a grid 128 times finer, because the layers start with no width at all.
Asked of the action itself: does it stay the same to first order also under changes that are NOT zero at the moment? That is what the new kind of motion asks for, and no equation solved here says it.
Counter-check: a world that turns at the moment into its own mirror image in time obeys on either side alone, no field jumps, and yet the action changes to first order across the moment.
Limits of the test: two worlds, one kind of moment; the helper is nearly zero here, so an error in its terms does not show (LCC18's program tests them). The threshold is held constant (in the theory it reads the
mean charge), and the theory's fields kap, mu, Q, Z and Xi are not computed. Three of the nine kinds of line (equal steps, other first guesses, within the limits) fail in neither of the two wrong runs. The later
moments, at which the push acts already, are asked about in lcc19_later.py: there it goes less smoothly. kappa = 1/2 and 5.41 are FITTED and do not enter.
Run: python3 -I lcc19_switch.py (two workers, about a minute). MUTATE=1: the wave's beat dies out with 2 instead of 3 times the growth. MUTATE=2: the threshold is one per cent higher than the flux at the moment.
Python 3 and numpy."""
import os, sys, warnings
from concurrent.futures import ProcessPoolExecutor
for v in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "LCC18_flat_sheets_and_one_gravity_wave"))
from lcc18_world import World, limits, balance, G, PI, TERMS
warnings.filterwarnings("ignore")
MUT = os.environ.get("MUTATE", "")
FINE, BITS = 128, 32


class Across(World):
    """a slice on which the push may be silent, or act in thin layers: all that the push adds is summed on a grid FINE times finer"""
    def __init__(s, M, **kw):
        super().__init__(M, **kw); s.Mq = BITS * M; s.q = np.arange(s.Mq) * s.A / s.Mq; s.dq = s.A / s.Mq; s.Mf = M * FINE; s.I = s.at(np.arange(s.Mf) * s.A / s.Mf); s.R = s.I.T * M / s.Mf; s.inv = None

    def soft(s, p):
        """the slope of the push's rule: how the pull grows with the flux"""
        D = 4 * PI * G * np.abs(p) / s.a0; e1 = s.th / (1 - s.th); b = 1 + s.eps - D
        return 4 * PI * G * np.where(D <= s.th, 0, np.where(D <= s.th + s.eps * e1, 1 / s.eps, (1 + (2 * s.eps - b) / np.sqrt(b * b + 4 * s.eps * D)) / (2 * s.eps)))

    def middle(s, pot, b2):
        """the flux's free number for which its highest peak is as high as its lowest trough is low; and that height"""
        lo, hi = -pot.max(), -pot.min()
        for _ in range(55):
            c = (lo + hi) / 2; q = (c + pot) / b2; lo, hi = (lo, c) if q.max() + q.min() > 0 else (c, hi)
        return c, np.abs((c + pot) / b2).max()

    def slice(s, st, u=None):
        """solve one slice; unknown: log b, clock's rate, one number c1; the flux's number comes with them"""
        r, k, M, D, dx, Z, If, R = st["r"], st["k"], s.M, s.D, s.dx, st["Z"], s.I, s.R; T = [s.at(X) for X in st["X"]]; dz = D @ st["z"]; U = dz / r; rf = If @ r
        den = lambda per: sum(t.T @ v for t, v in zip(T, per)) * s.dq / dx
        Q = st["S"] / s.A + s.J @ (Z * dz - 4 * PI * G * den([m * w for m, w in zip(st["m"], st["w"])])); nh = den([f * m for f, m in zip(s.f, st["m"])]); ka = k * k / 3 - s.Lam

        def all_of(u):
            B, N, c1 = u[:M], u[M:2 * M], u[-1]; b = np.exp(B); v = r * b**3; V = v.sum() * dx; nu = nh.sum() * dx / V; pot = s.J @ (nu * v - nh); bf, Nf, pf = np.exp(If @ B), If @ N, If @ pot
            c, top = s.middle(pf, bf**2); full = 4 * PI * G * top / s.a0 / s.th; acts = full > 1 + 1e-12
            if acts:                                                                                             # the pull, summed over the box, is zero: this gives the flux's number
                for _ in range(40):
                    p = (c + pf) / bf**2; q = (Nf * rf * bf * s.pull(p)[0]).sum() / (Nf * rf / bf * s.soft(p)).sum(); c -= q
                    if abs(q) < 1e-15: break
            p = (c + pf) / bf**2; g, W = s.pull(p) if acts else (0 * p, 0 * p)
            dY, Wv, Hv = R @ (Nf * rf * bf * g), R @ (rf * bf**3 * W), R @ (rf * bf**3 * Nf * (g * p - W)); Y = s.J @ dY; Y = Y - (v * Y).sum() * dx / V
            ga = [np.sqrt(1 + w**2 / np.exp(t @ B)**2) for t, w in zip(T, st["w"])]
            return dict(B=B, N=N, c1=c1, b=b, p=(c + pot) / b**2, P0=c, pot=pot, v=v, V=V, nu=nu, g=g, dY=dY, Wv=Wv, Hv=Hv, NW=(Nf * bf**3 * W).mean() * s.A, Y=Y, ga=ga, Q=Q, T=T, den=den, ka=ka, U=U, dz=dz, full=full, acts=acts)

        def rest(u):
            z = all_of(u); b, N, v, dB = z["b"], z["N"], z["v"], D @ z["B"]
            energy = -4 * (D @ (b * dB / r)) + 2 * b / r * dB**2 - r * ((6 * Q**2 + 2 * Z**2) / b**3 + 2 * b * U**2 - 2 * ka * b**3) - 16 * PI * G * z["Wv"] - 16 * PI * G * den([m * g for m, g in zip(st["m"], z["ga"])])
            clock = 2 * (D @ (b / r * (D @ N))) - v * (2 * N * (ka + (6 * Q**2 + 2 * Z**2) / b**6) - z["c1"] + 24 * PI * G * z["nu"] * z["Y"]) - 16 * PI * G * z["Hv"] - 8 * PI * G * den([m * (2 * g - 1 / g) * (t @ N) for m, g, t in zip(st["m"], z["ga"], T)])
            return np.concatenate([energy, clock, [((N - 1) * v).sum() * dx]])
        if u is None: rho = sum(m.sum() for m in st["m"]) * s.dq / s.A; u = np.concatenate([np.full(M, np.log(rho / ka) / 3), np.ones(M), [3 * ka]])
        R0, size = rest(u), np.inf
        for _ in range(60):                                                                                      # Newton's steps, shortened where they do not help, with an inverse that is kept as long as it does its work
            fresh = s.inv is None
            if fresh: s.inv = np.linalg.inv(np.array([(rest(u + 1e-6 * e) - rest(u - 1e-6 * e)) / 2e-6 for e in np.eye(len(u))]).T)
            d = s.inv @ R0; size = np.abs(d).max(); f = 1.0
            if size < 1e-13: break
            while True:
                R1 = rest(u - f * d); new = np.abs(s.inv @ R1).max() if np.isfinite(R1).all() else np.inf
                if new < (1 - f / 4) * size or size < 1e-11 or not fresh or f < 1e-3: break
                f /= 2
            if new < (1 - f / 4) * size or size < 1e-11 or f < 1e-3: u, R0 = u - f * d, R1
            if new > 0.3 * size and size > 1e-11: s.inv = None
            elif size < 1e-11 and new > 0.3 * size: break
        z = all_of(u); z["u"] = u; z["rest"] = size; return z

    def rates(s, st, z):
        r, N, b, Q, D, Z, U = st["r"], z["N"], z["b"], z["Q"], s.D, st["Z"], z["U"]; dN, dB = D @ N, D @ z["B"]; X, w = [], []
        for t, wi, g, f in zip(z["T"], st["w"], z["ga"], s.f):
            n, bb, rr = t @ N, np.exp(t @ z["B"]), t @ r; pull = s.pull((z["P0"] + t @ z["pot"]) / bb**2)[0] if z["acts"] else 0
            X.append(n * wi / (bb**2 * rr * g)); w.append(-g / rr * (t @ dN) - f * n * bb * pull - 3 * n * (t @ Q) * wi / bb**3 + n * wi**2 * (t @ dB) / (rr * bb**2 * g))
        W = s.pull(z["p"])[1] if z["acts"] else 0
        own = (-z["c1"] / 6 * b**3 + z["ka"] / 2 * N * b**3 - 1.5 * N * Q**2 / b**3 - b / (2 * r**2) * (N * dB**2 + 2 * dN * dB) + 4 * PI * G * b**3 * z["nu"] * z["Y"] + N / 2 * (Z**2 / b**3 + b * U**2)
               + 4 * PI * G * z["den"]([m * (t @ (N / r)) * (g - 1 / g) for m, t, g in zip(st["m"], z["T"], z["ga"])]))
        return dict(r=3 * N * Q / b**3 * r, X=X, w=w, k=-z["c1"] / 2, S=own.sum() * s.dx - 4 * PI * G * z["NW"], own=own - 4 * PI * G * b**3 * N * W, V=st["k"] * (z["v"] * N).sum() * s.dx, z=N * Z / b**3, Z=(D @ (N * b * U)) / r - (2 if MUT == "1" else 3) * N * Q / b**3 * Z)


ONE, TWO = ("r", "k", "S", "z", "Z"), ("X", "w")
def step(st, d, h):
    q = {n: st[n] + h * d[n] for n in ONE}; q.update({n: [a + h * b for a, b in zip(st[n], d[n])] for n in TWO}); q["m"] = st["m"]; return q


def move(W, st, z, s0, s1, n, power=1, sign=1):
    """n steps of fourth order in s, from s0 to s1, where the time is sign * s**power. After the moment the fields are smooth in the root of the time, not in the time: so power = 2 there"""
    h = (s1 - s0) / n; z = z or W.slice(st)
    for i in range(n):
        ds, now = [], st
        for c, e in ((0, h / 2), (h / 2, h / 2), (h / 2, h), (h, None)):
            z = W.slice(now, z["u"]); f = sign * power * (s0 + i * h + c)**(power - 1); d = W.rates(now, z); ds.append({**{q: f * d[q] for q in ONE}, **{q: [f * x for x in d[q]] for q in TWO}})
            if e: now = step(st, ds[-1], e)
        mix = lambda a, b, c, d: (a + 2 * b + 2 * c + d) / 6; st = step(st, {**{q: mix(*(d[q] for d in ds)) for q in ONE}, **{q: [mix(*f) for f in zip(*(d[q] for d in ds))] for q in TWO}}, h)
    return st, W.slice(st, z["u"])


def start(W, sk):
    c = 2 * PI / W.A; m = [a * (1 + e * np.cos(c * W.q + p)) for a, e, p in sk["m"]]; w = [-d * np.sin(c * W.q + p) for d, p in sk["w"]]; some = lambda x, a: sum(q * np.cos(n * c * x + p) for n, q, p in a)
    st = dict(r=1 + sk["rough"] * np.cos(c * W.x + 0.3), X=[W.q, W.q], w=w, m=m, k=3.0, S=sk["S"], z=sk["tilt"] + some(W.x, sk["wave"]), Z=some(W.x, sk["beat"])); w[1] = w[1] - balance(W, st) / (4 * PI * G * m[1].sum() * W.dq); return st


def world(M, kw, sk):
    """the box at the moment itself: the threshold is set so that the flux just reaches it, at its highest peak and at its lowest trough"""
    W = Across(M, th=0.99, **kw); st = start(W, sk); z = W.slice(st); W.th *= z["full"] * (1.01 if MUT == "2" else 1); return W, st, W.slice(st, z["u"])


cases = {"one kind has calm charge": (dict(A=2.0, a0=0.4, eps=0.5, f=(0.0, 1.0)), dict(m=((0.3, 0.8, 0.0), (0.7, 0.8, 1.0)), w=((0.3, 0.3), (0.9, 1.2)), rough=0.3, S=0.2, tilt=0.05, wave=((1, 0.06, 0.7), (2, 0.03, 2.0)), beat=((1, 0.25, 2.2), (2, 0.2, 0.4)))),
         "both have": (dict(A=0.8, a0=0.3, eps=1.0, f=(0.3, 1.0)), dict(m=((0.4, 0.5, 0.4), (0.6, 0.8, 1.6)), w=((0.4, 0.6), (0.45, 1.4)), rough=0.2, S=-0.2, tilt=-0.1, wave=((1, 0.03, 1.0), (3, 0.01, 0.0)), beat=((0, 0.1, 0.0), (1, -0.15, 0.3), (3, 0.1, 1.5))))}


def slopes(s):
    """the matrix that takes the slope of what is known at the places s, as if it were one polynomial"""
    d = s[:, None] - s[None] + np.eye(len(s)); w = 1 / d.prod(1); m = w[None] / w[:, None] / d; m -= np.diag(np.diag(m)); return m - np.diag(m.sum(1))


def half(W, st, z, T, n, power, sign):
    """the world on one side of the moment, at the moment itself and at n moments (Gauss's) up to T; the weights and the slopes in time for sums over that side; every field of the action on the finer grid with its slopes along the height and in time"""
    x, w = np.polynomial.legendre.leggauss(n); e = T**(1 / power); s = np.concatenate([[0], e * (1 + x) / 2]); S, Z = [st], [z]
    for a, b in zip(s, s[1:]): st, z = move(W, st, z, a, b, 2, power, sign); S.append(st); Z.append(z)
    f = power * s**(power - 1); wt = np.concatenate([[0], e * w / 2 * f[1:]]); Dt = sign * slopes(s); Dt[1:] /= f[1:, None]; Dt[0] = 0; return ready(W, S, Z, wt, Dt, sign * s**power, 1)


def ready(W, S, Z, wt, Dt, t, helper):
    g = lambda q: np.array([z[q] for z in Z]); f = lambda q: np.array([y[q] for y in S]); r, b, N, k, psi = f("r"), g("b"), g("N"), f("k")[:, None], f("z")
    F = dict(a=r * b, b=b * np.exp(psi), d=b * np.exp(-psi), N=N, V=0 * b, Y=g("Y"), P=g("p") / (r * b)); F["l"] = (r * b**3 * ((Dt @ b) / b - N * (k / 3 - g("Q") / b**3))) @ W.J.T
    X = [np.array([q["X"][i] for q in S]) for i in (0, 1)]; h = dict(S=S, Z=Z, wt=wt, Dt=Dt, t=t, X=X, T=[[W.at(x) for x in y] for y in X], F=F, nu=g("nu")[:, None], m=S[0]["m"])
    h["fine"] = {q: three(W, h, F[q]) for q in F}; return h


def three(W, h, q): return q @ W.I.T, (q @ W.D.T) @ W.I.T, (h["Dt"] @ q) @ W.I.T
def mirror(W, h):
    """the same stretch run backwards in time: the momenta change their signs, nothing else"""
    S = [{**s, "k": -s["k"], "S": -s["S"], "Z": -s["Z"], "w": [-w for w in s["w"]]} for s in h["S"]]; return ready(W, S, [{**z, "Q": -z["Q"]} for z in h["Z"]], h["wt"], -h["Dt"], -h["t"], -1)


def action(W, h, q=None, d=None, e=0.0, hf=1.0):
    """the action of a flat world with straight axes over a stretch of time and the box, term by term (see TERMS) and place by place: LCC18's action, nothing in it is drawn from the solved equations; all sums over the height on the finer grid. The field q is changed by e d. hf: a factor on the helper, 1 in the action"""
    f = dict(h["fine"]); X, T, nu = h["X"], h["T"], h["nu"]; wt, Dt = h["wt"][:, None], h["Dt"]; at = {j: [np.array([t @ y for t, y in zip(T[i], h["F"][j])]) for i in (0, 1)] for j in ("N", "a", "V", "Y")}
    if q == "nu": nu = nu + e * d[:, :1]
    elif isinstance(q, str):
        f[q] = tuple(u + e * v for u, v in zip(f[q], three(W, h, d)))
        if q in at: at[q] = [y + e * np.array([t @ v for t, v in zip(T[i], d)]) for i, y in enumerate(at[q])]
    elif q is not None:
        X = [x + e * d * (i == q) for i, x in enumerate(X)]; T = [[W.at(x) for x in y] if i == q else T[i] for i, y in enumerate(X)]; at = {j: [np.array([t @ y for t, y in zip(T[i], h["F"][j])]) if i == q else at[j][i] for i in (0, 1)] for j in at}
    (a, ax, aT), (b, bx, bT), (c, cx, cT), (N, Nx, _), (V, Vx, _), (Y, Yx, _) = (f[j] for j in ("a", "b", "d", "N", "V", "Y")); P = f["P"][0]; v = a * b * c; s = hf * f["l"][1] / v
    k1, k2, k3 = ((aT - V * ax) / a - Vx - s) / N, ((bT - V * bx) / b - s) / N, ((cT - V * cx) / c - s) / N; g = wt * W.A / W.Mf; G16 = g / (16 * PI * G); mine = lambda i, y: wt * W.dq * h["m"][i] * y
    return [G16 * N * v * (k1**2 + k2**2 + k3**2), -G16 * N * v * (k1 + k2 + k3)**2, G16 * 2 * N * bx * cx / a, G16 * 2 * Nx * (bx * c + cx * b) / a, -G16 * 2 * W.Lam * N * v, g * v * P * Yx, -g * v * N * W.pull(a * P)[1], g * v * Y * nu,
            np.concatenate([-mine(i, np.sqrt(at["N"][i]**2 - at["a"][i]**2 * (Dt @ X[i] + at["V"][i])**2)) for i in (0, 1)], 1), np.concatenate([-mine(i, W.f[i] * at["Y"][i]) for i in (0, 1)], 1)]


FIELDS = (("a", "length across"), ("b", "one length along"), ("d", "the other"), ("N", "clock"), ("l", "helper"), ("V", "drift"), ("Y", "potential"), ("P", "flux"), ("nu", "even number"), (0, "places of kind 1"), (1, "places of kind 2"))
def left(W, halves, T, zero=False, wrong=False):
    """every field is changed a little, one after the other, by smooth changes that end within the stretch of time and are NOT zero at the moment (zero: that are zero there); how much of the first-order change of the action is left when all pieces are added, over the sum of their sizes; the worst of three changes. wrong: the same again with one per cent too much of each term"""
    rng = np.random.default_rng(19); c = 2 * PI / W.A; out = [{} for _ in range(12 if wrong else 1)]
    for q, name in FIELDS:
        for _ in range(3):
            am, ph, tl = rng.uniform(-1, 1, 4), rng.uniform(0, 6, 4), rng.uniform(-1, 1); x = c * (W.x if isinstance(q, str) else W.q); shape = sum(a * np.cos(m * x + p) for m, a, p in zip(range(4), am, ph)); tot = [[] for _ in range(11)]
            for h in halves:
                y = h["t"] / T; d = np.outer((1 - y**2)**2 * (2 * y if zero else 1 + tl * y), 1 + 0 * shape if q == "nu" else shape); f = [action(W, h, q, d, e) for e in (1e-5, -1e-5)]
                for o, a, b in zip(tot, *f): o.append(((a - b) / 2e-5).ravel())
                if wrong: tot[10].append(np.concatenate([((a - b) / 2e-5).ravel() for a, b in zip(*[action(W, h, q, d, e, 1.01) for e in (1e-5, -1e-5)])]))
            t = [np.concatenate(o) if o else 0 for o in tot]; total, size = sum(o.sum() for o in t[:10]), sum(np.abs(o).sum() for o in t[:10])
            for o, r in zip(out, [total] + ([total + 0.01 * o.sum() for o in t[:10]] + [t[10].sum()] if wrong else [])): o[name] = max(o.get(name, 0), abs(r) / size)
    return out


def limits_used(W, seen): return {q: max(limits(W, *x)[q] for x in seen) for q in ("growth", "clock", "depth", "reach", "shallow", "eps")}


def layers(W, z):
    """in how many layers the push acts, and which way in each"""
    g = np.sign(z["g"]); return int(((g != 0) & (np.roll(g, 1) != g)).sum()), int(g.min()), int(g.max())


SEEN = {"clock's rate": lambda W, s, q: q["N"], "potential": lambda W, s, q: q["Y"], "length across": lambda W, s, q: s["r"] * q["b"], "lengths along": lambda W, s, q: q["b"], "wave": lambda W, s, q: s["z"], "places": lambda W, s, q: np.concatenate(s["X"]), "speeds": lambda W, s, q: np.concatenate(W.rates(s, q)["X"]), "flux's number": lambda W, s, q: np.array([q["P0"]])}
def powers(W, st, T):
    """the world after the moment, less the same world with the push taken away: with which power of the time each field's difference grows. The world without the push goes on smoothly from the world before the moment"""
    ts = [T / 256, T / 64, T / 16]; out = []; th = W.th
    for w in (th, 0.999):
        W.th, W.inv = w, None; s, q, a, o = st, None, 0, []
        for t in ts: s, q = move(W, s, q, a, t**0.5, 4, 2, 1); a = t**0.5; o.append({n: f(W, s, q) for n, f in SEEN.items()})
        out.append(o)
    W.th, W.inv = th, None; d = {n: [np.abs(a[n] - b[n]).max() for a, b in zip(*out)] for n in SEEN}; return {n: (np.log(x[1] / x[0]) / np.log(4), np.log(x[2] / x[1]) / np.log(4), x[2]) for n, x in d.items()}


def run(name):
    kw, sk = cases[name]; T = 0.02; out = []; line = lambda n, ok, say: out.append((bool(ok), f"PASS  {n}: {say}" if ok else f"FAIL  {n}. NOT SHOWN HERE; the words that follow are those of a pass, only the numbers are this run's: {say}")); say = lambda L: ", ".join(f"{q} {v:.0e}" for q, v in L.items())
    W, st, z = world(32, kw, sk); B, A = half(W, st, z, T, 6, 1, -1), half(W, st, z, T, 10, 2, 1); s1, z1 = move(W, st, z, 0, T**0.5, 16, 2, 1); s0, z0 = move(W, st, z, 0, T, 8, 1, -1)
    out.append((None, f"{name}: at the moment the flux reaches the threshold {W.th:.3f} at one height up and at one height down; clock's rate {z['N'].min():.4f} to {z['N'].max():.4f}, across {np.min(st['r'] * z['b']):.2f} to {np.max(st['r'] * z['b']):.2f}, the two lengths along in the ratio {np.exp(2 * st['z']).min():.2f} to {np.exp(2 * st['z']).max():.2f}; followed from {T} / H before to {T} / H after"))
    fb, fa = [q["full"] for q in B["Z"][1:]] + [z0["full"]], [q["full"] for q in A["Z"][1:]] + [z1["full"]]; lay = {layers(W, q) for q in A["Z"][1:]}; w = [np.mean(q["g"] != 0) / t**0.5 for q, t in zip(A["Z"][3:], A["t"][3:])]
    line("the push sets in out of silence", max(fb) < 1 and not any(q["acts"] for q in B["Z"] + [z0]) and min(fa) > 1 and lay == {(2, -1, 1)} and max(w) / min(w) < 1.2, f"before, the flux's height goes up from {z0['full']:.3f} to 1 of the threshold and the push acts nowhere; after, up to {z1['full']:.3f}, and it acts in two layers, one each way, at last on {100 * np.mean(z1['g'] != 0):.0f} per cent of the height; their width goes like the root of the time (its ratio to that stays within {max(w) / min(w):.2f})")
    P = powers(W, st, T); want = {"clock's rate": 1.5, "potential": 1.5, "length across": 2.5, "lengths along": 2.5, "wave": 2.5, "flux's number": 1.0}
    line("how smooth", all(abs(P[n][0] - p) < 0.06 for n, p in want.items()) and P["places"][0] > 2.4 and P["speeds"][0] > 1.4, "after the moment what the push adds grows with these powers of the time: " + ", ".join(f"{n} {p[0]:.2f}" for n, p in P.items()) + ". So clock's rate and potential have one slope in time there and no second, lengths, wave and places have two, and the flux's number has none")
    far = []
    for n in (8, 16, 32): q, y = move(W, s0, None, 0, 2 * T, n); far.append(max(np.abs(y["N"] - z1["N"]).max(), np.abs(y["b"] - z1["b"]).max(), np.abs(np.concatenate(q["X"]) - np.concatenate(s1["X"])).max()))
    line("run through it by equal steps that know nothing of the moment", far[2] < 1e-7 and far[2] < far[0] / 8, f"8, 16, 32 steps end {far[0]:.0e}, {far[1]:.0e}, {far[2]:.0e} from the world that was started at the moment")
    miss = []
    for M in (32, 64):
        w = Across(M, th=W.th, **kw); q = start(w, sk); q, y = move(w, q, None, 0, (T / 4)**0.5, 6, 2, 1); d = w.rates(q, y); vol = 0
        a, b = w.slice(step(q, d, 1e-4), y["u"]), w.slice(step(q, d, -1e-4), y["u"]); miss.append((np.abs((a["Q"] - b["Q"]) / 2e-4 - d["own"]).max() / np.abs(d["own"]).max(), abs((a["V"] - b["V"]) / 2e-4 - d["V"]) / d["V"], abs(balance(w, step(q, d, 1e-4)) - balance(w, step(q, d, -1e-4))) / 2e-4))
    line("equations that were not used, a quarter of the way after", miss[1][0] < 2e-3 and miss[1][1] < 1e-6 and miss[1][2] < 1e-6, "two rates of the unequal growth at each height, of the volume, and of the sum of matter's and the wave's momenta differ by " + " and ".join(f"{a:.0e}, {b:.0e}, {c:.0e}" for a, b, c in miss) + " with 32 and 64 heights")
    seen = list(zip(B["S"] + A["S"] + [s0, s1], B["Z"] + A["Z"] + [z0, z1])); most = limits_used(W, seen)
    line("within the limits", max(most.values()) <= 1, f"at {len(seen)} moments, the most that is used up of each: " + ", ".join(f"{q} {v:.2g}" for q, v in most.items()))
    q, y = A["S"][5], A["Z"][5]; c = 2 * PI / W.A * W.x; rng = np.random.default_rng(19); off = 0
    for _ in range(6):
        e = rng.uniform(-0.1, 0.1, 5); u = y["u"].copy(); u[:32] += e[0] + e[1] * np.cos(c) + e[2] * np.sin(2 * c); u[32:64] *= 1 + e[3] * np.cos(c) + e[4] * np.sin(c); W.inv = None; x = W.slice(q, u); off = max(off, np.abs(x["u"] - y["u"]).max() if x["rest"] < 1e-9 else np.inf)
    line("six other first guesses, up to 0.2 away, soon after", off < 1e-9, f"the same slice to {off:.0e}")
    L, *wrong = left(W, (B, A), T, wrong=True); ok = lambda L: max(v for q, v in L.items() if "places" not in q and q != "flux") < 1e-7 and L["flux"] < 1e-4 and max(L.values()) < 1e-4 and max(v for q, v in L.items() if "places" in q) < 5e-6
    line("the action does not change to first order across the moment", ok(L), "under changes that are not zero at the moment, left over of the pieces that cancel: " + say(L))
    times = {n: max(x[q] / max(L[q], 1e-9) for q in L) for n, x in zip(TERMS, wrong)}
    line("an error of one per cent in a term of the action would show", min(v for n, v in times.items() if n != "helper") > 30, "in some field the rest grows " + ", ".join(f"{v:.0f} times ({n})" for n, v in times.items()) + ". The helper is nearly zero here, so an error in it does not show")
    R = mirror(W, B); one, two, both = left(W, (B,), T, True)[0], left(W, (R,), T, True)[0], left(W, (B, R), T)[0]
    line("a world that turns at the moment into its own mirror image in time is told apart", ok(one) and ok(two) and min(both[q] for q in ("length across", "one length along", "the other", "places of kind 1", "places of kind 2")) > 0.1, "under changes that are zero at the moment nothing is left on either side of it (" + f"{max(one.values()):.0e} and {max(two.values()):.0e}), though no field jumps there; under changes that are not zero there, of the pieces is left: " + say(both))
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool: res = [x for r in pool.map(run, cases) for x in r]
    print("\n".join(s for _, s in res)); bad = sum(ok is False for ok, _ in res)
    print("ALL PASS" if bad == 0 else f"{bad} of {sum(ok is not None for ok, _ in res)} FAIL")
