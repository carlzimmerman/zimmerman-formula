"""LCC27, numbers beside the proof. Nothing here is part of the proof. No measurement is read, only the tables of ECS1 (computed clouds).

    python3 -B closure_2026_12_31/LCC27_a_visible_end_stops_the_even_clock/lcc27_numbers.py

1. The formulas that the Lean files write down, worked out from the metrics with sympy. Every "0" is a check.
2. T1, T2, T3 and the better bound on random slices with matter inside, integrated step by step, a part of them with light outside.
3. The bound for the Sun and the Earth.
4. The late slices inside a hole.
5. T4 beside the clouds of ECS1: when the slices met the singular end there, and the last far time that T4 allows.
Writes lcc27_numbers.out. G = c = 1 but in part 3."""
import math, pathlib, re
import numpy as np
import sympy as sp
from scipy.integrate import quad

HERE = pathlib.Path(__file__).resolve().parent
OUT = open(HERE / "lcc27_numbers.out", "w")


def say(s=""):
    print(s, flush=True)
    OUT.write(s + "\n")


def christoffel(g, x):
    n, gi = len(x), g.inv()
    return [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(n)) / 2)
              for c in range(n)] for b in range(n)] for a in range(n)]


def ricci(g, x, G):
    n = len(x)
    return sp.Matrix(n, n, lambda b, c: sp.simplify(sum(
        sp.diff(G[a][b][c], x[a]) - sp.diff(G[a][b][a], x[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in range(n)) for a in range(n))))


def formulas():
    say("1. The formulas, by symbols")
    s, th, ph, r, t, M = sp.symbols("s theta phi r t M", positive=True)
    R, k = sp.Function("R")(s), sp.Function("k")(s)
    g, x = sp.diag(1, R ** 2, R ** 2 * sp.sin(th) ** 2), (s, th, ph)
    G = christoffel(g, x)
    d = sp.simplify((g.inv() * ricci(g, x, G)).trace() - (2 * (1 - R.diff(s) ** 2) / R ** 2 - 4 * R.diff(s, 2) / R))
    say(f"   scalar curvature of ds^2 + R^2 (round) less 2(1 - R'^2)/R^2 - 4R''/R: {d}")
    K = sp.diag(-2 * k, k * R ** 2, k * R ** 2 * sp.sin(th) ** 2)
    up = g.inv() * K                                     # K^i_j
    say(f"   trace of the bending diag(-2k, k, k): {sp.simplify(up.trace())}; its square less 6k^2: {sp.simplify((up * up).trace() - 6 * k ** 2)}")
    div = sum(sp.diff(up[j, 0], x[j]) + sum(G[j][j][l] * up[l, 0] - G[l][j][0] * up[j, l] for l in range(3)) for j in range(3))
    say(f"   its divergence along s less -2(k' + 3 k R'/R): {sp.simplify(div + 2 * (k.diff(s) + 3 * k * R.diff(s) / R))}")
    # outside: a graph t = f(r) in Schwarzschild's metric. P = r^2 (1 - 2M/r) dt/ds, W = dr/ds; the slice is s -> (t, r), s its length
    F = 1 - 2 * M / r
    P, W = sp.Function("P")(r), sp.Function("W")(r)
    W2 = F + P ** 2 / r ** 4                             # from the unit length: -F (dt/ds)^2 + (dr/ds)^2 / F = 1
    say(f"   outside, -(1 - 2M/r) (dt/ds)^2 + (dr/ds)^2/(1 - 2M/r) less 1: {sp.simplify(-F * (P / (r ** 2 * F)) ** 2 + W2 / F - 1)}")
    g4, y = sp.diag(-F, 1 / F, r ** 2, r ** 2 * sp.sin(th) ** 2), (t, r, th, ph)
    n, e = [-W, P / (r ** 2 * F), 0, 0], [P / (r ** 2 * F), W, 0, 0]     # the unit normal (index down) and the unit vector along the slice (index up)
    G4 = christoffel(g4, y)
    bend = lambda a, b: -(sp.diff(n[b], y[a]) - sum(G4[c][a][b] * n[c] for c in range(4)))
    tidy = lambda q: sp.simplify(sp.expand(q.subs(W.diff(r), W2.diff(r) / (2 * W))).subs(W, sp.sqrt(W2)))
    across = bend(2, 2) / r ** 2
    along = sum(e[a] * e[b] * bend(a, b) for a in range(2) for b in range(2))
    say(f"   outside, size of the normal plus 1: {tidy(-n[0] ** 2 / F + F * n[1] ** 2 + 1)}; normal times slice: {tidy(n[0] * e[0] + n[1] * e[1])}")
    say(f"   outside, bending across plus P/r^3: {tidy(across + P / r ** 3)}; its trace plus P'/r^2: {tidy(along + 2 * across + P.diff(r) / r ** 2)}")
    say("   so P is the same at every r exactly when the trace is zero, and then k^2 = P^2/r^6")
    # the two metrics with one light-like coordinate: w = u (light going out, sign -1) and w = v (ingoing time, sign +1)
    w, up, Rp = sp.symbols("w up Rp")
    m = sp.Function("m")(w)
    for sign, name in ((-1, "light going out, -(1 - 2m(u)/r) du^2 - 2 du dr"), (1, "ingoing time, -(1 - 2m(v)/r) dv^2 + 2 dv dr")):
        H = 1 - 2 * m / r
        gw = sp.Matrix([[-H, sign, 0, 0], [sign, 0, 0, 0], [0, 0, r ** 2, 0], [0, 0, 0, r ** 2 * sp.sin(th) ** 2]])
        xw = (w, r, th, ph)
        Ric = ricci(gw, xw, christoffel(gw, xw))
        rest = Ric.copy()
        rest[0, 0] = 0
        say(f"   {name}: Ricci tensor, first entry {Ric[0, 0]}, all others {0 if rest == sp.zeros(4) else rest}")
    F = sp.Symbol("F")                                   # 1 - 2m/r on the slice s -> (u, r), with slopes up and Rp
    nu, nr = -up, Rp + F * up                            # the unit normal (index up)
    one = -F * up ** 2 - 2 * up * Rp                     # = 1, the unit length of the slice
    say(f"   light going out, size of the normal plus the slice's: {sp.expand(-F * nu ** 2 - 2 * nu * nr + one)}; "
        f"normal times slice: {sp.expand(-F * nu * up - nu * Rp - nr * up)}")
    say(f"   light going out, R'^2 - (R k)^2 less 1 - 2m/r, with R k = the normal's slope of r: {sp.expand(Rp ** 2 - nr ** 2 - F * one)}")
    say("   (so the mass inside is m; and as the normal's u is -u', momentum and energy of the light are equal in size)")
    say()


def lag(M, R_b, C):
    """T - t_b = Int C dr / ((1 - 2M/r) sqrt(r^4 (1 - 2M/r) + C^2)) from R_b on, with x = 1/r"""
    return quad(lambda x: C / ((1 - 2 * M * x) * math.sqrt(1 - 2 * M * x + C * C * x ** 4)), 0, 1 / R_b, limit=200)[0]


def random_slices(want=400, seed=27):
    say(f"2. Random slices with matter inside (seed {seed}), stepped from the centre with Runge and Kutta, 1500 steps to the surface")
    rng = np.random.default_rng(seed)
    n, steps = 4000, 1500
    s = np.linspace(0, 1, 2 * steps + 1)
    a, b = rng.normal(size=(n, 4)), rng.normal(size=(n, 4))
    amp = 10 ** rng.uniform(-2, 0.3, n)
    held = np.arange(n) % 2 == 0                         # every second one: momentum held by the energy
    base = np.einsum("ij,jk->ik", a, np.cos(np.pi * np.outer(np.arange(4), s))) ** 2
    rho = (amp / base.mean(1))[:, None] * base * 3 / (8 * np.pi)
    wave = np.tanh(np.einsum("ij,jk->ik", b, np.sin(np.pi * np.outer(np.arange(1, 5), s))))
    j = np.where(held[:, None], wave * rho, wave * (amp * 10 ** rng.uniform(-1, 1, n))[:, None] * s)
    assert np.isfinite(rho).all() and np.isfinite(j).all()
    h = 1 / steps

    def slope(y, rh, jj):
        R, Rp, K = y
        return np.array([Rp, (1 - Rp ** 2 - 3 * K ** 2 / R ** 4 - 8 * np.pi * rh * R ** 2) / (2 * R), 4 * np.pi * jj * R ** 3])

    def step(y, h, rj):
        k1 = slope(y, *rj[0]); k2 = slope(y + h / 2 * k1, *rj[1]); k3 = slope(y + h / 2 * k2, *rj[1]); k4 = slope(y + h * k3, *rj[2])
        return y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

    y = np.array([np.full(n, h), np.ones(n), np.zeros(n)])
    top, speed, alive = np.full(n, -np.inf), np.full(n, -np.inf), np.ones(n, bool)
    with np.errstate(all="ignore"):
        for i in range(1, steps):
            y = step(y, h, [(rho[:, q], j[:, q]) for q in (2 * i, 2 * i + 1, 2 * i + 2)])
            alive &= np.isfinite(y).all(0) & (y[0] > 1e-3) & (np.abs(y[1]) < 5)
            top = np.where(alive, np.maximum(top, y[1]), top)
            speed = np.where(alive, np.maximum(speed, y[1] + np.abs(y[2]) / y[0] ** 2), speed)
        R_b, Rp, C = y
        M = R_b / 2 * (1 - Rp ** 2 + C ** 2 / R_b ** 4)
        alive &= (Rp > 0) & (2 * M < 0.98 * R_b)
    use = np.flatnonzero(alive)[:want]
    hu, fu = [i for i in use if held[i]], [i for i in use if not held[i]]
    first = lambda M, R: math.sqrt(2 * M * R) / (1 - 2 * M / R) ** 1.5
    second = lambda M, R: M / (1 - 2 * M / R) ** 1.5
    t2 = max(C[i] ** 2 / (2 * M[i] * R_b[i] ** 3) for i in use)
    t3 = max(lag(M[i], R_b[i], abs(C[i])) / first(M[i], R_b[i]) for i in use)
    m1 = max(abs(C[i]) / (M[i] * R_b[i]) for i in hu)
    m2 = max(lag(M[i], R_b[i], abs(C[i])) / second(M[i], R_b[i]) for i in hu)
    t1, sp1 = max(top[i] for i in use) - 1, max(speed[i] for i in hu) - 1
    say(f"   {len(use)} slices, 2M/R_b up to {max(2 * M[i] / R_b[i] for i in use):.3f}")
    say(f"   T1: largest R' less 1                                     {t1:+.1e}   (bound 0)")
    say(f"   T2: largest C^2 / (2 M R_b^3)                              {t2:.4f}   (bound 1)")
    say(f"   T3: largest abs(T - t_b) / its bound                       {t3:.4f}   (bound 1)")
    say(f"   momentum held by the energy ({len(hu)} of them): R' + R abs(k) less 1 {sp1:+.1e}   (bound 0)")
    say(f"                                          abs(C) / (M R_b)   {m1:.4f}   (bound 1)")
    say(f"                        abs(T - t_b) / the better bound      {m2:.4f}   (bound 1)")
    say(f"   momentum free ({len(fu)} of them): abs(C) / (M R_b) up to   {max(abs(C[i]) / (M[i] * R_b[i]) for i in fu):.1f}   (no bound of 1)")
    # the held ones again, now with light going out around the body: j = rho from s = 1 to s = 1 + 20, its density falling as 1/R^2
    y, idx = y[:, hu], np.array(hu)
    glow, u, steps, h = 10 ** rng.uniform(-4, -1.5, len(hu)), np.zeros(len(hu)), 4000, 20 / 4000
    Rb, grew, out = y[0].copy(), np.full(len(hu), -np.inf), np.ones(len(hu), bool)
    rate = lambda y: -1 / (y[1] + y[2] / y[0] ** 2)      # du/ds = -1/(R' + R k)
    light = lambda y: (glow / y[0] ** 2, glow / y[0] ** 2)
    with np.errstate(all="ignore"):
        for i in range(steps):
            z = y
            k1 = slope(z, *light(z)); z2 = y + h / 2 * k1; k2 = slope(z2, *light(z2)); z3 = y + h / 2 * k2; k3 = slope(z3, *light(z3))
            z4 = y + h * k3; k4 = slope(z4, *light(z4))
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            u = u + h / 6 * (rate(z) + 2 * rate(z2) + 2 * rate(z3) + rate(z4))
            grew = np.maximum(grew, u + y[0] - Rb)
            out &= (y[1] > 0) & (y[1] + y[2] / y[0] ** 2 > 1e-3)     # it goes outward and meets earlier and earlier light
    Re, Rpe, Ce = y
    Me = Re / 2 * (1 - Rpe ** 2 + Ce ** 2 / Re ** 4)
    ok = out & (2 * Me < 0.98 * Rb)
    gap = []
    for q in np.flatnonzero(ok):
        T = u[q] + Re[q] + 2 * Me[q] * math.log(Re[q] - 2 * Me[q]) + lag(Me[q], Re[q], Ce[q])
        gap.append(Rb[q] + 2 * Me[q] * math.log(Rb[q] - 2 * Me[q] - u[q]) + second(Me[q], Rb[q]) - T)
    more = (Me / M[idx])[ok]
    say(f"   {int(ok.sum())} of the held ones with light around the body, of up to {more.max() - 1:.0f} times the mass inside:")
    say(f"                        largest growth of u + R outward      {grew[ok].max():+.1e}   (bound 0)")
    say(f"                        bound less T, smallest               {min(gap):+.1e}   (bound 0)")
    say()
    return max(t1, sp1) <= 1e-9 and max(t2, t3, m1, m2) <= 1 and grew[ok].max() <= 1e-9 and min(gap) >= 0


def sun_and_earth():
    say("3. Outside a round body the even clock and the far clocks differ at the surface by at most sqrt(2 M R)/(1 - 2M/R)^(3/2),")
    say("   and by at most M/(1 - 2M/R)^(3/2) if no stuff carries more momentum than energy. For a body at rest they do not differ at all.")
    c = 299792458.0
    say(f"   {'body':7s} {'GM/c^2':>12s} {'R':>12s} {'2M/R':>10s} {'first bound':>24s} {'second bound':>24s}")
    for name, gm, R in (("Sun", 1.32712440018e20, 6.957e8), ("Earth", 3.986004418e14, 6.371e6)):
        M = gm / c ** 2
        w = (1 - 2 * M / R) ** -1.5
        a, b = math.sqrt(2 * M * R) * w, M * w
        say(f"   {name:7s} {M:10.4e} m {R:10.4e} m {2 * M / R:10.3e} {a:10.4e} m = {a / c:.3e} s {b:10.4e} m = {b / c:.3e} s")
    say()


def hole():
    say("4. Late slices inside a hole: M = 1, a shell of light crossed at the ingoing time 0 and the radius b, b^2 = 27/16 + d^2, pull -b")
    say(f"   {'d':>8s} {'b':>10s} {'length from R = b to 3':>24s} {'far time T':>12s}")
    last = None
    for d in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
        b = math.sqrt(27 / 16 + d * d)
        q = lambda r: math.sqrt(((r - 1.5) ** 2 * (r * r + r + 0.75) + d * d) / r ** 4)
        pts = [1.5 + e * d * z for e in (-1, 1) for z in (0, 3, 30) if b < 1.5 + e * d * z < 3]
        v = quad(lambda r: 1 / (q(r) * (q(r) + b / r ** 2)), b, 3, points=pts, limit=2000)[0]
        length = quad(lambda r: 1 / q(r), b, 3, points=pts, limit=2000)[0]
        T = v - 3 + lag(1, 3, -b)
        say(f"   {d:8.0e} {b:10.6f} {length:24.3f} {T:12.3f}" + ("" if last is None else f"   {T - last:+.3f}"))
        last = T
    say("   T grows by the same amount each time d falls by a factor of ten: as late as one likes.")


def clouds():
    """ECS1's clouds: cold matter that falls from rest at infinity, mass 1, radius b at the start. Its tables give, for each cloud whose singular end can
    be seen from far, the far time T_p of the even slice that meets it, its pull, the radius R_p at which that slice crosses the surface, and the radius
    R_0 at which the first light from the end leaves the cloud. The surface falls with R^(3/2) = b^(3/2) - (3/sqrt 2) t, t its own time."""
    fall = lambda R: 2 * math.sqrt(2 * R) + 2 * math.log((math.sqrt(R) - math.sqrt(2)) / (math.sqrt(R) + math.sqrt(2)))
    far = lambda b, R: (b ** 1.5 - R ** 1.5) * math.sqrt(2) / 3 - fall(R)      # Schwarzschild's time at which the surface has the radius R
    say("5. T4 beside ECS1's clouds (M = 1). T_p: far time at which the even slices met the end there. T*: last far time by T4, its two forms")
    say("   (Rmax = b; and with the momentum held, which cold matter does). Times are counted from the cloud's start, t = far(b).")
    say(f"   {'n':>3s} {'b':>7s} {'R_0':>10s} {'t_0':>12s} {'T_p':>12s} {'T* first form':>14s} {'T* second form':>14s} {'T_p/T* (second)':>16s}")
    rows, ok = [], True
    for n in (1, 2, 3):
        text = (HERE.parent / "ECS1_even_clock_at_singular_places" / f"ecs1_scan_{n}.out").read_text()
        for b, T, C, Rp, R0 in re.findall(r"(?m)^\s+(\d+)\s+yes\s+(\S+)\s+(\S+)\s+(\S+)\s+\S+\s+(\S+)\s+YES", text):
            rows.append((n, *map(float, (b, T, C, Rp, R0))))
    share = []
    for n, b, T, C, Rp, R0 in rows:
        start, t0, tb = far(b, b), far(b, R0), far(b, Rp)
        w0, wp = (1 - 2 / R0) ** -1.5, (1 - 2 / Rp) ** -1.5
        first, second = t0 + math.sqrt(2 * b) * w0, t0 + w0
        ok &= R0 <= Rp <= b and tb <= t0 and T <= second <= first                              # T4
        ok &= abs(C) <= Rp and abs(T - tb) <= wp and abs(abs(T - tb) - lag(1, Rp, C)) < 2e-3   # T2, T3 with the momentum held, and the lag itself
        share.append((T - start) / (second - start))
        if b in (20, 30, 60, 100, 1000, 100000):
            say(f"   {n:3d} {b:7.0f} {R0:10.3f} {t0 - start:12.3f} {T - start:12.3f} {first - start:14.3f} {second - start:14.3f} {share[-1]:16.4f}")
    say(f"   all {len(rows)} clouds: T_p comes before T*: {'yes' if ok else 'NO'}; T_p/T* from {min(share):.3f} to {max(share):.3f}")
    say()
    return ok and len(rows) == 31


if __name__ == "__main__":
    formulas()
    good = random_slices()
    sun_and_earth()
    hole()
    say()
    good = clouds() and good
    say("PASS" if good else "FAIL")
    OUT.close()
