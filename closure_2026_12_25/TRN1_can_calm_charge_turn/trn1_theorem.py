"""TRN1 part 1, T1 and the ripple of part 3: what a calm stream keeps, and how calm charge rings.
python3 -B trn1_theorem.py -> trn1_theorem.out      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os; import numpy as np, sympy as sp
H = os.path.dirname(os.path.abspath(__file__)); OUT = []
def say(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
# ---------- 1. computer algebra: the stream's energy in the clock's time, and the loop
say("1. THE STREAM, from Int [(p_m + m Y n_m) dx^m - (e/2)(g^mn p_m p_n + M^2) ds], Y = f y + kap, n_m = (-N, 0, 0, 0) on slices of the clock")
N, m, Y, M, E0 = sp.symbols("N m Y M E0", positive=True); q = sp.symbols("p1:4"); b = sp.symbols("b1:4"); g = sp.Matrix(3, 3, lambda i, j: sp.Symbol("g%d%d" % (min(i, j), max(i, j)))); P = sp.Matrix(q); B = sp.Matrix(b)
# inverse metric: g^00 = -1/N^2, g^0i = N^i/N^2, g^ij = gam^ij - N^i N^j/N^2 ; pi_0 = p_0 - m Y N, pi_i = p_i (n has no part along the slice)
pi0 = sp.Symbol("pi0"); p0 = pi0 + m * Y * N; con = -p0 ** 2 / N ** 2 + 2 * p0 * (B.T * P)[0] / N ** 2 + (P.T * g * P)[0] - (B.T * P)[0] ** 2 / N ** 2 + M ** 2
Ham = N * sp.sqrt(M ** 2 + (P.T * g * P)[0]) - (B.T * P)[0] + N * m * Y
say("   energy = -pi_0 = N sqrt(M^2 + gam^ij p_i p_j) - N^i p_i + N m Y solves the stream's condition:", sp.simplify(con.subs(pi0, -Ham)) == 0, "; pi_i = p_i on the slice")
s = sp.Symbol("s"); X = [sp.Function("x%d" % i)(s) for i in range(3)]; Pp = [sp.Function("p%d" % i)(s) for i in range(3)]; lab = sp.Function("lab")(s); HH = sp.Function("H")(*X, *Pp, lab)
# rate of p_i dx^i/ds under Hamilton's equations, minus d/ds (p_i dH/dp_i - H)
rate = sum(-HH.diff(X[i]) * X[i].diff(s) + Pp[i] * sp.diff(HH.diff(Pp[i]), s) for i in range(3)); left = sp.simplify(sp.expand((rate - sp.diff(sum(Pp[i] * HH.diff(Pp[i]) for i in range(3)) - HH, s)).doit()))
say("   d/dt of p_i dx^i round a loop = Int d(p_i dH/dp_i - H) + Int (dH/dlab) dlab; what is left beside the full differential:", left); say("   so with one state f and one warmth u round the loop NOTHING is left. A label that changes round the loop leaves Int N m y df + Int (N M/E) dM.")
# ---------- 2. numbers: loops in a made-up uneven, changing space-time
rng = np.random.default_rng(5); K = rng.normal(size=(16, 3)) * 1.3; W = rng.normal(size=16) * .7; F = rng.uniform(0, 6.28, 16)
def waves(k, x, t, amp): a = K[k][0] * x[0] + K[k][1] * x[1] + K[k][2] * x[2] + W[k] * t + F[k]; return amp * np.sin(a), amp * np.cos(a) * K[k][:, None]
def field(x, t):
    """lapse, shift, inverse metric of the slice, push potential and a potential A_i along the slice (sabotage), with slopes"""
    n_, dn = waves(0, x, t, .15); n2, dn2 = waves(1, x, t, .1); Nn = 1 + n_ + n2; dN = dn + dn2; S, dS = zip(*[waves(2 + i, x, t, .12) for i in range(3)]); G = [[None] * 3 for _ in range(3)]; dG = [[None] * 3 for _ in range(3)]; c = 5
    for i in range(3):
        for j in range(i, 3): v, d = waves(c, x, t, .1); c += 1; G[i][j] = G[j][i] = v + (1. if i == j else 0.); dG[i][j] = dG[j][i] = d
    y, dy = waves(11, x, t, .4); y2, dy2 = waves(12, x, t, .3); A, dA = zip(*[waves(13 + i, x, t, .2) for i in range(3)]); return Nn, dN, np.array(S), np.array(dS), np.array(G), np.array(dG), y + y2, dy + dy2, np.array(A), np.array(dA)
def rhs(z, t, f, u, along):
    x, p = z[:3], z[3:]; Nn, dN, S, dS, G, dG, y, dy, A, dA = field(x, t); k = p - (along * f * A); Gk = np.einsum("ij...,j...->i...", G, k); e = np.sqrt((1 + u) ** 2 + (k * Gk).sum(0)); v = Nn * Gk / e - S
    dH = dN * e + Nn / (2 * e) * np.einsum("i...,ijk...,j...->k...", k, dG, k) - np.einsum("ik...,i...->k...", dS, k) + dN * f * y + Nn * f * dy - along * f * np.einsum("i...,ik...->k...", v, dA); return np.concatenate([v, -dH])
def loop(n=2048, steps=600, T=1.5, f=1., u=0., along=0.):
    a = np.arange(n) * 2 * np.pi / n; x = np.array([.8 * np.cos(a), .5 * np.sin(a), .3 * np.sin(2 * a)]); p = np.array([.3 * np.sin(a) + .1, .4 * np.cos(a), .2 * np.cos(a) - .1]); z = np.concatenate([x, p]); fr = np.fft.fftfreq(n, 1 / n); f_ = f(a) if callable(f) else np.full(n, f); u_ = u(a) if callable(u) else np.full(n, u)
    own = lambda z, t: z[3:] - along * f_ * field(z[:3], t)[8]   # a bit's own momentum: what is kept is the whole pi, and with a push along the slice the two differ (D1)
    circ = lambda z, t: float((own(z, t) * np.fft.ifft(1j * fr * np.fft.fft(z[:3]), axis=1).real).sum() * 2 * np.pi / n); size = lambda z, t: float(np.abs(own(z, t) * np.fft.ifft(1j * fr * np.fft.fft(z[:3]), axis=1).real).sum() * 2 * np.pi / n); C = [circ(z, 0.)]; h = T / steps
    for i in range(steps):
        t = i * h; k1 = rhs(z, t, f_, u_, along); k2 = rhs(z + h / 2 * k1, t + h / 2, f_, u_, along); k3 = rhs(z + h / 2 * k2, t + h / 2, f_, u_, along); k4 = rhs(z + h * k3, t + h, f_, u_, along); z = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return C[0], circ(z, T), size(z, T)
say("\n2. IN NUMBERS: a loop of 2048 bits carried along in an uneven, changing space-time with an uneven push, speeds up to a large part of light's"); smooth = lambda a: .5 + .5 * np.sin(a)
for nm, kw, want in (("calm charge, one warmth", {}, True), ("free charge", dict(f=0.), True), ("SABOTAGE: a push potential with a part along the slice", dict(along=1.), False), ("SABOTAGE: half the loop free, half calm", dict(f=smooth), False), ("warmth uneven round the loop, 0 to 1e-6 (as large as touches make it)", dict(u=lambda a: 1e-6 * smooth(a)), None)):
    a, b_, c = loop(**kw); d = abs(b_ - a) / c; say("   %-72s circulation %.9f -> %.9f, change %.1e of the loop's size%s" % (nm, a, b_, d, "" if want is None else "  [%s]" % ("kept, PASS" if want and d < 1e-8 else "changed, SEEN" if not want and d > 1e-3 else "FAIL")))
# ---------- 3. the ripple
say("\n3. THE RIPPLE of settled calm charge (slow equations): density r (1 + d), pull and push slopes linear in the ripple exp(i k x)")
rho, k2, G4, E, c2, w = sp.symbols("rho k2 G4 E c2 w", positive=True); d, ph, yy = sp.symbols("d ph yy")   # G4 = 4 pi G; c2 = square of the cosine between k and the resting pull; D = E/(1+E) in units of a0
Dl, Dt = 1 / (1 + E) ** 2, 1 / (1 + E); epsk = Dl * c2 + Dt * (1 - c2); sol = sp.solve([-k2 * ph - G4 * rho * d, -k2 * epsk * yy + G4 * rho * d * 1], [ph, yy], dict=True)[0]   # Poisson; div P = rho with P = D(E) along the push: -k^2 eps_k (-y) ...
w2 = sp.simplify(-(k2 * (sol[ph] + sol[yy])) / d * -1); w2 = sp.factor(sp.simplify(k2 * (sol[ph] + sol[yy]) / d)); say("   omega^2 =", w2); say("   the wave number drops out:", not w2.has(k2), "; across the pull:", sp.factor(w2.subs(c2, 0)), "; along it:", sp.factor(w2.subs(c2, 1))); say("   One frequency for every wavelength: a ripple does not travel, there is no speed of sound, and a body of any speed v sets off the waves with k.v = omega. (Idea 864's limit of slip does not exist.)")
open(H + "/trn1_theorem.out", "w").write("\n".join(OUT) + "\nTRN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
