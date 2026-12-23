"""GWP4, T1 and T2 of FROZEN_CRITERIA.md: does matter hold together under the switch written as an action?
  python3 -B gwp4_band.py   -> gwp4_band.out / .json   (about a minute, four processes)
Units: s_c = 1, mean density 1, box 1. Energy of the charge: p^2/2 + y rho_l F(q), F = 1/(1 + q^4), q the random speed squared per direction, averages over a length l (Gaussian). y constant, no gravity.
Law of growth (Maxwellian, waves along z, exp(-i w t)): from the linear Vlasov equation with energy p^2/2 + y[F + F'(|p-u|^2/3 - q)].
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.special import wofz, ndtri
HERE = os.path.dirname(os.path.abspath(__file__)); END = "GWP4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
F = lambda q: 1 / (1 + q ** 4); F1 = lambda q: -4 * q ** 3 / (1 + q ** 4) ** 2; F2 = lambda q: (-12 * q ** 2 * (1 + q ** 4) + 32 * q ** 6) / (1 + q ** 4) ** 3
M_ = lambda y, q: 1 + 2 / 3 * y * (F1(q) + q * F2(q)); AL = lambda y, q: 1 + 2 / 3 * y * F1(q)
def D(g, y, q, W=1.):
    """the growth law at rate g per (k): zero where a wave exp(g k t) lives"""
    al = AL(y, q); c = 1j * g / al; w = c / math.sqrt(2 * q); I0 = 1 + w * 1j * math.sqrt(math.pi) * wofz(w); I1 = c * I0; I2 = q + c * I1; I3 = c * I2; I4 = 3 * q * q + c * I3
    A, B = y * F2(q) * W, -2 / 3 * y * F1(q) * W; J1 = (I4 - 2 * q * I2 + 5 * q * q * I0) / 9; J2 = (I3 - q * I1) / 3; a = al * q
    return ((1 + A * J1 / a) * (1 + B * I2 / a) - A * B * J2 ** 2 / a ** 2).real
def rate(y, q, W=1.):
    """largest growing root g of D (rate = g k), 0 if there is none"""
    if AL(y, q) <= 0: return float("nan")
    x = np.geomspace(1e-5, 20 * math.sqrt(q), 4000); d = np.array([D(v, y, q, W) for v in x]); s = np.where(np.sign(d[1:]) != np.sign(d[:-1]))[0]
    if not len(s): return 0.
    a, b = x[s[-1]], x[s[-1] + 1]
    for _ in range(60): m = .5 * (a + b); a, b = (m, b) if np.sign(D(m, y, q, W)) == np.sign(D(a, y, q, W)) else (a, m)
    return .5 * (a + b)
def particles(y, q0, T, n=9000, ng=64, l=.03, d0=1e-3, dt=.01):
    """the same medium as particles. Start: n random momenta, each with its mirror image, each at 8 evenly spaced places, so the even medium makes no ripple of its own up to the 8th wave (DEPARTURES D1); the seed is carried by the weights: the growing wave of the law, or a plain ripple of heat where none grows. Energy and momentum drift, the ripple in q against time, the spread of q at the end"""
    R = np.random.default_rng(20261223); s = math.sqrt(q0); pz = R.standard_normal(n); pt = -2 * np.log(R.random(n)); pz = np.concatenate([pz, -pz]); pt = np.concatenate([pt, pt]); c0 = math.sqrt(q0 * 3 / (pz ** 2 + pt).mean()); pz, pt = pz * c0, pt * c0 ** 2
    x = (np.repeat(R.random(n)[None], 2, 0).ravel()[None] / 8 + np.arange(8)[:, None] / 8).ravel(); pz, pt = np.tile(pz, 8), np.tile(pt, 8); N = len(x); dx = 1. / ng; kk = 2 * math.pi; W1 = math.exp(-(kk * l) ** 2); al = AL(y, q0); g = rate(y, q0, W1); h = (pz ** 2 + pt) / 3 - q0
    if g > 0:
        c = 1j * g / al; z = c / math.sqrt(2 * q0); I0 = 1 + z * 1j * math.sqrt(math.pi) * wofz(z); I1 = c * I0; I2 = q0 + c * I1; I3 = c * I2; I4 = 3 * q0 * q0 + c * I3; A, B, a = y * F2(q0) * W1, -2 / 3 * y * F1(q0) * W1, al * q0; J1 = (I4 - 2 * q0 * I2 + 5 * q0 * q0 * I0) / 9; J2 = (I3 - q0 * I1) / 3
        du = -(1 + A * J1 / a) / (B * J2 / a) if abs(B * J2) > 1e-12 else 0; e = -(pz / (pz - c)) * (A * h + B * pz * du) / a
    else: e = h / q0
    w = (1 + d0 * (e * np.exp(1j * kk * x)).real) / N; w /= w.sum(); pz = pz - (w * pz).sum()
    k = 2 * np.pi * np.fft.rfftfreq(ng, dx); Wk = np.exp(-.5 * (k * l) ** 2); sm = lambda a: np.fft.irfft(np.fft.rfft(a) * Wk, ng)
    def grid(x, pz):
        X = (x % 1) * ng; j = X.astype(int) % ng; fr = X - np.floor(X); j1 = (j + 1) % ng; p2 = pz * pz + pt
        dep = lambda a: sm(np.bincount(j, w * a * (1 - fr), ng) + np.bincount(j1, w * a * fr, ng)) / dx
        r, P, Tt = dep(np.ones(N)), dep(pz), dep(p2); u = P / r; q = (Tt / r - u * u) / 3; return j, j1, fr, p2, r, u, q
    def rhs(x, pz):
        j, j1, fr, p2, r, u, q = grid(x, pz); f1 = F1(q); a, b, c = sm(y * (F(q) + f1 * (u * u / 3 - q))), sm(y * f1 / 3), sm(-2 / 3 * y * f1 * u); at = lambda z: z[j] * (1 - fr) + z[j1] * fr; gr = lambda z: (z[j1] - z[j]) / dx
        return pz + 2 * at(b) * pz + at(c), -(gr(a) + gr(b) * p2 + gr(c) * pz)
    def look(x, pz): j, j1, fr, p2, r, u, q = grid(x, pz); return .5 * (w * p2).sum() + y * (r * F(q)).sum() * dx, (w * pz).sum(), 2 * abs(np.fft.rfft(q)[1]) / ng, q
    H0, P0, A0, _ = look(x, pz); tt, am = [0.], [A0]; t = 0
    while t < T - 1e-9:
        a1, b1 = rhs(x, pz); a2, b2 = rhs(x + .5 * dt * a1, pz + .5 * dt * b1); a3, b3 = rhs(x + .5 * dt * a2, pz + .5 * dt * b2); a4, b4 = rhs(x + dt * a3, pz + dt * b3)
        x = x + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4); pz = pz + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4); t += dt
        if round(t / dt) % 4 == 0: H, P, A, q = look(x, pz); tt.append(t); am.append(A)
    return dict(dH=abs(H - H0) / y, dP=abs(P - P0) / s, t=tt, a=am, qmin=float(q.min()), qmax=float(q.max()), W=float(Wk[1] ** 2))
CASES = [(1.2, .65, 4.), (1.0, .70, 5.), (.5, .65, 5.), (1.2, .25, 5.)]
def one(c): return particles(*c)
if __name__ == "__main__":
    LG = []; bad = 0; OUT = []
    def P(s): print(s, flush=True); LG.append(s)
    x = np.linspace(.01, 1.5, 6000); v = -(F1(x) + x * F2(x)); P("power 8: M > 0 at every random speed needs y < %.3f s_c^2 (worst at s = %.3f s_c); the second condition, y < %.3f s_c^2 (s = %.3f s_c)" % (1.5 / v.max(), math.sqrt(x[v.argmax()]), 1.5 / (-F1(x)).max(), math.sqrt(x[(-F1(x)).argmax()])))
    with ProcessPoolExecutor(4) as ex: R = list(ex.map(one, CASES))
    for (y, q, T), r in zip(CASES, R):
        k = 2 * math.pi; th = rate(y, q, r["W"]) * k; t, a = np.array(r["t"]), np.array(r["a"]); grows = th > 0; top = a.max() / a[0]
        if grows: s = (a > 1.5 * a[0]) & (a < 20 * a[0]) & (t < t[a.argmax()]); got = np.polyfit(t[s], np.log(a[s]), 1)[0] if s.sum() > 4 else float("nan"); ok = abs(got / th - 1) < .2
        else: got = 0; ok = a[len(a) // 2:].max() < 1.5 * a[0]
        ok1 = r["dH"] < 1e-3 and r["dP"] < 1e-3; bad += (not ok) + (not ok1)
        P("%s y %.1f, s %.2f s_c: M %+.2f; growth law %.3f, particles %s; largest ripple %.1f times the first; energy kept to %.1e, momentum to %.1e%s" % ("PASS" if ok and ok1 else "FAIL", y, math.sqrt(q), M_(y, q), th, "%.3f" % got if grows else "do not grow" if ok else "GROW", top, r["dH"], r["dP"], "; at the end s from %.2f to %.2f s_c" % (math.sqrt(max(r["qmin"], 0)), math.sqrt(r["qmax"])) if grows else "")); OUT.append(dict(y=y, q=q, M=M_(y, q), law=th, got=float(got), top=float(top), dH=r["dH"], dP=r["dP"], ok=bool(ok and ok1)))
    P("waves shorter than l: at y 1.2, s 0.81 s_c the rate over k, in units of s_c, for smoothing factor squared 1, 0.8, 0.6, 0.5, 0.4: " + " ".join("%.3f" % rate(1.2, .65, z) for z in (1., .8, .6, .5, .4)))
    P("ALL PASS" if not bad else "%d FAIL" % bad); P(END); json.dump(OUT, open(HERE + "/gwp4_band.json", "w"), indent=0); open(HERE + "/gwp4_band.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
