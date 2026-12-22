"""LGF1 section 7 (a) to (e). python3 -B lgf1_check.py"""
from lgf1_lib import *; from scipy.integrate import solve_ivp
L, bad = [], 0
def ck(ok, s):
    global bad; bad += not ok; L.append(("PASS " if ok else "FAIL ") + s); print(L[-1], flush=True)
for vt, t in ((0.0, 4.731e12), (82.4, 5.815e12)): M = 1e12 * lam(770, -109.3, vt, 1e12, 0, 0, 0); ck(abs(M / t - 1) < .01, f"(a) timing mass, sideways speed {vt}: {M:.4e}, CFG548 {t:.3e}")
R = edge(5.845e12, 0, 0, 0); ck(abs(R / 1440 - 1) < .01, f"(a) still distance for 5.845e12: {R:.1f} kpc, CFG548 1440")
M = 4e12; R = brentq(lambda R: age(R, 0, 0, M, 0, 0, 0, L=False) - T0, 30, 6000); c = (8 * G * M * T0 ** 2 / math.pi ** 2) ** (1 / 3); ck(abs(R / c - 1) < 1e-4, f"(b) no Lambda, no push: still distance {R:.3f} kpc, closed form {c:.3f}")
e = 0.8; a = 500.0; Mk = 3e12; n = math.sqrt(G * Mk / a ** 3); E = 4.0; r = a * (1 - e * math.cos(E)); v = a * n * e * math.sin(E) / (1 - e * math.cos(E)); vt = a * n * math.sqrt(1 - e * e) / (1 - e * math.cos(E)); t = (E - e * math.sin(E)) / n; x = age(r, v, vt, Mk, 0, 0, 0, L=False); ck(abs(x / t - 1) < 1e-5, f"(b) Kepler ellipse, e 0.8, past the far point: time {x/GYR:.6f} Gyr, exact {t/GYR:.6f}")
# (c) both bodies singly, in the plane, forward in time, against the backward relative orbit
f = "canonical"; b = np.array([6e10, 1.2e11]); Q = 2.6 * b * np.array([m6(x, f) for x in b]); M = b + Q; K = Q[0] * Q[1] / M[0] / M[1]
for mu, h in ((0.0, "always"), (0.95, "late"), (3.5, "always")):
    tl = HIST[h]; v0 = speed(770, 17.0, M.sum(), K, mu, tl); tb = 11 * GYR
    def rhs(t, y, back=True):
        x1, x2, v1, v2 = y[:2], y[2:4], y[4:6], y[6:8]; d = x2 - x1; r = np.hypot(*d); u = d / r; S = t < tl; hh = (1 + mu / 1e3 * r) * math.exp(-mu / 1e3 * r); F_ = G * M[0] * M[1] / r ** 2 - S * G * Q[0] * Q[1] * hh / r ** 2; kL = OL * H0 ** 2
        a1 = u * F_ / M[0] + kL * x1; a2 = -u * F_ / M[1] + kL * x2; return np.concatenate([-v1, -v2, -a1, -a2])
    w = M / M.sum(); y0 = np.array([-770 * w[1], 0, 770 * w[0], 0, -v0 * w[1], -17.0 * w[1], v0 * w[0], 17.0 * w[0]]); y = y0; ts = [0.0] + ([tl] if tl < tb else []) + [tb]
    for p, q in zip(ts[:-1], ts[1:]): y = solve_ivp(rhs, (p + 1e-9, q), y, method="DOP853", rtol=1e-11, atol=1e-10).y[:, -1]
    d = y[2:4] - y[:2]; r = np.hypot(*d); v = ((y[6:8] - y[4:6]) @ d) / r; vt = abs(np.cross(d, y[6:8] - y[4:6])) / r; mom = np.abs(M[0] * y[4:6] + M[1] * y[6:8]).max() / (M.sum() * 100)
    rest = age(r, v, vt, M.sum(), K, mu, max(tl - tb, 0)) + tb; ck(abs(rest / T0 - 1) < 1e-5 and mom < 1e-8, f"(c) mu {mu} {h}: bodies singly, 11 Gyr back (d {r:.1f} kpc), rest by the core: age {rest/GYR:.5f} Gyr; momentum left {mom:.0e}")
a, c = (speed(770, 82.4, M.sum(), k, 1000.0, 1e6) for k in (K, 0)); ck(abs(a - c) < 1e-3, f"(d) mu 1000 per Mpc = no push: {a:.4f}, {c:.4f} km/s")
def few(): return [speed(770, 17.0, M.sum(), K, 0.95, HIST["late"]), speed(770, 17.0, M.sum(), K, 3.5, 1e6), edge(M.sum(), K, 0.95, HIST["late"]), lam(770, -109.3, 82.4, M.sum(), K, 0, 1e6)]
p = few(); OPT["hfac"] = 0.5; OPT["rtol"] = 1e-11; q = few(); ck(max(abs(x / y - 1) for x, y in zip(p, q)) < 1e-5, f"(e) finer steps: {np.round(p, 5).tolist()} against {np.round(q, 5).tolist()}")
L.append("ALL PASS" if not bad else f"{bad} FAIL"); print(L[-1]); open(HERE + "/lgf1_check.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
