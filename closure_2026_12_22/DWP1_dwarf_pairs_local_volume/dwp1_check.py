#!/usr/bin/env python3
"""DWP1 checks (a) to (c) before the forecast."""
import time; import numpy as np; from dwp1_lib import *; from dwp1_lib import _f
from scipy.optimize import brentq
t0 = time.time(); bad = 0; MODELS = sys.argv[1:] or ["L0", "L1", "B", "H"]
def say(ok, s):
    global bad; bad += not ok; print(("PASS " if ok else "FAIL ") + s, flush=True)
# (a) LGF1's timing masses: released near zero distance, lambda only, constant mass; the pair must be at 770 kpc with -109.3 km/s today
for M, vt, ref in ((4.731e12, 0.0, -109.3), (5.815e12, 82.4, -109.3)):
    a = G * M / R ** 2; h = 770 * vt
    # backwards in time equals forwards with the speed turned round: from 770 kpc at +109.3 the pair must reach its closest approach after 13.8 Gyr
    from scipy.integrate import solve_ivp
    f = lambda t, y: [y[1], -np.exp(np.interp(math.log(y[0]), LNR, np.log(a))) * y[0] ** 3 / (y[0] ** 2 + 1) ** 1.5 + h * h / y[0] ** 3 + (1 - 0.3153) * H0 ** 2 * y[0]]
    ev = lambda t, y: y[1] if vt else y[0] - 2.0; ev.terminal = True; ev.direction = 1 if vt else -1
    def age(v): s = solve_ivp(f, [0, 40], [770.0, v], events=ev, rtol=1e-9, atol=1e-9, method="DOP853", max_step=0.5); return s.t_events[0][0] if len(s.t_events[0]) else 40
    v = brentq(lambda v: age(v) - T0, 60, 160, xtol=0.01); say(abs(-v - ref) < 1, f"(a) {M:.3e} Msun, sideways {vt}: {-v:.1f} km/s today (LGF1 {ref})")
k = LINKS[2]; rng = np.random.default_rng(1)
# (a) in the C core itself: the radial pair, run backwards from today, against scipy
a = G * 4.731e12 / R ** 2; r, vr, vt, _ = orbits(a, np.array([770.0]), np.zeros(1), bg=0, vi=np.array([109.26]), ti=1e-6, tend=T0 * 0.98)
from scipy.integrate import solve_ivp
p0 = lambda t, y: [y[1], -G * 4.731e12 * y[0] / (y[0] ** 2 + 1) ** 1.5 + OL * H0 ** 2 * y[0]]; w = solve_ivp(p0, [1e-6, T0 * 0.98], [770.0, 109.26], rtol=1e-10, atol=1e-10, method="DOP853").y[:, -1]; say(abs(r[0] - w[0]) < 1, f"(a) C core: radial pair of 4.731e12, 13.5 Gyr back: {r[0]:.1f} kpc (scipy {w[0]:.1f}), {vr[0]:.0f} km/s ({w[1]:.0f})")
def ref(a, ri, eta):
    """the same orbit with scipy: radial to the largest distance, then again with h growing up to it"""
    p = lambda r: np.exp(np.interp(math.log(r), LNR, np.log(a))) * r ** 3 / (r * r + 1) ** 1.5; sc = lambda t: (OM / OL) ** (1 / 3) * math.sinh(1.5 * math.sqrt(OL) * H0 * t) ** (2 / 3)
    F = lambda t, y, h: [y[1], -p(y[0]) + h * h / y[0] ** 3 + OL * H0 ** 2 * y[0] - 0.5 * OM * H0 ** 2 * y[0] / sc(t) ** 3]; ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = -1; o = dict(rtol=1e-7, atol=1e-7, method="RK45", max_step=0.25)
    s = solve_ivp(lambda t, y: F(t, y, 0.0), [TZ, T0], [ri, HI * ri], events=ev, **o); tm, rm = s.t[-1], s.y[0][-1]; hc = eta * math.sqrt(p(rm) * rm) * rm; s = solve_ivp(lambda t, y: F(t, y, hc * min(1, t / tm)), [TZ, T0], [ri, HI * ri], **o); return s.y[0][-1], s.y[1][-1], hc / s.y[0][-1]
for m in MODELS:
    a = pull(m, k, "canonical"); q = np.array([40.0, 60.0, 80.0]); e = np.array([0.5, 0.8, 0.3]); r, vr, vt, _ = orbits(a, q, e); W = np.array([ref(a, x, y) for x, y in zip(q, e)]); D = np.abs(np.array([r, vr, vt]).T - W).max(0)
    say(D[0] < 1 and D[1] < 0.5 and D[2] < 0.5, f"(a) C core against scipy, {m}: distances {np.round(r)} kpc, largest differences {D[0]:.2f} kpc, {D[1]:.2f} and {D[2]:.2f} km/s")
    n = 1200; ri = np.geomspace(0.3, 110, n); et = np.random.default_rng(3).random(n); C = [orbits(a, ri, et, eps=x) for x in (0.04, 0.02)]; S = [[np.sqrt(np.mean(c[1][g] ** 2 + c[2][g] ** 2)) for g in (c[0] < 30, (c[0] >= 30) & (c[0] < 150), (c[0] >= 150) & (c[0] < 600))] for c in C]
    say(np.max(np.abs(np.array(S[0]) / S[1] - 1)) < 0.03, f"(b) {m}: speeds of all orbits within 30, 150, 600 kpc {np.round(S[0], 1)} km/s; steps half as long {np.round(S[1], 1)}")
    n = 40; ri = np.geomspace(5, 200, n); E = lambda r, v2: 0.5 * v2 + np.interp(np.log(r), LNR, np.concatenate([[0], np.cumsum(0.5 * (a * R ** 4 / (R * R + 1) ** 1.5)[1:] * np.diff(LNR) + 0.5 * (a * R ** 4 / (R * R + 1) ** 1.5)[:-1] * np.diff(LNR))]))
    vi = -0.05 * np.sqrt(np.interp(np.log(ri), LNR, a * R)); eta = np.zeros(n); r, vr, vt, _ = orbits(a, ri, eta, bg=-1, vi=vi, ti=1.0, tend=1.0 + 3 * GYR); vc2 = np.interp(np.log(ri), LNR, a * R)
    say(np.max(np.abs(E(r, vr ** 2 + vt ** 2) - E(ri, vi ** 2)) / vc2) < 1e-3, f"(b) {m}: energy kept to {np.max(np.abs(E(r, vr**2 + vt**2) - E(ri, vi**2)) / vc2):.1e} of the round speed squared, 3 Gyr, plunging orbits")
o = dict(OPT, settled=True); s = [speeds("L0", dict(k, Rp_kpc=q, dD_kpc=float("nan")), "canonical", np.random.default_rng(5), o).std() for q in (10, 30, 100, 300, 600)]
say(max(s) / min(s) < 1.02, f"(c) law alone, settled: spread {np.round(s, 2)} km/s at 10, 30, 100, 300, 600 kpc")
print(f"{bad} failed; {time.time() - t0:.0f} s"); sys.exit(bad > 0)
