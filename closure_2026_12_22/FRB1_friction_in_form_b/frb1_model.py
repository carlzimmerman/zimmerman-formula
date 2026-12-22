#!/usr/bin/env python3
"""FRB1 shared model: three faint galaxies, the law's pull, the held charge (the law's own halo), hot-star speeds, and the friction of the worlds
L, H, S by SSC1's formula, written anew.  Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.9778 Gyr.
Run alone: checks K8 (against SSC1's stored wake runs) and a unit check in SI.   --planted: the law's strengthening left out of L.
kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import json, os, sys
import numpy as np
from scipy.integrate import cumulative_trapezoid as ct
from scipy.special import erf
G = 4.30091e-6; A0 = {"canonical": 9.3603e-11 * 3.0856776e13, "alt": 1.1312e-10 * 3.0856776e13}; GYR = 0.9777922
R = np.geomspace(1e-3, 400, 5000)
CL = 0.66                                                                                           # L only: SSC1's fitted factor; with factor 1 the formula sinks L 1.6 times too fast (first run, frb1_model_first.out; DEPARTURES D1)
GALS = {"UDG": (1.2e8, 1.9, 0.61), "D8": (1.0e8, 1.2, 0.8), "D7": (1.0e7, 0.7, 0.8)}          # stars, effective radius, Sersic index
RADII, MASSES = (0.5, 1.0, 2.0), (1e5, 1e6); SOFT = 0.005
nu = lambda y, a0: 0.5 + np.sqrt(0.25 + a0 / np.maximum(y, 1e-14))
def sersic(Re, n):
    b = 2 * n - 1 / 3 + 0.009876 / n; t = np.linspace(0, 12, 2500); out = np.empty(len(R))
    for i in range(0, len(R), 250):
        q = np.outer(R[i:i + 250], np.cosh(t)) / Re; d = np.exp(-b * np.minimum(q ** (1 / n), 700)) * b / n * q ** (1 / n - 1) / Re; out[i:i + 250] = np.trapz(d, t, axis=1) / np.pi
    m = ct(4 * np.pi * R ** 2 * out, R, initial=0) + 4 / 3 * np.pi * out[0] * R[0] ** 3; return out / m[-1]
class Gal:
    def __init__(s, name, foot, edge=True):
        s.name, s.foot, s.a0 = name, foot, A0[foot]; s.Mb, s.Re, s.n = GALS[name]; s.rb = s.Mb * sersic(s.Re, s.n)
        s.mb = ct(4 * np.pi * R ** 2 * s.rb, R, initial=0) + 4 / 3 * np.pi * s.rb[0] * R[0] ** 3; s.gN = G * s.mb / R ** 2; s.g = nu(s.gN, s.a0) * s.gN
        s.mt = (s.g - s.gN) * R ** 2 / G; s.rt = np.maximum(np.gradient(s.mt, R) / (4 * np.pi * R ** 2), 0); s.R3 = 52.7 * (s.Mb / 1e10) ** (1 / 3)     # rule 6's edge, CLF4's number
        s.x = s.g / s.a0; s.Vc = np.sqrt(s.g * R); s.sb, s.st = s.jeans(s.rb), s.jeans(s.rt)
    def jeans(s, rho, rt=60.0): q = np.where(R < rt, rho * s.g, 0); I = -ct(q[::-1], R[::-1], initial=0)[::-1]; return np.sqrt(np.maximum(I, 0) / np.maximum(rho, 1e-30))
    def at(s, a, r): return np.interp(r, R, a)
def fchi(X): return erf(X) - 2 * X / np.sqrt(np.pi) * np.exp(-X * X)
def drag(gal, world, r, m, v=None, cold=False, planted=False, parts=False, soft=SOFT):
    """deceleration (km/s per time unit): SSC1's formula, factor 1 (L: 0.66).  cold=True: H with a halo at rest without random speeds"""
    v = gal.at(gal.Vc, r) if v is None else v; tot = []
    for rho, sg, what in ((gal.rb, gal.sb, "stars"), (gal.rt, gal.st, "halo")):
        if what == "halo" and world != "H": tot.append(0.0); continue
        s1 = max(gal.at(sg, r), 1.0); F = 1.0 if (cold and what == "halo") else fchi(v / (np.sqrt(2) * s1)); s2 = 0 if (cold and what == "halo") else s1
        b0 = np.hypot(G * m / (v ** 2 + 2 * s2 ** 2), soft); lb = np.linspace(np.log(b0), np.log(r), 200); b = np.exp(lb); K = ct(rho * R, R, initial=0) + 0.5 * rho[0] * R[0] ** 2
        d = (np.interp(r + b, R, K) - np.interp(np.abs(r - b), R, K)) / (2 * r * b)                                                                       # mean density on the sphere of radius b round the cluster
        if world == "L" and not planted: d = d * nu(np.hypot(gal.at(gal.gN, r), G * m / b ** 2), gal.a0) ** 2
        tot.append((CL if world == "L" else 1.0) * 4 * np.pi * G ** 2 * m * F / v ** 2 * np.trapz(d, lb))
    return tuple(tot) if parts else sum(tot)
def spin_left(gal, world, m, r0, gyr, stop=0.0, C=1.0, planted=False, soft=SOFT):
    """share of the spin left after gyr on a nearly circular orbit, all friction read at the running radius"""
    J = R * gal.Vc; j = np.interp(r0, R, J); j0 = j; dt = 0.01 / GYR
    for _ in range(int(round(gyr / 0.01))):
        r = np.interp(j, J, R)
        if r <= max(stop, 0.03): break
        j -= dt * r * C * drag(gal, world, r, m, planted=planted, soft=soft)
    return j / j0
def cells(): return [(g, f, m) for g in GALS for f in RADII for m in MASSES]
if __name__ == "__main__":
    pl = "--planted" in sys.argv; ok = []; out = []
    P = lambda *a: (print(*a), out.append(" ".join(map(str, a))))
    here = os.path.dirname(os.path.abspath(__file__)); g = Gal("UDG", "canonical")
    P("SI check: law at 2 kpc in SI: g^2/(a0+g) over G M/r^2 =", round(float((lambda gg, a: gg ** 2 / (a + gg) / (6.6743e-11 * g.at(g.mb, 2) * 1.98847e30 / (2 * 3.0856776e19) ** 2))(g.at(g.g, 2) * 1e6 / 3.0856776e19, 9.3603e-11)), 5))
    P("K8: spin left, SSC1's stored wake runs against this file's formula (factor 1 in H and S, 0.66 in L); factor = ln(sim)/ln(formula). The simulations blur the cluster over 0.07 kpc, so the formula does the same here")
    for w, runs in (("L", [(1e6, 1.5, "1.0e+06_r1.5"), (1e6, 2.5, "1.0e+06_r2.5"), (3e6, 2.5, "3.0e+06_r2.5")]), ("H", [(1e6, 2.5, "1.0e+06_r2.5"), (3e6, 2.5, "3.0e+06_r2.5")]), ("S", [(1e6, 1.5, "1.0e+06_r1.5"), (1e6, 2.5, "1.0e+06_r2.5"), (3e6, 2.5, "3.0e+06_r2.5")])):
        f = []
        for m, r0, tag in runs:
            p = os.path.join(here, "..", "SSC1_sinking_star_clusters", "runs", f"{w}_canonical_m{tag}_e0.0_n160_L8.0_s1.json")
            if not os.path.exists(p): P("  no stored run", w, tag); continue
            z = np.array(json.load(open(p))["log"]); k = np.searchsorted(-z[:, 3], -max(0.55 * r0, 0.9)) if w == "L" else len(z) - 1; k = min(k, len(z) - 1); T = z[k, 0]; J = z[:, 4]; Js = np.mean(J[max(k - 2, 0):k + 1]) / J[0]
            a = spin_left(g, w, m, r0, T, planted=pl, soft=0.07); fac = np.log(Js) / np.log(a); f.append(fac); P(f"  {w} m {m:.0e} r0 {r0}: after {T:.2f} Gyr simulation {Js:.3f}, formula {a:.3f}, factor {fac:.2f}")
        q = float(np.exp(np.mean(np.log(f)))); good = 1 / 1.5 <= q <= 1.5; ok.append(good); P(f"  {w}: mean factor {q:.2f} (line 0.67 to 1.5): {'PASS' if good else 'FAILS'}")
    P("\ncells: x = g/a0, speed, star speed, halo speed (km/s), extra share of the pull, orbit time (Gyr), friction times S, L, H in Gyr for 1e6 Msun")
    for foot in A0:
        for name in GALS:
            q = Gal(name, foot)
            for f in RADII:
                r = f * q.Re; v = q.at(q.Vc, r); t = [v / drag(q, w, r, 1e6, planted=pl) * GYR for w in "SLH"]; P(f"  {foot:9s} {name:3s} r {r:4.2f} x {q.at(q.x, r):.3f} V {v:5.1f} s* {q.at(q.sb, r):5.1f} sh {q.at(q.st, r):5.1f} extra {1 - q.at(q.gN, r) / q.at(q.g, r):.2f} T {2 * np.pi * r / v * GYR:.2f}  S {t[0]:7.1f} L {t[1]:6.2f} H {t[2]:6.2f}")
    P("K8", "PASS" if all(ok) else "FAILS"); open(os.path.join(here, "frb1_model_PLANTED.out" if pl else "frb1_model.out"), "w").write("\n".join(out) + "\n"); sys.exit(not all(ok))
