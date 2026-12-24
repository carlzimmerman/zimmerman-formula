"""DHC1: the forecast (FROZEN_CRITERIA.md section 2): how much more mass, and how much more squared random speed, a galaxy holds inside its half-light radius once a cluster has broken its halo. python3 -B dhc1_forecast.py tables | check | show
tables: runs dhc1_halo.c on a grid in x = Re/r_M and ordinary mass, per footing, main and kind, stars n = 4 and 1.5; stored outside git. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, os, subprocess, sys, numpy as np; from concurrent.futures import ThreadPoolExecutor; from scipy.interpolate import RegularGridInterpolator as RGI
ME = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(os.path.dirname(os.path.dirname(ME)), "_external_data", "dhc1"); EXE = os.path.join(X, "dhc1_halo"); TAB = os.path.join(X, "tables.json")
G = 4.30091e-6 * 1.02271**2; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); U = (3.15576e16)**2 / 3.085678e19                # kpc^3 / Msun / Gyr^2; m/s^2 -> kpc/Gyr^2
XS = (.08, .13, .2, .3, .45, .7, 1.1); MS = (1e10, 3e10, 1e11, 3e11, 6e11); TS = (3.2, 5.3, 7.1); IN = dict(main=.78, kind=.70); TZ = getattr(np, "trapezoid", None) or np.trapz
ORB = json.load(open(os.path.join(ME, "dhc1_orbit.json"))); RATE = dict(main=float(np.mean([r["median"] for r in ORB[1:4]])), kind=float(np.mean([r["low"] for r in ORB[1:4]])))      # 600 to 850 km/s; it hardly depends on sigma
def units(foot, M): a = A0[foot] * U; return (G * M / a)**.5, (G * M)**.25 / a**.75, (G * M * a)**.25 / 1.02271, .5 * 75 * 2.0891e-10 * 200 * 1.02271 * M / (G * M / a)**1.5 * (G * M)**.25 / a**.75
def halo(x, rout, s, lam, T, n, N=800, dt=.002, seed=1, nu=5.6):
    o = subprocess.run([EXE] + [repr(float(v)) if i not in (6, 8) else str(int(v)) for i, v in enumerate((x, rout, s, lam, T, n, N, dt, seed, nu))], capture_output=True, text=True, check=True).stdout.splitlines()
    P = np.array([[float(v) for v in l.split()] for l in o if l[0] != "#"]); return P[:, 0], P[:, 1], P[:, 2], P[:, 3], float(o[0].split()[-1])
def ps(r, x, n): p = 1 - .6097 / n + .05463 / n**2; b = 2 * n - 1 / 3 + .009876 / n; return (r / x)**-p * np.exp(-b * (r / x)**(1 / n))
RG = np.logspace(-3, 2.3, 700)
def speed2(x, n, r, Mb, Mc):      # isotropic Jeans, light-weighted inside the cylinder of radius Re
    q = RG * x; m = np.interp(np.log(q), np.log(r), Mc, left=np.nan, right=Mc[-1]); lo = q < r[0]; m[lo] = Mc[0] * (q[lo] / r[0])**2; mb = np.interp(np.log(q), np.log(r), Mb, right=Mb[-1]); mb[lo] = Mb[0] * (q[lo] / r[0])**1.2
    nu = ps(q, x, n); f = nu * (m + mb) / q**2; s2 = np.array([TZ(f[i:], q[i:]) for i in range(len(q))]) / nu; w = np.where(q < x, 1., 1 - np.sqrt(np.maximum(1 - (x / q)**2, 0))); return TZ(nu * s2 * q**2 * w, q) / TZ(nu * q**2 * w, q)
def case(foot, M, x, kind, n, T, **k):
    rM, t0, V, nu = units(foot, M); rt = .25 * V / rM * (.5 if kind == "kind" else 1); s = .7 if kind == "kind" else .35; r, Mb, ML, Mc, br = halo(x, k.pop("rout", rt), k.pop("s", s), RATE[kind] * t0, T / t0, n, nu=nu, **k)
    at = lambda y: np.interp(np.log(x), np.log(r), y); return float(np.log10((at(Mb) + at(Mc)) / (at(Mb) + at(ML)))), float(np.log10(speed2(x, n, r, Mb, Mc) / speed2(x, n, r, Mb, ML))), br
def cell(a): foot, M, x, kind, n = a; z = [case(foot, M, x, kind, n, T) for T in (TS if kind == "main" else TS[:1])]; return "|".join((foot, f"{M:g}", f"{x:g}", kind, f"{n:g}")), [float(np.mean([q[0] for q in z])), float(np.mean([q[1] for q in z])), float(np.mean([q[2] for q in z]))]
def load(foot, kind, n=4., j=0):      # F as a function of log M_ordinary and log x, before the share that is really inside
    D = json.load(open(TAB)); t = np.array([[D["|".join((foot, f"{M:g}", f"{x:g}", kind, f"{n:g}"))][j] for x in XS] for M in MS]); I = RGI((np.log10(MS), np.log10(XS)), t, bounds_error=False, fill_value=None)
    return lambda lM, lx: I(np.c_[np.clip(lM, 10, np.log10(6e11)), np.clip(lx, np.log10(XS[0]), np.log10(XS[-1]))])
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); mode = sys.argv[1]
    if mode == "tables":
        J = [(f, M, x, k, n) for f in A0 for M in MS for x in XS for k, n in (("main", 4.), ("kind", 4.), ("main", 1.5), ("kind", 1.5))]; D = json.load(open(TAB)) if os.path.exists(TAB) else {}; J = [j for j in J if "|".join((j[0], f"{j[1]:g}", f"{j[2]:g}", j[3], f"{j[4]:g}")) not in D]
        with ThreadPoolExecutor(4) as p:
            for i, (k, v) in enumerate(p.map(cell, J)):
                D[k] = v
                if i % 20 == 0: json.dump(D, open(TAB, "w"))
        json.dump(D, open(TAB, "w")); print("cells", len(D))
    if mode == "check":
        bad = 0
        for x in (.2, .5, 1.):
            for lab, (s, lam) in (("nothing broken", (.35, 0.)), ("all broken at once, at round speed", (1., 1000.))): r, Mb, ML, Mc, br = halo(x, 4., s, lam, 60., 4.); at = lambda y: np.interp(np.log(x), np.log(r), y); d = np.log10((at(Mb) + at(Mc)) / (at(Mb) + at(ML))); bad += abs(d) > .005; say(f"{'PASS' if abs(d) <= .005 else 'FAIL'} known answer 1, x {x}: {lab}: log mass inside Re moves by {d:+.4f} (broken {br:.2f})")
        for f, M, x, k in (("canonical", 1e11, .3, "main"), ("canonical", 3e10, .2, "kind"), ("alt", 3e11, .7, "main"), ("alt", 1e11, .3, "kind")): a = case(f, M, x, k, 4., 3.2); b = case(f, M, x, k, 4., 3.2, N=1600, dt=.001); d = max(abs(a[0] - b[0]), abs(a[1] - b[1])); bad += d > .02; say(f"{'PASS' if d <= .02 else 'FAIL'} known answer 2, {f}, {M:g} Msun, x {x}, {k}: F {a[0]:.3f} and finer {b[0]:.3f}; for the squared speed {a[1]:.3f} and {b[1]:.3f}")
        say("known answers 1 and 2: " + ("PASS" if not bad else "FAIL")); open(os.path.join(ME, "dhc1_forecast_check.out"), "w").write("\n".join(out) + "\n"); raise SystemExit(int(bad > 0))
    if mode == "show":
        say(f"breaking rate per billion years: main {RATE['main']:.2f}, kind {RATE['kind']:.2f}; F below is for a member that is really inside; the share really inside is {IN['main']} (main), {IN['kind']} (kind)"); say("log10 of the mass inside Re after over before | of the squared random speed; columns x = Re/r_M " + " ".join(f"{x:g}" for x in XS))
        D = json.load(open(TAB))
        for f in A0:
            for k, n in (("main", 4.), ("kind", 4.), ("main", 1.5), ("kind", 1.5)):
                for M in MS: v = [D["|".join((f, f"{M:g}", f"{x:g}", k, f"{n:g}"))] for x in XS]; say(f"{f:9s} {k} n {n:g} M {M:7.0e}: " + " ".join(f"{q[0]:5.2f}" for q in v) + " | " + " ".join(f"{q[1]:5.2f}" for q in v) + f" | broken {v[3][2]:.2f}")
        say("DHC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(ME, "dhc1_forecast.out"), "w").write("\n".join(out) + "\n")
