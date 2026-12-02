#!/usr/bin/env python3
"""XR item 4 -- GR-limit tails of one-field AQUAL mu(g/a0) g = g_N in the planets' field.

Spherical symmetry: the AQUAL field is exactly g = nu(y) g_N, y = g_N/a0, so
    (g - g_N)/g_N = nu(y) - 1 = 1/(exp(sqrt y) - 1),
    log10 of it   = -sqrt(y)/ln 10 - log10(1 - exp(-sqrt y)).
These numbers underflow double precision, so they are computed in 50-digit mpmath, and
cross-checked by solving x mu(x) = y directly in mpmath via the closed form x(mu) (item 2)
with mu = 1 - delta, delta found as the root of the log-form equation.
Inputs: GM_sun = 6.67430e-11 * 1.98892e30, AU = 1.495978707e11 m (IAU 2012),
a0 from item 1 (recomputed here).
Claims: log10 = -3457 (1 AU, canonical), -2269 (Mars 1.5237 AU, canonical), -361 (Saturn 9.5826 AU,
canonical), -3145 (1 AU, alt), -328 (Saturn, alt).
"""
import json
import mpmath as mp

mp.mp.dps = 50
G = mp.mpf("6.67430e-11")
MSUN = mp.mpf("1.98892e30")
GM = G * MSUN
AU = mp.mpf("1.495978707e11")
C = mp.mpf(299792458)
PC = mp.mpf("3.0856775814913673e16")
H0 = mp.mpf("67.4") * 1000 / (mp.mpf("1e6") * PC)
RHO_C = 3 * H0**2 / (8 * mp.pi * G)
A0 = {"canonical": C * mp.sqrt(G * mp.mpf("0.6847") * RHO_C) / 2, "alt": C * mp.sqrt(G * RHO_C) / 2}
PLANETS = {"1AU": mp.mpf(1), "Mars": mp.mpf("1.5237"), "Saturn": mp.mpf("9.5826")}
CLAIMS = {("canonical", "1AU"): -3457, ("canonical", "Mars"): -2269, ("canonical", "Saturn"): -361,
          ("alt", "1AU"): -3145, ("alt", "Saturn"): -328}


def log10_anomaly_formula(y):
    s = mp.sqrt(y)
    return -s / mp.log(10) - mp.log10(1 - mp.exp(-s))


def log10_anomaly_direct(y):
    """Brute force at enough digits to see the anomaly directly (about sqrt(y)/ln10 + 60 digits):
    (i) find the MOND field x by Newton on F(x) = x mu(x) - y, where mu(x) itself is obtained by
        Newton on the closed form x = ln(1-mu)^2/mu written as h(l) = l^2 - x (1 - e^l), l = ln(1-mu);
    (ii) anomaly = x/y - 1 computed as a plain difference, then log10.
    Returns (log10 anomaly, |x mu(x) - y|)."""
    y = mp.mpf(y)
    digits = int(mp.sqrt(y) / mp.log(10)) + 80
    with mp.workdps(digits):
        y = +y

        def mu_of(x):
            l = -mp.sqrt(x)
            for _ in range(200):
                h = l * l - x * (1 - mp.exp(l))
                hp = 2 * l + x * mp.exp(l)
                dl = h / hp
                l -= dl
                if abs(dl) < mp.mpf(10) ** (-digits + 10):
                    break
            return 1 - mp.exp(l)

        x = y  # Newtonian start
        for _ in range(200):
            m = mu_of(x)
            Fx = x * m - y
            # dF/dx ~ mu (1 + L) ~ 1 here; use a secant-free approximate derivative mu
            dx = Fx / m
            x -= dx
            if abs(dx) < abs(x) * mp.mpf(10) ** (-digits + 10):
                break
        res = abs(x * mu_of(x) - y)
        anom = x / y - 1
        return mp.log10(anom), res / y


def main():
    out, checks = {}, {}
    for foot, a0 in A0.items():
        for name, r_au in PLANETS.items():
            r = r_au * AU
            gN = GM / r**2
            y = gN / a0
            l1 = log10_anomaly_formula(y)
            l2, res = log10_anomaly_direct(y)
            key = f"{foot}_{name}"
            out[key] = {"gN": float(gN), "y": float(y), "log10_anomaly": float(l1),
                        "log10_direct": float(l2), "aqual_residual": float(abs(res))}
            print(f"{foot:9s} {name:6s} r={mp.nstr(r_au,6):>7s} AU  g_N={mp.nstr(gN,8)}  y={mp.nstr(y,8)}"
                  f"  log10[(g-gN)/gN] = {mp.nstr(l1,10)}  (direct {mp.nstr(l2,10)})")
            checks[f"D_{key}_two_routes"] = abs(l1 - l2) < mp.mpf("1e-20")
            if (foot, name) in CLAIMS:
                cl = CLAIMS[(foot, name)]
                ok = int(mp.nint(l1)) == cl or abs(l1 - cl) < 1
                checks[f"C_{key}_claim_{cl}"] = ok
                out[key]["claim"] = cl
    for k, v in checks.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    out["checks"] = {k: bool(v) for k, v in checks.items()}
    out["GM"] = float(GM)
    with open(__file__.replace(".py", ".json"), "w") as f:
        json.dump(out, f, indent=1)
    print("ALL PASS" if all(checks.values()) else "SOME FAIL")


if __name__ == "__main__":
    main()
