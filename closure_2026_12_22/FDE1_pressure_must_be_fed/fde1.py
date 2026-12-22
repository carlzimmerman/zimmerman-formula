#!/usr/bin/env python3
"""FDE1: what the medium's heat pressure costs the dark energy, and whether feeding can fix it.
Criteria: FROZEN_CRITERIA.md (be015a39bb). Units k T = c = 1 for single pieces. MUTATE=1 runs the controls; exit 1 is wanted.
Run: python3 fde1.py   (about 10 s)"""
import json, os, sys
from pathlib import Path
import numpy as np

MUT = os.environ.get("MUTATE") == "1"
HERE = Path(__file__).resolve().parent
OK = []
def check(name, ok):
    OK.append(bool(ok)); print(("PASS  " if ok else "FAIL  ") + name)

OM_DE = 0.685                                   # the record's dark-energy share
KM = {"canonical": (0.456, 0.053), "alt": (0.377, 0.044)}      # LCK3 five-set means
WSET = {"BAO+CMB": (-1.055, .036), "+Pantheon+": (-.995, .023), "+Union3": (-.997, .027), "+DES Y5": (-.971, .021)}
CASES = {"bead on a line": 2.0, "s = 3": 3.0, "three directions": 14 / 3, "tied sideways": 5.0}

# ---------------------------------------------------------------- C: simulation of single pieces
print("== C. pieces in heat: energy + pressure per piece, in k T")
rng = np.random.default_rng(20261222)
N = 4_000_000
def momenta(d, m):
    """momenta drawn from exp(-E(p)/kT), E = sqrt(m^2 + p^2), by weighting a massless draw or a rejection"""
    if m == 0:
        return rng.gamma(d, 1.0, N)
    out = []                                    # rejection on E - m with a gamma envelope (kinetic energy)
    p = np.linspace(0, 40 * np.sqrt(m) + 40, 400001); f = p ** (d - 1) * np.exp(-(np.sqrt(m * m + p * p) - m))
    c = np.cumsum(f); c /= c[-1]
    return np.interp(rng.random(N), c, p)
floor = not MUT
for name, d, m, free, want in (("massless bead, one direction, bound", 1, 0.0, 0, 2.0),
                               ("massless, three directions, bound in one", 3, 0.0, 2, 14 / 3),
                               ("heavy (m c^2 = 20 k T), three directions, bound in one", 3, 20.0, 2, None)):
    p = momenta(d, m); E = np.sqrt(m * m + p * p)
    pv = p * p / E / d                          # p v per direction
    h = rng.exponential(1.0, N) if floor else np.zeros(N)          # f x height above the floor
    s = E.mean() + h.mean() + free * pv.mean() / 3
    if want is None:                            # exact quadrature
        q = np.linspace(1e-9, 300, 3_000_001); e = np.sqrt(m * m + q * q); w = q * q * np.exp(-(e - m))
        want = (w * e).sum() / w.sum() + 1 + free / 3
    print(f"   {name}: p v per direction {pv.mean():.4f}, push of the floor {h.mean():.4f}, s = {s:.4f} (expected {want:.4f})")
    check(f"p v = 1 per direction and s within 1 per cent: {name}", abs(pv.mean() - 1) < .01 and abs(s / want - 1) < .01)
    check(f"net pressure zero where bound (floor carries p v): {name}", abs(h.mean() - pv.mean()) < .01)

# ---------------------------------------------------------------- W: constant w
print("\n== W. how fast dark energy must fade (constant w), against DESI DR2 with the microwave background and supernovae")
def need(kappa, s, foot):
    return s * kappa ** 2 / (4 * np.pi) / (1.0 if foot == "canonical" else OM_DE)
res = {"W": {}, "W2": {}, "F": {}}
for foot in KM:
    for kn, k in (("1/2", .5), ("measured", KM[foot][0])):
        for cn, s in CASES.items():
            if MUT: s = 0.0
            x = need(k, s, foot)
            d = [(-1 + x - m) / e for m, e in WSET.values()]
            word = "EXCLUDED" if all(v > 3 for v in d) else "STRAINED" if sum(v > 2 for v in d) >= 2 else "ALLOWED"
            res["W"][f"{foot}|{kn}|{cn}"] = dict(x=x, w=-1 + x, d=d, word=word)
            print(f"   {foot:9s} kappa {kn:8s} {cn:16s} s {s:5.3f}: w >= {-1+x:.4f}   distances " + " ".join(f"{v:+.2f}" for v in d) + f"   {word}")
print("   ceiling on kappa from w at its 95 per cent upper end:")
for foot in KM:
    for cn, s in CASES.items():
        if s == 0 or MUT: continue
        c = [np.sqrt(4 * np.pi * max(1 + m + 1.645 * e, 0) * (1 if foot == "canonical" else OM_DE) / s) for m, e in WSET.values()]
        print(f"   {foot:9s} {cn:16s} " + " ".join(f"{n} {v:.3f};" for n, v in zip(WSET, c)))
        res["W"].setdefault("ceil", {})[f"{foot}|{cn}"] = c

# ---------------------------------------------------------------- W2: further fading allowed
print("\n== W2. lowest d^2 in the w0, wa plane when w(z) >= -1 + x at every z, and the price against x = 0")
ch = json.load(open(HERE / "../../campaign_fresh_gravity/CFG549_dark_energy_evolution_prediction/cfg549_results.json"))["chains"]
def lowest(mu, C, lim):
    """minimum of the quadratic form with w0 >= lim and w0 + wa >= lim (w is linear in 1 - a, so the two ends decide)"""
    Ci = np.linalg.inv(C); f = lambda q: float((q - mu) @ Ci @ (q - mu))
    if mu[0] >= lim and mu.sum() >= lim: return 0.0, mu
    best = (f(np.array([lim, 0.0])), np.array([lim, 0.0]))
    for a in (np.array([0.0, 1.0]), np.array([1.0, -1.0])):       # along w0 = lim; along w0 + wa = lim
        q0 = np.array([lim, 0.0]); t = float(a @ Ci @ (mu - q0) / (a @ Ci @ a))
        if t > 0:
            q = q0 + t * a
            if f(q) < best[0]: best = (f(q), q)
    return best
base = {k: lowest(np.array(v["w0wa_mean"]), np.array(v["w0wa_cov"]), -1.0) for k, v in ch.items()}
print("   x = 0: " + "; ".join(f"{k} {b[0]:.2f} at w0 {b[1][0]:.3f}, wa {b[1][1]:.3f}" for k, b in base.items()))
for foot in KM:
    for kn, k in (("1/2", .5), ("measured", KM[foot][0])):
        for cn, s in CASES.items():
            x = need(k, 0.0 if MUT else s, foot)
            pr = [lowest(np.array(v["w0wa_mean"]), np.array(v["w0wa_cov"]), -1 + x)[0] - base[q][0] for q, v in ch.items()]
            word = "PRICE HIGH" if sum(v > 4 for v in pr) >= 2 else "PRICE LOW"
            res["W2"][f"{foot}|{kn}|{cn}"] = dict(price=pr, word=word)
            print(f"   {foot:9s} kappa {kn:8s} {cn:16s} x {x:.4f}: price " + " ".join(f"{q} {v:+.2f};" for q, v in zip(ch, pr)) + f" {word}")
# grid check of the minimiser
rngq = np.linspace(-1, 1.5, 1001); W0, WA = np.meshgrid(rngq, np.linspace(-3.5, 1.5, 2001), indexing="ij")
for q, v in ch.items():
    mu, Ci = np.array(v["w0wa_mean"]), np.linalg.inv(np.array(v["w0wa_cov"]))
    D = Ci[0, 0] * (W0 - mu[0]) ** 2 + 2 * Ci[0, 1] * (W0 - mu[0]) * (WA - mu[1]) + Ci[1, 1] * (WA - mu[1]) ** 2
    g = D[(W0 >= -1 - 1e-12) & (W0 + WA >= -1 - 1e-12)].min()
    check(f"minimiser agrees with a grid, {q}: {base[q][0]:.3f} against {g:.3f}", -0.02 < g - base[q][0] < 0.1)

# ---------------------------------------------------------------- F: feeding at the law's own rate a0/c
print("\n== F. dark energy feeds the medium at the rate a0/c; space thins it (units H0 = c = 1, 8 pi G rho_crit / 3 = 1)")
SIGN = -1.0 if MUT else 1.0
def run(e, s, om_de=OM_DE, n=40000):
    """u = ln a from -7.6. y = a0/(c H0); medium energy e P with P = (2/3) y^2 in units of rho_crit; v = vacuum part."""
    om_r = 9.1e-5; om_m = 1 - om_de - om_r
    def go(v0, keep=False):
        us = np.linspace(-7.6, 0, n + 1); h = us[1] - us[0]; y, v = 0.0, v0; Y = [y]
        def f(u, y, v):
            med = e * (2 / 3) * y * y
            H = np.sqrt(om_m * np.exp(-3 * u) + om_r * np.exp(-4 * u) + v + med)
            return -1.5 * (s / e) * y + SIGN * 0.75 * v / (e * H), -y * v / H
        for u in us[:-1]:
            a = f(u, y, v); b = f(u + h / 2, y + h / 2 * a[0], v + h / 2 * a[1])
            c = f(u + h / 2, y + h / 2 * b[0], v + h / 2 * b[1]); d = f(u + h, y + h * c[0], v + h * c[1])
            y += h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0]); v += h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
            if keep: Y.append(y)
        return (us, np.array(Y), v) if keep else v + e * (2 / 3) * y * y
    lo, hi = om_de * .9, om_de * 1.6
    for _ in range(22):
        mid = (lo + hi) / 2
        if go(mid) < om_de: lo = mid
        else: hi = mid
    us, Y, v = go((lo + hi) / 2, True)
    k_can = Y[-1] * np.sqrt(8 * np.pi / 3 / om_de)
    y1 = np.interp(-np.log(2), us, Y); E1 = np.sqrt(om_m * 8 + om_r * 16 + om_de)
    eta = np.log(y1 / Y[-1]) / np.log(E1) if y1 * Y[-1] > 0 else np.nan
    return dict(k_can=k_can, k_alt=k_can * np.sqrt(om_de), ratio1=y1 / Y[-1], eta=eta, x=s * (2 / 3) * Y[-1] ** 2 / om_de, a0=Y[-1])
print("   closed form with a constant vacuum and no radiation: kappa today = sqrt(2 pi/3) tanh(tau/2)/s for a bound medium, "
      f"tanh(tau/2) = {np.tanh(np.arcsinh(np.sqrt(OM_DE/(1-OM_DE)))/2):.4f}")
nst = 3000
for cn, (e, s) in {"bead on a line": (2, 2), "s = 3": (3, 3), "three directions": (4, 14 / 3), "tied sideways": (5, 5)}.items():
    r = run(e, s, n=nst); res["F"][cn] = {}
    if MUT:
        check(f"{cn}: a0 is positive (a0 = {r['a0']:+.4f} c H0)", r["a0"] > 0); continue
    words = []
    for foot, k in (("canonical", r["k_can"]), ("alt", r["k_alt"])):
        d = (k - KM[foot][0]) / KM[foot][1]
        w = "FAIL" if abs(d) > 2 or r["eta"] < -.95 else "NOT DECIDED" if r["eta"] < 0 else "PASS"
        words.append(f"{foot} kappa {k:.4f} ({d:+.2f} errors) {w}"); res["F"][cn][foot] = dict(kappa=k, d=d, word=w)
    res["F"][cn].update(ratio1=r["ratio1"], eta=r["eta"], w=-1 + r["x"])
    print(f"   {cn:16s} s {s:5.3f}: " + "; ".join(words) + f"; a0(z=1)/a0 today {r['ratio1']:.3f}, eta {r['eta']:+.2f}; w today {-1+r['x']:.4f}")
if not MUT:
    r1, r2 = run(2, 2, n=nst), run(2, 2, n=2 * nst)
    check(f"step size: kappa {r1['k_can']:.5f} against {r2['k_can']:.5f}", abs(r1["k_can"] / r2["k_can"] - 1) < 1e-3)
    cf = np.sqrt(2 * np.pi / 3) * np.tanh(np.arcsinh(np.sqrt(OM_DE / (1 - OM_DE))) / 2) / 2
    print(f"   closed form, bead: {cf:.4f} (the full solution lets the vacuum fade)")
    check("closed form within 5 per cent of the full solution", abs(cf / r1["k_can"] - 1) < .05)
    json.dump(res, open(HERE / "fde1.json", "w"), indent=1)
if MUT:
    check("with no price (s = 0) something is still strained", any(v["word"] != "ALLOWED" for k, v in res["W"].items()))
print(f"\n{sum(OK)} of {len(OK)} checks pass"); sys.exit(0 if all(OK) else 1)
