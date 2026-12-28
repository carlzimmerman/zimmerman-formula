"""SPS6 B2: stars against their stirred halo, small orbit runs (FROZEN_CRITERIA.md section 2, B2).
Each satellite ALONE first, then in its host. Units kpc, km/s, time kpc/(km/s).
python3 -B sps6_b2.py            -> sps6_b2.out, sps6_b2.json
python3 -B sps6_b2.py --priceoff -> sps6_priceoff_b2.out, sps6_priceoff_b2.json  (stirred feels calm: halo centre and stars both feel the law)
Information only; adopts nothing."""
import sys, json, math
import numpy as np
from sps6_lib import FOOT, MB, KPC, GYR, G as GSI, MSUN, deq, h as h_si, sample, props, galactocentric

OFF = "--priceoff" in sys.argv
TAG = "sps6_priceoff_b2" if OFF else "sps6_b2"
GK = 4.30091e-6                      # kpc (km/s)^2 / Msun
TU = KPC / 1e3 / GYR                 # one time unit in Gyr (0.978)
A_UNIT = 1e6 / KPC                   # (km/s)^2/kpc in m/s^2
NST = 2000
MBN = MB["mw"]["nominal"]
L = []
def say(s=""):
    print(s, flush=True); L.append(s)

def hk(y, a0k):                      # extra pull in (km/s)^2/kpc
    return 0.5 * (np.sqrt(y * y + 4 * a0k * y) - y)

class Halo:
    def __init__(self, p, rcut):
        self.rc = 0.5 * p["r12"] / 1e3; r12 = p["r12"] / 1e3
        Mh = max(p["M12"] - p["Ms"] / 2, 0.1 * p["M12"])
        m = lambda r: (r / self.rc - np.arctan(r / self.rc))
        self.k = Mh / m(r12)                       # M(r) = k m(r)
        self.rcut = rcut; self.Mcut = self.k * m(rcut)
        self.Ms = p["Ms"]; self.a = r12 / 1.305    # Plummer scale of the stars (3D half-mass 1.305 a)
    def M(self, r):
        mh = np.where(r < self.rcut, self.k * (r / self.rc - np.arctan(r / self.rc)), self.Mcut)
        return mh + self.Ms * r ** 3 / (r * r + self.a ** 2) ** 1.5
    def acc(self, x):
        r = np.sqrt(np.sum(x * x, axis=1)) + 1e-12
        return -(GK * self.M(r) / r ** 3)[:, None] * x

def stars(halo, rng):
    a = halo.a
    u = rng.random(NST); r = a / np.sqrt(u ** (-2 / 3) - 1)
    r = np.minimum(r, 20 * a)
    ct = rng.uniform(-1, 1, NST); ph = rng.uniform(0, 2 * np.pi, NST); st = np.sqrt(1 - ct ** 2)
    x = np.vstack([r * st * np.cos(ph), r * st * np.sin(ph), r * ct]).T
    rg = np.logspace(np.log10(a * 1e-3), np.log10(a * 200), 3000)
    nu = (1 + rg ** 2 / a ** 2) ** -2.5
    integrand = nu * GK * halo.M(rg) / rg ** 2
    I = np.concatenate([np.cumsum((0.5 * (integrand[1:] + integrand[:-1]) * np.diff(rg))[::-1])[::-1], [0.0]])
    s2 = I / nu
    s = np.sqrt(np.interp(r, rg, s2))
    v = rng.normal(0, 1, (NST, 3)) * s[:, None]
    return x, v

def host_acc(p, a0k, f, Mb):
    r = np.sqrt(np.sum(p * p, axis=-1)) + 1e-12
    y = GK * Mb / r ** 2
    g = y + f * hk(y, a0k)
    return -(g / r)[..., None] * p

def run(p, x0, v0, X0, V0, a0k, f_star, c_cm, T, dt, halo, alone):
    """leapfrog in the halo's frame; halo centre in the host with y_b + c_cm h; stars with y_b + f_star h"""
    X = X0.copy(); V = V0.copy()
    x = x0.copy(); v = v0.copy()
    n = int(round(T / dt))
    def acc_all(x, X):
        a = halo.acc(x)
        if not alone:
            A = host_acc(X[None, :], a0k, c_cm, MBN)[0]
            a = a + host_acc(X[None, :] + x, a0k, f_star, MBN) - A[None, :]
            return a, A
        return a, np.zeros(3)
    a, A = acc_all(x, X)
    for _ in range(n):
        v += 0.5 * dt * a; V += 0.5 * dt * A
        x += dt * v; X += dt * V
        a, A = acc_all(x, X)
        v += 0.5 * dt * a; V += 0.5 * dt * A
    return x, v, X

def back(X, V, a0k, c_cm, T, dt):
    """halo centre back T with y_b + c_cm h (time reversed leapfrog)"""
    X = X.copy(); V = -V.copy()
    A = host_acc(X[None, :], a0k, c_cm, MBN)[0]
    for _ in range(int(round(T / dt))):
        V += 0.5 * dt * A; X += dt * V; A = host_acc(X[None, :], a0k, c_cm, MBN)[0]; V += 0.5 * dt * A
    return X, -V

def measure(x, v, r12):
    c = np.median(x, axis=0)
    d = np.sqrt(np.sum((x - c) ** 2, axis=1))
    rh = np.median(d)
    inside = np.sqrt(np.sum(x * x, axis=1)) < 3 * r12
    sig = np.std(v[np.sqrt(np.sum((x - c) ** 2, axis=1)) < r12], axis=0).mean() if np.any(d < r12) else 0.0
    return dict(rh=float(rh), off=float(np.sqrt(np.sum(c * c)) / r12), within3=float(np.mean(inside)), sig=float(sig))

# ---- known answer: energy of the halo centre's orbit kept ----
Xk = np.array([100.0, 0, 0]); Vk = np.array([0, 50.0, 30.0]); dtk = 0.25e-3 / TU
E = lambda X, V: 0.5 * V @ V - GK * MBN / np.sqrt(X @ X)
E0 = E(Xk, Vk); Xa, Va = Xk.copy(), Vk.copy()
A = host_acc(Xa[None, :], 0.0, 0.0, MBN)[0]
for _ in range(int(round(1 / TU / dtk))):
    Va += 0.5 * dtk * A; Xa += dtk * Va; A = host_acc(Xa[None, :], 0.0, 0.0, MBN)[0]; Va += 0.5 * dtk * A
say("SPS6 B2 %s. known: energy of a Kepler orbit (100 kpc) over 1 Gyr kept to %.1e (needs 1e-6): %s" % ("MUTATION price off" if OFF else "main", abs(E(Xa, Va) / E0 - 1), "PASS" if abs(E(Xa, Va) / E0 - 1) < 1e-6 else "FAIL"))

res = json.load(open("sps6_b1.json"))["A1"]
raw = {x["key"]: x for x in sample("mw")}
P = {x["key"]: props(x, "mw") for x in sample("mw")}

def fa3(r, a0, eps):
    y = GSI * MBN * MSUN / (r * KPC) ** 2
    x = (y + h_si(y, a0)) / a0; gam = 1 + 1 / eps
    return 1 - 1 / (3 - 2 * gam / ((1 + x) ** 2 + gam - 1))

out = {}
cases = []
for foot, a0 in FOOT.items():
    for k in res["%s|a1|mw" % foot]:
        cases.append((foot, a0, "a1", None, k))
    for e in (0.1, 1.0):
        for k in res["%s|a3 eps=%g|mw" % (foot, e)]:
            cases.append((foot, a0, "a3", e, k))
rng0 = 7
alone_cache = {}
for foot, a0, ver, eps, k in cases:
    p = P[k]
    if not p["sig"]:
        say("  %s %s %s %s: no measured spread, not run" % (foot, ver, eps, k)); continue
    a0k = a0 / A_UNIT
    rcut = deq(p["Ms"], p["r"], MBN, a0, ver, eps) / 1e3
    halo = Halo(p, rcut)
    r12 = p["r12"] / 1e3
    tdyn = r12 / p["sig"]
    dt = min(0.25e-3 / TU, tdyn / 100)
    x = raw[k]
    X0, V0 = galactocentric(np.array([float(x["ra"])]), np.array([float(x["dec"])]), np.array([float(x["distance"])]),
                            np.array([float(x["vlos_systemic"])]), np.array([float(x["pmra"])]), np.array([float(x["pmdec"])]))
    X0, V0 = X0[0], V0[0]
    rng = np.random.default_rng(rng0)
    xs, vs = stars(halo, rng)
    if ver == "a1":
        fl = [("f=2/3", 2 / 3, 1.0), ("f=1 row", 1.0, 1.0), ("f=2/3 0.5 Gyr row", 2 / 3, 0.5)]
    else:
        fv = fa3(p["r"], a0, eps)
        fl = [("f=%.3f (eps %g)" % (fv, eps), fv, 1.0), ("f=2/3 row", 2 / 3, 1.0)]
    if OFF:
        fl = [("price off", 1.0, 1.0)]
    for T in sorted(set(t for _, _, t in fl)):
        key = (k, rcut, T)
        if key not in alone_cache:
            xa, va, _ = run(p, xs, vs, X0, V0, a0k, 0, 0, T / TU, dt, halo, True)
            alone_cache[key] = measure(xa, va, r12)
            m0 = measure(xs, vs, r12)
            ma = alone_cache[key]
            okA = abs(ma["rh"] / m0["rh"] - 1) < 0.25 and abs(ma["sig"] / m0["sig"] - 1) < 0.25
            say("  %-9s %-3s %-13s ALONE %.1f Gyr (cut at d_eq %.0f pc): half radius %.3f -> %.3f kpc, spread %.2f -> %.2f km/s, offset %.3f r1/2: %s" % (
                foot, ver, k, T, rcut * 1e3, m0["rh"], ma["rh"], m0["sig"], ma["sig"], ma["off"], "settled" if okA else "NOT SETTLED"))
            alone_cache[key]["ok"] = okA
    for lab, f, T in fl:
        c_cm = 1.0 if OFF else p["s_star"] * f
        Xs, Vs = back(X0, V0, a0k, c_cm, T / TU, dt)
        xh, vh, Xe = run(p, xs, vs, Xs, Vs, a0k, f, c_cm, T / TU, dt, halo, False)
        m = measure(xh, vh, r12); ma = alone_cache[(k, rcut, T)]
        broken = (m["rh"] > 2 * ma["rh"]) or (m["within3"] < 0.5)
        say("  %-9s %-12s %-13s %-22s %.1f Gyr: half radius %.3f (alone %.3f), stars within 3 r1/2 of halo %.2f, offset %.3f r1/2 (alone %.3f), start %.0f kpc -> %.0f kpc: %s" % (
            foot, ver if eps is None else "a3 eps=%g" % eps, k, lab, T, m["rh"], ma["rh"], m["within3"], m["off"], ma["off"], np.linalg.norm(Xs), np.linalg.norm(Xe), "BROKEN" if broken else "holds"))
        out["%s|%s|%s|%s" % (foot, ver if eps is None else "a3 eps=%g" % eps, k, lab)] = dict(m=m, alone=ma, broken=bool(broken))

say(); say("B2 counts (main f, 1 Gyr):")
for foot in FOOT:
    for vk in ("a1", "a3 eps=0.1", "a3 eps=1"):
        rows = {kk: v for kk, v in out.items() if kk.startswith(foot + "|" + vk + "|") and ("row" not in kk)}
        nb = sum(v["broken"] for v in rows.values()); n = len(rows)
        w = "-" if n == 0 else ("EXCLUDED" if nb >= 3 and nb >= n / 2 else ("STRAINED" if nb >= 2 else "says nothing (offsets only)"))
        if OFF: w = "(mutation)"
        say("  %-9s %-11s runs %d broken %d -> %s" % (foot, vk, n, nb, w))
        for kk, v in rows.items():
            pass
json.dump(out, open(TAG + ".json", "w"), indent=1)
open(TAG + ".out", "w").write("\n".join(L) + "\n")
