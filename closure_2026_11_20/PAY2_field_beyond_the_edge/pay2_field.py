#!/usr/bin/env python3
"""PAY2 stage A: is the Gauss field the minimum of the support energy at fixed charge?
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Run: python3 -I pay2_field.py ; mutation arms: PAY2_MUTATE=M1 or M2 (separate outputs)."""
import hashlib, json, os, sys, time
import numpy as np
H = os.path.dirname(os.path.abspath(__file__))
ARM = os.environ.get("PAY2_MUTATE", "").strip() or None
STEM = "pay2_field" + (f"_MUTATE_{ARM}" if ARM else "")
LINE = "kappa = 1/2 FITTED; not theory closed. Adopts nothing."
OUT = []
def say(s): OUT.append(s); print(s)
t0 = time.time()
crit = hashlib.sha256(open(os.path.join(H, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
assert crit in open(os.path.join(H, "SEAL.md")).read(), "seal mismatch"
SIGN = -1.0 if ARM == "M1" else 1.0

def f(w):                       # [-w - ln(1-w)], the support energy density times 4 pi (M1: sign reversed)
    return SIGN * (-w - np.log1p(-w))
def df(w1, w0):                 # f(w1) - f(w0) without cancellation
    d = w1 - w0
    return SIGN * (-d - np.log1p(-d / (1.0 - w0)))
def Mh(x, Xs, xt):
    return np.where(x <= xt, 2 * x * x / (1 + np.sqrt(1 + 4 * x * x)), Xs)
def gl(a, b, n):
    u, wt = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * u + 0.5 * (b + a), 0.5 * (b - a) * wt

def E_sph(Xs):
    """1-D: Int_0^inf f(w) x^2 dx, w = M/x^2; pieces + tail x = xt/u."""
    xt = np.sqrt(Xs * (1 + Xs)); tot = 0.0
    edges = [0.0] + [xt * 10.0 ** (-k) for k in range(8, 0, -1)] + [xt]
    for a, b in zip(edges[:-1], edges[1:]):
        x, wt = gl(a, b, 200); s = np.sqrt(1 + 4 * x * x)
        w = 2 / (1 + s); tot += np.sum(wt * (-w - np.log(4 * x * x / (1 + s) ** 2)) * x * x) * SIGN
    for a, b in [(0.0, 0.01), (0.01, 0.1), (0.1, 0.5), (0.5, 1.0)]:        # u = xt/x
        u, wt = gl(a, b, 200); x = xt / u; w = Xs / (x * x)
        tot += np.sum(wt * f(w) * x * x * xt / (u * u))
    return tot

def E_2d_eps0(Xs, nth=48):
    """KA2: the same with an explicit angular quadrature, (1/2) Int Int f x^2 sin t dx dt."""
    th, wth = gl(0.0, np.pi, nth)
    return 0.5 * np.sum(wth * np.sin(th)) * E_sph(Xs)

def bump(x, x1, x2):
    y = np.where((x > x1) & (x < x2), (x - x1) ** 3 * (x2 - x) ** 3, 0.0)
    dy = np.where((x > x1) & (x < x2), 3 * (x - x1) ** 2 * (x2 - x) ** 3 - 3 * (x - x1) ** 3 * (x2 - x) ** 2, 0.0)
    n = ((x2 - x1) / 2) ** 6
    return y / n, dy / n

def PT(shape, x, th, x1, x2):
    B, dB = bump(x, x1, x2); s, c = np.sin(th), np.cos(th)
    if shape == "D":
        Pr = 2 * B * c / x ** 2 if ARM != "M2" else 2 * B * c * s / x ** 2
        Pt = -dB * s / x
    else:
        Pr = B * (2 * c * c - s * s) / x ** 2 if ARM != "M2" else B * (2 * c * c - s * s) * s / x ** 2
        Pt = -dB * s * c / x
    return Pr, Pt

def grid(x1, x2, nx=240, nth=96):
    x, wx = gl(x1, x2, nx); th, wth = gl(0.0, np.pi, nth)
    X, TH = np.meshgrid(x, th, indexing="ij"); W = np.outer(wx, wth)
    return X, TH, W

def case(Xs, shape, win, amp, sgn):
    xt = np.sqrt(Xs * (1 + Xs)); x1, x2 = win[0] * xt, win[1] * xt
    X, TH, W = grid(x1, x2)
    PG = Mh(X, Xs, xt) / X ** 2
    Pr1, Pt1 = PT(shape, X, TH, x1, x2)
    ratio = np.max(np.sqrt(Pr1 ** 2 + Pt1 ** 2) / PG)
    eps = sgn * amp / ratio
    def dE(e):
        Pr, Pt = PG + e * Pr1, e * Pt1
        wn = np.sqrt(Pr ** 2 + Pt ** 2)
        assert np.all(wn < 1), "left the domain"
        return 0.5 * np.sum(W * df(wn, PG) * X ** 2 * np.sin(TH))
    val = dE(eps)
    # Q2 stationarity at the 0.01 amplitude
    e1 = 0.01 / ratio
    lin = (dE(e1) - dE(-e1)) / 2; quad = (dE(e1) + dE(-e1)) / 2
    # KA3 scaling
    sc = dE(2 * e1) / dE(e1) if dE(e1) != 0 else float("nan")
    # KA4 the P.grad Phi term: Int P_T,r g dV, g = (1 + M)/x^2
    g = (1 + Mh(X, Xs, xt)) / X ** 2
    pgp = abs(eps * 0.5 * np.sum(W * Pr1 * g * X ** 2 * np.sin(TH))) * 4 * np.pi / (4 * np.pi)
    return {"Xs": Xs, "shape": shape, "window": list(win), "amp": amp, "sign": sgn, "eps": eps, "dE": val,
            "lin": lin, "quad": quad, "lin_over_quad": abs(lin) / abs(quad) if quad else float("inf"),
            "scale_2_over_1": sc, "PgradPhi": pgp}

def ka1(Xs, shape, win):
    xt = np.sqrt(Xs * (1 + Xs)); x1, x2 = win[0] * xt, win[1] * xt
    x = np.linspace(x1, x2, 801); th = np.linspace(0.05, np.pi - 0.05, 801)
    X, TH = np.meshgrid(x, th, indexing="ij"); Pr, Pt = PT(shape, X, TH, x1, x2)
    hx, ht = x[1] - x[0], th[1] - th[0]
    d = np.gradient(X ** 2 * Pr, hx, axis=0) / X ** 2 + np.gradient(np.sin(TH) * Pt, ht, axis=1) / (X * np.sin(TH))
    scale = np.max(np.sqrt(Pr ** 2 + Pt ** 2)) / (x2 - x1)
    return float(np.max(np.abs(d[2:-2, 2:-2])) / scale)

say(f"PAY2 stage A{' MUTATE ' + ARM if ARM else ''}. {LINE}")
RES = {"lane": "PAY2", "script": "pay2_field.py", "mutate": ARM, "criteria_sha256": crit, "note": LINE}
WINS = [(0.5, 1.0), (0.8, 1.5), (1.0, 3.0)]; AMPS = [0.01, 0.03, 0.1, 0.3]
k1 = max(ka1(Xs, s, w) for Xs in (5.41, 59.5) for s in "DQ" for w in WINS)
KA = {"KA1": bool(k1 < 1e-3)}
say(f"KA1 divergence of the perturbation, max over cases, relative to |P_T| / window width: {k1:.2e} (tol 1e-3) -> {'PASS' if KA['KA1'] else 'FAIL'}")
ref = {5.41: 4.939972987424801, 59.5: 58.6422561964823}
k2 = max(abs(SIGN * E_2d_eps0(Xs) - ref[Xs]) / ref[Xs] for Xs in ref)
KA["KA2"] = bool(k2 < 1e-6)
say(f"KA2 eps = 0 against PAY1's E_W (5.41: {SIGN*E_2d_eps0(5.41):.10f}, 59.5: {SIGN*E_2d_eps0(59.5):.10f}): max rel {k2:.2e} (tol 1e-6) -> {'PASS' if KA['KA2'] else 'FAIL'}")
rows = [case(Xs, s, w, a, sg) for Xs in (5.41, 59.5) for s in "DQ" for w in WINS for a in AMPS for sg in (1, -1)]
k3 = max(abs(r["scale_2_over_1"] / 4 - 1) for r in rows)
KA["KA3"] = bool(k3 < 0.05)
say(f"KA3 dE(0.02)/dE(0.01) against 4, max |ratio/4 - 1| {k3:.2e} (tol 0.05) -> {'PASS' if KA['KA3'] else 'FAIL'}")
k4 = max(r["PgradPhi"] for r in rows); KA["KA4"] = bool(k4 < 1e-8)
say(f"KA4 Int P_T . grad Phi, max {k4:.2e} eps0 (tol 1e-8) -> {'PASS' if KA['KA4'] else 'FAIL'}")
say("Q1 dE = E_W[P_G + P_T] - E_W[P_G] (eps0); Q2 |linear| / quadratic at the 0.01 amplitude")
for Xs in (5.41, 59.5):
    for s in "DQ":
        for w in WINS:
            rr = [r for r in rows if r["Xs"] == Xs and r["shape"] == s and tuple(r["window"]) == w]
            say(f"  X_s {Xs:5} {s} window {w[0]}-{w[1]} x_t: " + "  ".join(f"{r['amp']:.2f}{'+' if r['sign']>0 else '-'} {r['dE']:.3e}" for r in rr)
                + f"   |lin|/quad {max(r['lin_over_quad'] for r in rr):.1e}")
neg = [r for r in rows if r["dE"] <= 0]
q2 = max(r["lin_over_quad"] for r in rows)
say(f"cases {len(rows)}; dE <= 0 in {len(neg)}; smallest dE {min(r['dE'] for r in rows):.3e}; max |lin|/quad {q2:.2e}")
xq = lambda x: (np.sqrt(1 + 4 * x * x) - 1) / 2
Q3 = {"5.41_to_60": xq(60.0) - 5.41, "59.5_to_100": xq(100.0) - 59.5}
say(f"Q3 (R2): the law's continued halo adds {Q3['5.41_to_60']:.4f} M_b between the edge and 60 r_M at X_s 5.41, and {Q3['59.5_to_100']:.4f} M_b between 60 and 100 r_M at X_s 59.5")
ok_ka = all(KA.values())
if not ok_ka: word = "NO VERDICT"
elif neg: word = "NOT FORCED"
elif q2 < 1e-3: word = "GAUSS FORCED"
else: word = "NO VERDICT"
say(f"word (section 3, before the mutation-arm condition): {word}")
RES.update({"KA": KA, "KA_values": {"KA1": k1, "KA2": k2, "KA3": k3, "KA4": k4}, "rows": rows, "n_negative": len(neg),
            "max_lin_over_quad": q2, "Q3": Q3, "word": word, "seconds": round(time.time() - t0, 1)})
say(f"wall time {time.time()-t0:.1f} s"); say(LINE)
json.dump(json.loads(json.dumps(RES, default=float)), open(os.path.join(H, STEM + ".json"), "w"), indent=1)
open(os.path.join(H, STEM + ".out"), "w").write("\n".join(OUT) + "\n")
