"""OPR7B gate G1 (and G2's stiff share). python3 -B b7_health.py. The term is written from its definition with 60 digits and differentiated by the machine; the closed derivatives used everywhere else are tested against it.
eta(u,S) = theta int_u^u1 J''(s) ... : with theta A(u1) = S^2/2, A(a) = a - ln(1+a) - (a/(1+a))^2/2; law for u >= u1; between v = a^2/(1+a) and u1: theta [v (a-u) - (J(a) - J(u))]; below v: eta = S^2/2 - theta (u - ln(1+u))."""
import json, math; import mpmath as mp; from b7_core import *; mp.mp.dps = 60; O = []; P = lambda s: (O.append(s), print(s, flush=True)); ok_all = True
JJ = lambda u: u * u / 2 - u + mp.log(1 + u)
def a_of(S, th):
    c = mp.mpf(S) ** 2 / (2 * th); a = mp.cbrt(1.5 * c) if c < 0.05 else c + 1
    for _ in range(200):
        f = a - mp.log(1 + a) - (a / (1 + a)) ** 2 / 2 - c; d = a / (1 + a) - a / (1 + a) ** 3; s = f / (d * a); s = max(min(s, mp.mpf("0.7")), mp.mpf(-1)); a *= mp.exp(-s)
        if abs(s) < mp.mpf(10) ** -52: break
    return a
def eta(u, S, th):
    a = a_of(S, th); v = a * a / (1 + a)
    if u >= a: return mp.mpf(0)
    return th * (v * (a - u) - JJ(a) + JJ(u)) if u >= v else mp.mpf(S) ** 2 / 2 - th * (u - mp.log(1 + u))
def closed(u, S, th):
    """e_u, e_uu, eta_S, eta_SS; e = u^2/2 - J + eta; written with 1 - e_uu and 1 - e_u/u apart so nothing is lost"""
    a = a_of(S, th); v = a * a / (1 + a); q = 1 / (1 + u); J1 = u * u * q; J2 = 1 - q * q
    if u >= a: return u - J1, 1 - J2, mp.mpf(0), mp.mpf(0)
    if u < v: return (1 - th) * u * q, (1 - th) * q * q, mp.mpf(S), mp.mpf(1)
    W = (a - u) * (1 + a) / a; da = S * (1 + a) ** 3 / (th * a * a * (2 + a)); return u - J1 - th * (v - J1), q * q + th * J2, S * W, W + S * da * (1 - u / a + (1 + a) * u / (a * a))
rg = np.random.default_rng(7); worst = 0; nb = [0, 0, 0]
for _ in range(90):
    th = mp.mpf(str(rg.choice([0.5, 0.8, 0.95]))); S = mp.mpf(10) ** float(rg.uniform(-4, 6)); a = a_of(S, th); v = a * a / (1 + a); w = int(rg.integers(3)); nb[w] += 1; u = [v * float(rg.uniform(0.01, 0.98)), v + (a - v) * float(rg.uniform(0.03, 0.97)), a * float(rg.uniform(1.02, 5))][w]
    e = lambda x, y: x * x / 2 - JJ(x) + eta(x, y, th); hu, hs = min(u, abs(u - v), abs(a - u)) * mp.mpf(10) ** -9, S * mp.mpf(10) ** -11 * min(mp.mpf(1), abs(a - u) / a, abs(u - v) / a)
    n = ((e(u + hu, S) - e(u - hu, S)) / 2 / hu, (e(u + hu, S) - 2 * e(u, S) + e(u - hu, S)) / hu ** 2, (e(u, S + hs) - e(u, S - hs)) / 2 / hs, (e(u, S + hs) - 2 * e(u, S) + e(u, S - hs)) / hs ** 2)
    worst = max(worst, max(float(abs(p - q) / (abs(p) + mp.mpf(10) ** -12)) for p, q in zip(closed(u, S, th), n)))
P(f"closed derivatives against differences of the definition at 90 random points ({nb[0]} held, {nb[1]} between, {nb[2]} on the law): largest relative miss {worst:.1e}"); ok_all &= worst < 1e-5
t = max(abs(L.u1of(float(s), 0.8) / float(a_of(mp.mpf(float(s)), mp.mpf("0.8"))) - 1) for s in np.geomspace(1e-5, 1e4, 60)); P(f"table of the switch used in the gates against 60 digits: largest relative miss {t:.1e}")
def scan(th, Smax=1e16):
    th = mp.mpf(str(th)); m = dict(Huu=[9, -9], Huou=[9, -9], ess=[9e99, 0], euu=[9, -9])
    for S in np.geomspace(1e-6, Smax, 60):
        S = mp.mpf(float(S)); a = a_of(S, th); v = a * a / (1 + a)
        for u in list(np.geomspace(1e-8, 1e3, 45)) + [x for x in (v * 0.999999, v * 1.000001, (v + a) / 2, a * 0.999999, a * 1.000001) if 1e-8 <= x <= 1e3]:
            u = mp.mpf(u); eu, euu, es, ess = closed(u, S, th); 
            for k, x in (("Huu", 1 - euu), ("Huou", 1 - eu / u), ("ess", ess)): m[k][0] = min(m[k][0], float(x)); m[k][1] = max(m[k][1], float(x))
    good = m["Huu"][0] > 0 and m["Huu"][1] < 1 and m["Huou"][0] > 0 and m["Huou"][1] < 1 and m["ess"][0] >= 0; return good, m
G1a = {}
for th in (0.5, 0.8, 0.95, 1.3):
    g, m = scan(th, 1e18); G1a[f"{th}"] = g; P(f"(a) theta {th}: H_uu {m['Huu'][0]:.1e} to {m['Huu'][1]:.6f}, H_u/u {m['Huou'][0]:.1e} to {m['Huou'][1]:.6f}, eta_SS from {m['ess'][0]:.1e} (S 1e-6 to 1e18) -> {'PASS' if g else 'FAIL'}{' (sabotage, must fail)' if th > 1 else ''}")
ok_all &= not G1a["1.3"]
# (b) inertia for this action on the expanding background: quadratic form of a ripple in Xi, (a^3/(4 pi G)) [e_uu k^2 + mu^2 eta_SS] with S at the background's offset; over (dot a)^2 it is AKD1's A_z up to a positive factor
cL = 299792.458; H0 = 67.4; Om, Or = 0.315, 9.2e-5; Hz = lambda z: H0 * math.sqrt(Om * (1 + z) ** 3 + Or * (1 + z) ** 4 + 1 - Om - Or); Hs = H0 / (MPC / 1e3); rc = 0.264 * 3 * Hs ** 2 / (8 * math.pi * G)
def mu_of(z, mL, zs, w, mE=8.9e6): return mL * math.exp(0.5 * math.log(mE / mL) * (1 - math.tanh((-math.log(1 + z) + math.log(1 + zs)) / w)))
ZZ = np.r_[np.geomspace(1e-3, 6, 400), np.geomspace(6, 1e9, 60)]
def inertia(th, a0, mL, zs, w):
    """smallest [e_uu k^2 + mu^2 eta_SS]/(k^2 + mu^2) and [e_u/u ...] over z, k and any pull u of the ripple; plus largest size of the new terms"""
    lo = 9; new = 0
    for z in ZZ[:: 3 if th != 0.8 else 1]:
        mu = mu_of(z, mL, zs, w); S = 4 * math.pi * G * rc * (1 + z) ** 3 / (mu / MPC) / a0; a = L.u1of(min(S, 1e4), th) if S < 1e4 else 1 + S * S / (2 * th)
        v = a * a / (1 + a); kk = np.geomspace(Hz(z) / cL, 1e6, 60)
        for u in (0.0, 0.5 * v, 0.999 * v, v * 1.001, 0.5 * (a + v), 0.999 * a):
            if u > 1e3: u = 1e3
            q = 1 / (1 + u)
            if u < v: el, et, ss = (1 - th) * q * q, (1 - th) * q, 1.0
            else: W = (a - u) * (1 + a) / a; da = S * (1 + a) ** 3 / (th * a * a * (2 + a)); J1 = u * u * q; el, et, ss = q * q + th * (1 - q * q), (u - J1 - th * (v - J1)) / u, W + S * da * (1 - u / a + (1 + a) * u / (a * a))
            lo = min(lo, float(((min(el, et) * kk ** 2 + mu ** 2 * ss) / (kk ** 2 + mu ** 2)).min()))
        dl = 0.5 * math.log(8.9e6 / mL) / w * (1 - math.tanh((-math.log(1 + z) + math.log(1 + zs)) / w) ** 2)
        for rho, R in ((rc * (1 + z) ** 3, None), (200 * rc * (1 + z) ** 3, 0.05), (200 * rc * (1 + z) ** 3, 0.3), (200 * rc * (1 + z) ** 3, 1.5)):
            m = mu / MPC; Xi = 4 * math.pi * G * rho * (1 / m ** 2 if R is None else min(1 / m ** 2, (R * MPC) ** 2 / 2)); new = max(new, dl / 3 * m * m * Xi ** 2 / (4 * math.pi * G * rho * 8.98755e16), dl * Xi / 8.98755e16)
    return lo, new
def key(z, a0, gc=5.9e-5, mu0=3e4):
    """AKD1's kind of key: half S^2/(1 + (u/g_c)^2), the stiffness let go by the pull; same quadratic form at u -> 0"""
    S = 4 * math.pi * G * rc * (1 + z) ** 3 / (mu0 / MPC) / a0; e = 1 - (S / gc) ** 2; k = 1e3; return e, (e * k * k + mu0 ** 2) / (k * k + mu0 ** 2)
RES = {}
for f, a0 in A0.items():
    e, i = key(3400, a0); P(f"AKD1's kind of key, {f}, redshift 3400: stiffness coefficient {e:.2e}, inertia at 1 per kpc {i:.2e} of the healthy one -> {'ghost (caught)' if i < 0 else 'NOT CAUGHT'}"); ok_all &= i < 0
    for th in (0.5, 0.8, 0.95, 1.3):
        w1 = [inertia(th, a0, mL, zs, w) for mL in (1, 2, 3, 4, 5, 6.3, 8, 10) for zs in (1.0, 1.5, 2.0) for w in (0.05, 0.1)] if th == 0.8 else [inertia(th, a0, mL, zs, w) for mL in (1, 4, 10) for zs in (1.0, 2.0) for w in (0.05, 0.1)]; lo, nw = min(x[0] for x in w1), max(x[1] for x in w1); g = lo > 0 and nw < 0.01 and G1a[f"{th}"]; RES[f"{f}|{th}"] = dict(inertia=lo, new=nw, PASS=bool(g)); P(f"(b) {f} theta {th}: smallest inertia over that of free stiffness, redshift 1e9 to 0, k from the horizon to 1/pc: {lo:.1e}; (c) largest term made by the switch over the term it adds to {nw:.1e} -> {'PASS' if g else 'FAIL'}{' (sabotage, must fail)' if th > 1 else ''}")
    ok_all &= not RES[f"{f}|1.3"]["PASS"]
# G2: stiff energy over radiation at T 0.1 MeV; the cold part's w = 2 pi G rho/(mu^2 c^2), energy going as a^-6 above it
T = 1e5 / 8.617333e-5; y_ = np.linspace(0, 40, 4001); e_ = np.sqrt(y_ ** 2 + 5.10999 ** 2); fd = 1 / (np.exp(e_) + 1); dy = y_[1]
s_e = 2 / math.pi ** 2 * dy * (y_ ** 2 * fd * (e_ + y_ ** 2 / (3 * e_))).sum(); s_g = 4 * math.pi ** 2 / 45; z01 = T / 2.7255 * (1 + s_e / s_g) ** (1 / 3.) - 1  # electrons and positrons still present at 0.1 MeV, by entropy
r_c = rc * (1 + z01) ** 3
for mE in (8.9e6, 10.0):
    x = 2 * math.pi * G * r_c / ((mE / MPC) ** 2 * 8.98755e16) * r_c / (3 * Hs ** 2 / (8 * math.pi * G) * Or * (1 + z01) ** 4); w34 = 2 * math.pi * G * rc * 3401 ** 3 / ((mE / MPC) ** 2 * 8.98755e16); P(f"G2 mu {mE:g} per Mpc: stiff share of radiation at 0.1 MeV (redshift {z01:.2e}) {x:.3f} (line 0.067), w at redshift 3400 {w34:.1e} (line 0.01)"); RES[f"G2|{mE:g}"] = [x, w34]
P("CHECKS " + ("PASS" if ok_all else "FAIL")); json.dump(RES, open(HERE + "/b7_health.json", "w"), indent=0); open(HERE + "/b7_health.out", "w").write("\n".join(O) + "\n")
