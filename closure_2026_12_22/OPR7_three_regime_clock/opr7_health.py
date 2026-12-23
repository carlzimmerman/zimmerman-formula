"""OPR7 G1 (health), G2 (early universe), G4 (forest). Lines FROZEN_CRITERIA.md section 4. Closed forms of the term, second derivatives also by differences of the action."""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "CLF3_soft_where_held", "blind"))
import numpy as np, mpmath as mp
from core import Key, Jp, Jpp
L = []; bad = 0; RES = {}
def ck(ok, s):
    global bad; bad += not ok; L.append(("PASS " if ok else "FAIL ") + s); print(L[-1], flush=True)
def P(s): L.append(s); print(s, flush=True)
C = 2.99792458e8; MPC = 3.0856776e22; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); I0 = 4.037e-8                 # Mpc^-2, KD1 RESULT.md "The fixed setting"
h = 0.674; H0 = h / 2997.92458; Oc = I0 / (3 * H0 ** 2); Ob = 0.0224 / h ** 2; Or = 4.18e-5 / h ** 2; OL = 1 - Oc - Ob - Or        # H0 per Mpc
THS, MUL, ZS, W, MUE = (0.5, 0.8, 0.95), (1, 2, 3, 4, 5, 6.3, 8, 10), (1.0, 1.5, 2.0), (0.05, 0.1), 8.9e6
def mu(z, mL, zs, w): return mL * math.exp(0.5 * math.log(MUE / mL) * (1 - math.tanh((math.log((1 + zs) / (1 + z))) / w)))
Hz = lambda z: H0 * math.sqrt(Or * (1 + z) ** 4 + (Oc + Ob) * (1 + z) ** 3 + OL)
q0 = lambda z, m: I0 * (1 + z) ** 3 / (2 * m * m)                                             # |Xi|/c^2 of the falling background
Sbg = lambda z, m, f: m * q0(z, m) * C ** 2 / MPC / A0[f]
# --- (a)
for th in THS + (1.3,):
    k = Key(th); lo, hi, es = [9, 9], [-9, -9], 9; n = 0
    for S in np.geomspace(1e-6, 1e16, 89):
        w = k.u1(S) if S < 1e7 else S * S / 2 / th + 1 + math.log(S * S / 2 / th); v = w * w / (1 + w) if w < 1e6 else w - 1 + 1 / w
        for u in np.concatenate([np.geomspace(1e-8, 1e3, 111), [w * f for f in (0.3, 0.9, 0.999, 1.001) if w < 1e5], [v * f for f in (0.99, 1.01) if w < 1e5]]):
            if u < v: s_u, su, ess = th / (1 + u), th / (1 + u) ** 2, 1.0
            elif u < w: s_u, su, ess = th * (Jp(w) - Jp(u)) / u, -th * Jpp(u), (w - u) / (w - v) + S * ((w - v) - (w - u) * (1 - Jpp(w))) / (w - v) ** 2 * S / (th * (w - v) * Jpp(w))
            else: s_u = su = ess = 0.0
            q = u / (1 + u); A = (u * (2 + u) / (1 + u) ** 2 + su, q + s_u); B = (1 / (1 + u) ** 2 - su, 1 / (1 + u) - s_u); n += 1; es = min(es, ess)
            for i in (0, 1): lo[i] = min(lo[i], A[i]); hi[i] = max(hi[i], -B[i])
    ok = min(lo) > 0 and max(hi) < 0 and es >= 0; P(f"     theta {th}: {n} points; least H_uu {lo[0]:.1e}, H_u/u {lo[1]:.1e}; least 1-H_uu {-hi[0]:.1e}, 1-H_u/u {-hi[1]:.1e}; least eta_SS {es:.2g}")
    ck(ok == (th < 1), f"(a) theta {th}: {'healthy at every point' if ok else 'NOT healthy, as it must be above 1'}"); RES[f"a{th}"] = ok
# --- (b): coefficients of the quadratic action by differences of the action itself, then AKD1's A_z
mp.mp.dps = 60
def coeff(P_, Sb, muphys):
    """k^2 and k^0 coefficients of (F_QQ Q^2 + 2 F_Y k^2) K: P_uu(0) and mu^2 P_SS(0) of P(u, S) = u^2/2 - J + eta"""
    d = mp.mpf(10) ** -12; Pu = (P_(d, Sb) - P_(0, Sb)) / d ** 2 * 2; e = Sb * mp.mpf(10) ** -12; Ps = (P_(0, Sb + e) - 2 * P_(0, Sb) + P_(0, Sb - e)) / e ** 2; return Pu, muphys ** 2 * Ps
J = lambda u: u * u / 2 - u + mp.log(1 + u)
def Pclf(th): return lambda u, S: u * u / 2 - J(u) + S * S / 2 - th * (u - mp.log(1 + u))     # first branch: u < X(S), true here since u -> 0 at S > 0
def Pakd(g): return lambda u, S: u * u / 2 - J(u) + S * S / 2 / (1 + (u / g) ** 2) ** 2        # AKD1's key, p = 2, its floor left out
Z = [1e9, 1e8, 1e6, 1e4, 3400, 1100, 100, 30, 12, 10, 5, 3.5, 2.8, 2.4, 2.2, 2.1, 2.0, 1.9, 1.8, 1.6, 1.5, 1.4, 1.2, 1.0, 0.9, 0.7, 0.5, 0.25, 0.0]
for f, a0 in A0.items():
    worst = mp.inf; at = None
    for th in THS:
        for mL in (1, 4, 10):
            for zs in ZS:
                for w in W:
                    for z in Z:
                        m = mu(z, mL, zs, w); Sb = mp.mpf(Sbg(z, m, f)); a, b = coeff(Pclf(th), Sb, mp.mpf(m))
                        for kk in np.geomspace(Hz(z), 1e6, 9):
                            r = (b + a * kk ** 2) / (mp.mpf(m) ** 2 + kk ** 2)
                            if r < worst: worst, at = r, (th, mL, zs, w, z, kk, float(a), float(b / m ** 2))
    gc = {"canonical": 5.524e-15, "alt": 5.309e-15}[f]; m0 = 3e4; row = []
    for z in (3400, 1100, 10, 2, 0): Sb = mp.mpf(Sbg(z, m0, f)); a, b = coeff(Pakd(mp.mpf(gc / a0)), Sb, mp.mpf(m0)); row.append((z, float(1 - a), float(b + a * mp.mpf(Hz(z)) ** 2) > 0 and float(b + a * mp.mpf(1e6) ** 2) > 0))
    P(f"     {f}: least inertia over (mu^2 + k^2) {float(worst):.3f} at theta, mu_L, z_s, w, z, k = {[float(f'{float(v):.3g}') for v in at[:6]]} (k^2 coefficient {at[6]:.3f}, k^0 {at[7]:.3f}); background depth S from {Sbg(0,1,f):.1e} (z 0, mu_L 1) to {Sbg(1e9,MUE,f):.1e} (z 1e9)")
    P(f"     {f}: AKD1's key, R at z 3400, 1100, 10, 2, 0: " + ", ".join(f"{r:.3g}{'' if g else ' GHOST'}" for _, r, g in row) + "  (AKD1 RESULT.md: 3.90e14 / 4.22e14, 4.48e11 / 4.85e11, 0.446 / 0.483, 1.8e-4 / 2.0e-4, 2.5e-7 / 2.7e-7)")
    ck(worst > 0, f"(b) {f}: A_z is positive from redshift 1e9 to 0, through the switch"); ref = dict(canonical=3.90e14, alt=4.22e14)[f]; ck(abs(row[0][1] / ref - 1) < 0.02 and not row[0][2], f"(b) {f}: the same program returns AKD1's ghost at redshift 3400"); RES[f"b_{f}"] = bool(worst > 0)
# --- (c) terms made by mu'(tau), at the worst redshift of the switch
r1 = r2 = 0
for mL in MUL:
    for zs in ZS:
        for w in W:
            for x in np.linspace(-6, 6, 241):
                z = (1 + zs) * math.exp(-x * w) - 1
                if z < 0: continue
                m = mu(z, mL, zs, w); A = 0.5 * math.log(MUE / mL) / w; d1 = -A / math.cosh(x) ** 2; d2 = 2 * A / w * math.tanh(x) / math.cosh(x) ** 2; H = Hz(z); q = q0(z, m); dlnH = -0.5 * (3 * (Oc + Ob) * (1 + z) ** 3 + 4 * Or * (1 + z) ** 4) * H0 ** 2 / H ** 2
                r1 = max(r1, abs(d1) * q / 3); r2 = max(r2, H ** 2 * abs(d2 + d1 * dlnH + 2 * d1 * d1) * q / 2 / H ** 2)      # charge lost per e-fold against dilution; (mu mu')' Xi^2/(4 pi G c^4) against rho k^2 at k = H/c, rho = mu^2 |Xi|/(4 pi G)
P(f"     (c) largest: charge lost to the switch against dilution {r1:.1e}; mass term of the clock against its gradient at the horizon {r2:.1e} (falls as 1/k^2 inside)"); ck(max(r1, r2) < 0.01, "(c) the terms made by the switch are below 1 per cent"); RES["c"] = bool(max(r1, r2) < 0.01)
# --- G2, G4
g2, g4 = {}, {}; zB = 0.1e6 / (2.7255 * 8.617333e-5) * (3.91 / 10.75) ** (1 / 3) - 1
for mL in MUL:
    for zs in ZS:
        for w in W:
            key = f"{mL:g}|{zs}|{w}"; mb, m34 = mu(4e8, mL, zs, w), mu(3400, mL, zs, w); g2[key] = {"canonical": mb >= 8.890e6 and m34 >= 198.25, "alt": mb >= 8.889e6 and m34 >= 198.24}
            kc = [mu(z, mL, zs, w) / (1 + z) for z in np.linspace(2.2, 1100, 4000)]; g4[key] = "PASS" if min(kc) >= 200 else ("FAIL" if kc[0] <= 30 else "NE"); 
            if w == 0.1 and mL in (4, 10): P(f"     mu_L {mL:g} z_s {zs} w {w}: mu at z 4e8 {mb:.3e}, 3400 {m34:.3e}, 2.2 {mu(2.2,mL,zs,w):.3g}, 1 {mu(1,mL,zs,w):.3g}, 0.5 {mu(.5,mL,zs,w):.4g}, 0 {mu(0,mL,zs,w):.4g}; smallest comoving k_c at z >= 2.2 {min(kc):.3g} -> G4 {g4[key]}")
P(f"G2 passes: {sum(all(v.values()) for v in g2.values())} of {len(g2)} histories. G4 passes: {sum(v=='PASS' for v in g4.values())}, NE {sum(v=='NE' for v in g4.values())}, FAIL {sum(v=='FAIL' for v in g4.values())} of {len(g4)}")
g4n = {f"{mL:g}": "FAIL" for mL in MUL}; P("No switch (mu = mu_L always): G2 fails for every mu_L (at most 10 against 8.89e6); comoving k_c at z 2.2 at most 3.1: G4 FAIL")
RES.update(G2=g2, G4=g4); json.dump(RES, open(os.path.join(HERE, "opr7_health.json"), "w"), indent=1, default=lambda o: bool(o)); P("ALL PASS" if not bad else f"{bad} FAIL"); open(os.path.join(HERE, "opr7_health.out"), "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
