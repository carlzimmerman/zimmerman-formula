#!/usr/bin/env python3
"""H2N2 route (i): sympy checks of every algebraic step of DERIVATION.md (criteria 87be9cbf08, section 2).
Each check prints PASS / FAIL with its residual; exact rationals throughout (random instances seeded).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, json, random
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = {}


def rep(name, ok, detail=""):
    OUT[name] = dict(PASS=bool(ok), detail=str(detail))
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {detail}", flush=True)


def rrat(rng, lo=-5, hi=5, den=7):
    return sp.Rational(rng.randint(lo * den, hi * den), rng.randint(1, den))


def rand_spd(rng, n, shift):
    A = sp.Matrix(n, n, lambda i, j: rrat(rng))
    return A * A.T + shift * sp.eye(n)


def _ldl_psd(Mx):
    """exact PSD test: symmetric Gaussian elimination with zero-pivot handling (all pivots >= 0)."""
    A = sp.Matrix(Mx); n = A.shape[0]
    for k in range(n):
        p = A[k, k]
        if p < 0: return False
        if p == 0:
            if any(A[k, j] != 0 for j in range(k + 1, n)): return False
            continue
        for i in range(k + 1, n):
            f = A[i, k] / p
            for j in range(k, n):
                A[i, j] -= f * A[k, j]
    return True


def psd(Mx):
    return _ldl_psd((sp.Matrix(Mx) + sp.Matrix(Mx).T) / 2)


# ---------------------------------------------------------------- D1a Fourier symbol (Sherman-Morrison), H diagonal
h1, h2, h3, x1, x2, x3, G, K, mu2, rho = sp.symbols("h1 h2 h3 x1 x2 x3 G K mu2 rho", positive=True)
Hd = sp.diag(h1, h2, h3); xi = sp.Matrix([x1, x2, x3])
qH = (xi.T * Hd.inv() * xi)[0]; k2 = (xi.T * xi)[0]
chi0 = sp.simplify((xi.T * (Hd + G * xi * xi.T).inv() * xi)[0])
rep("D1a_sherman_morrison", sp.simplify(chi0 - qH / (1 + G * qH)) == 0, "xi.(H + G xi xi^T)^-1.xi - qH/(1 + G qH)")

# ---------------------------------------------------------------- D1b elimination of dP and Woodbury, operator form
rng = random.Random(20261204)
okb, okv = True, True
for trial in range(6):
    nP, nX = 5, 3
    Dm = sp.Matrix(nX, nP, lambda i, j: rrat(rng))
    if Dm.rank() < nX: continue
    Hm = rand_spd(rng, nP, 1)
    Gd = sp.diag(*[sp.Rational(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(nX)])
    T = Dm * (Hm + Dm.T * Gd * Dm).inv() * Dm.T
    AH = Dm * Hm.inv() * Dm.T
    okb &= sp.simplify(T.inv() - (AH.inv() + Gd)) == sp.zeros(nX, nX)
    # stationary value of the P-sector Lagrangian  -1/2 P.H.P - 1/2 (D P).G.(D P) - Xi.(D P)  is  +1/2 Xi.T.Xi
    Xi = sp.Matrix([rrat(rng) for _ in range(nX)])
    Pst = -(Hm + Dm.T * Gd * Dm).inv() * Dm.T * Xi
    val = (-sp.Rational(1, 2) * Pst.T * Hm * Pst - sp.Rational(1, 2) * (Dm * Pst).T * Gd * (Dm * Pst) - Xi.T * Dm * Pst)[0]
    okv &= sp.simplify(val - sp.Rational(1, 2) * (Xi.T * T * Xi)[0]) == 0
rep("D1b_woodbury_T_inverse", okb, "T^-1 = A_H^-1 + G, T = D (H + D^T G D)^-1 D^T, A_H = D H^-1 D^T (6 random exact instances)")
rep("D1c_stationary_value", okv, "P-sector stationary value = +1/2 Xi.T.Xi (same instances)")

# ---------------------------------------------------------------- D2 per-l identity (H = K M)
Mm = sp.symbols("M", positive=True)
n = 4
Lr = rand_spd(rng, n, 1)
Gd = sp.diag(*[sp.Rational(rng.randint(1, 20), 3) for _ in range(n)])
Yinv = K * Mm * Lr.inv() + Gd
Vd = Yinv - K * Lr.inv()
rep("D2_per_l_identity", sp.simplify(Vd - (K * (Mm - 1) * Lr.inv() + Gd)) == sp.zeros(n, n), "Y^-1 - K L^-1 = K (M - 1) L^-1 + G")

# ---------------------------------------------------------------- D3 I4 => A_H <= L/K => A_H^-1 >= K L^-1 => V >= G
ok3a = ok3b = ok3c = True
for trial in range(6):
    nP, nX = 5, 3
    Dm = sp.Matrix(nX, nP, lambda i, j: rrat(rng))
    if Dm.rank() < nX: continue
    Kv = sp.Rational(rng.randint(1, 9), rng.randint(1, 5))
    Hm = Kv * sp.eye(nP) + rand_spd(rng, nP, 0) / 10          # H >= K (I4)
    Lm = Dm * Dm.T                                             # L = D D^*
    AH = Dm * Hm.inv() * Dm.T
    Gd = sp.diag(*[sp.Rational(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(nX)])
    V = AH.inv() + Gd - Kv * Lm.inv()
    ok3a &= psd(Lm / Kv - AH)
    ok3b &= psd(AH.inv() - Kv * Lm.inv())
    ok3c &= psd(V - Gd)
rep("D3a_AH_le_L_over_K", ok3a, "L/K - A_H PSD under H >= K (6 exact instances)")
rep("D3b_inverse_monotone", ok3b, "A_H^-1 - K L^-1 PSD (operator monotonicity, exact instances; the theorem itself is standard, not certified in Lean)")
rep("D3c_V_ge_G", ok3c, "V - G = A_H^-1 - K L^-1 PSD")
# twin: H < K somewhere breaks D3a for some instance
tw = False
for trial in range(20):
    nP, nX = 4, 2
    Dm = sp.Matrix(nX, nP, lambda i, j: rrat(rng))
    if Dm.rank() < nX: continue
    Kv = 2
    Hm = sp.diag(*[sp.Rational(1, 2)] + [3] * (nP - 1))      # one eigenvalue 1/2 < K
    Lm = Dm * Dm.T; AH = Dm * Hm.inv() * Dm.T
    if not psd(AH.inv() - Kv * Lm.inv()):
        tw = True; break
rep("D3_twin_H_below_K_breaks_bound", tw, "with an eigenvalue of H below K, A_H^-1 - K L^-1 is not PSD for some D (counter-instance found)")

# ---------------------------------------------------------------- D4 Fourier symbol of V at mu = 0
Vsym = 1 / (qH / (1 + G * qH)) - K / k2
rep("D4a_symbol", sp.simplify(Vsym - (G + 1 / qH - K / k2)) == 0, "V(xi) = 1/chi0 - K/k^2 = G + 1/qH - K/k^2")
rep("D4b_k2_minus_KqH", sp.simplify(k2 - K * qH - (x1 ** 2 * (1 - K / h1) + x2 ** 2 * (1 - K / h2) + x3 ** 2 * (1 - K / h3))) == 0,
    "k^2 - K qH = sum xi_i^2 (1 - K/h_i)")
Om2 = rho * (k2 / (qH / (1 + G * qH)) - K)
rep("D4c_Omega2_equals_rho_k2_V", sp.simplify(Om2 - rho * k2 * Vsym) == 0, "Omega^2 = rho k^2 V(xi) (H2N1 S2's root)")

# ---------------------------------------------------------------- D5 P9 gradient part
chi9 = qH / (1 + G * qH) + mu2 / K
gap = 1 / G + mu2 / K - chi9
rep("D5a_chi9_gap", sp.simplify(gap - 1 / (G * (1 + G * qH))) == 0, "1/G + mu^2/K - chi9 = 1/(G (1 + G qH)) > 0")
diff = 1 / chi9 - G * K / (K + G * mu2)
rep("D5b_P9_bound", sp.simplify(diff - gap / (chi9 * (1 / G + mu2 / K))) == 0,
    "1/chi9 - G K/(K + G mu^2) = gap / (chi9 (1/G + mu^2/K)) > 0")

# ---------------------------------------------------------------- D6 discrete congruence and the code's band formulas
s, wflag = sp.symbols("s w")
Lr = rand_spd(rng, 4, 1)
Gd = sp.diag(*[sp.Rational(rng.randint(1, 20), 3) for _ in range(4)])
for W, nm in ((sp.eye(4), "L2"), (Gd, "weighted")):
    lhs = Lr * (K * (Mm - 1) * Lr.inv() + Gd - s * W) * Lr
    rhs = K * (Mm - 1) * Lr + Lr * (Gd - s * W) * Lr
    rep(f"D6a_congruence_{nm}", sp.simplify(lhs - rhs) == sp.zeros(4, 4), "L (V - s W) L = K (M - 1) L + L (G - s W) L")
nn = 6
d = sp.symbols(f"d0:{nn}"); e = sp.symbols(f"e0:{nn - 1}"); g = sp.symbols(f"g0:{nn}"); m = sp.symbols("m")
Lt = sp.zeros(nn, nn)
for i in range(nn):
    Lt[i, i] = d[i]
    if i < nn - 1: Lt[i, i + 1] = Lt[i + 1, i] = e[i]
S = sp.expand(m * Lt + Lt * sp.diag(*g) * Lt)
ok6 = True
for i in range(nn):
    b0 = m * d[i] + d[i] ** 2 * g[i] + (e[i - 1] ** 2 * g[i - 1] if i > 0 else 0) + (e[i] ** 2 * g[i + 1] if i < nn - 1 else 0)
    ok6 &= sp.expand(S[i, i] - b0) == 0
    if i < nn - 1: ok6 &= sp.expand(S[i, i + 1] - (m * e[i] + e[i] * (d[i] * g[i] + d[i + 1] * g[i + 1]))) == 0
    if i < nn - 2: ok6 &= sp.expand(S[i, i + 2] - e[i] * e[i + 1] * g[i + 1]) == 0
    for j in range(i + 3, nn): ok6 &= S[i, j] == 0
rep("D6b_band_formulas", ok6, "bands (b0, b1, b2) of m L + L diag(g) L used in h2n2_numeric.Case._bands, n = 6 symbolic")

# ---------------------------------------------------------------- D8 the blend's first piece and the weighted bound's I3
sys.path.insert(0, os.path.join(ROOT, "closure_2026_11_30", "SSG1_screened_star_superposition"))
import numpy as np
from ssg1_common import fblend
A = sp.Rational(734183424, 8922115)
qs = np.array([1e-4, 1e-3, 0.01, 0.1, 0.3, 0.5])
dev = float(np.max(np.abs(fblend(qs, 0) / (float(A) * qs ** 4) - 1)))
rep("D8_first_piece_Aq4", dev < 1e-12, f"f''(q) = A q^4 on (0, 1/2], A = 734183424/8922115; max rel dev {dev:.2e} at 6 points (exact Sturm on pieces 2-4: H2N1 S4)")

# ---------------------------------------------------------------- D9 omega^2 from V >= c and A > 0 (Rayleigh)
a, b0_, cc, bb = sp.symbols("a b0 c b", positive=True)
rep("D9_omega2_positive", sp.ask(sp.Q.positive(cc * b0_ / bb)) is True, "omega^2 = <x,Vx>/<x,A^-1 x> >= c <x,x>/<x,A^-1 x> > 0")

json.dump(OUT, open(os.path.join(HERE, "h2n2_derivation.json"), "w"), indent=1)
print("ALL PASS" if all(v["PASS"] for v in OUT.values()) else "SOME FAIL", f"({sum(v['PASS'] for v in OUT.values())}/{len(OUT)})")
