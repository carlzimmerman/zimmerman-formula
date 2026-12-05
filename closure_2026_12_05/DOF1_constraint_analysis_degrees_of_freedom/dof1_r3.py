"""DOF1 route R3: the nonlinear second-class block of form B in unitary gauge, frozen-coefficient symbol.
The (N, P_i) block of second variations of L_NP = sqrt(h)[P^i d_i N + mu^2 (1-N)^2/(2KN) - N W(K|P|) - gamma N F(D.P)]
(form U at n.P = 0; form S identical there) at a frozen background (N0, P0 = p0 Phat/K, Pi0 -> F'0, F''0, flat h), plane
wave exp(i k.x).  Its determinant decides whether the multipliers of pi_N, pi_P are fixed (no tertiary constraint) and so
whether the 8 constraints pi_N, pi_P, C_N, C_P are second class.  Independent of the v3 review's script.
Criteria cc33dcff9c.  Information only; adopts nothing.  Usage: python3 dof1_r3.py [--mutate] (--mutate drops P.dN)."""
import json, sys
import sympy as sp
import numpy as np

MUT = "--mutate" in sys.argv
clock = 0 if MUT else 1
K, N0, mu, gam, a0 = sp.symbols("K N0 mu_K gamma_L a0", positive=True)
p, Fp1, Fp2 = sp.symbols("p Fp Fpp", nonnegative=True)        # p = K|P0| in [0, a0); F'(Pi0) >= 0, F''(Pi0) >= 0
k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
kv = sp.Matrix([k1, k2, k3])
Ph = sp.Matrix([1, 0, 0])                                      # Phat along x (rotation covers every angle via k)
Wp = p / (K * (1 - p / a0)); Wpp = 1 / (K * (1 - p / a0) ** 2)

# second variations (symbol): variables (dN, dP1, dP2, dP3), complex amplitudes
dN = sp.Symbol("dN"); dPv = sp.Matrix(sp.symbols("dP1:4"))
cdN = sp.Symbol("cdN"); cdP = sp.Matrix(sp.symbols("cdP1:4"))   # complex conjugates (independent symbols)
I = sp.I
# P^i d_i N: dP . (i k dN)  -> Hermitian part
# - gamma N F(D.P): -gamma [ dN F' (i k.dP) ] - gamma N0 F'' |k.dP|^2 / 2 * 2
# - N W(K|P|): -dN K W' Phat.dP - N0 [K^2 W'' (Phat.dP)^2 + K W'/|P| (dP_perp)^2]/2 * 2 ; |P| = p/K
# mu term: mu^2 (1-N)^2/(2KN): second derivative mu^2/(K N0^3)
MT = K * Wp / (p / K) if True else None                          # K W' / |P| = K^2 W'/p
ML = K ** 2 * Wpp
Mw = ML * Ph * Ph.T + MT * (sp.eye(3) - Ph * Ph.T)
Mfull = N0 * (Mw + gam * Fp2 * kv * kv.T)
kap = clock + gam * Fp1
b = I * kap * kv - K * Wp * Ph                                  # coefficient of dN in the dP-equation (row)
a = mu ** 2 / (K * N0 ** 3)
A = sp.zeros(4, 4)
A[0, 0] = a
for j in range(3):
    A[0, j + 1] = sp.conjugate(b[j]) if False else (-I * kap * kv[j] - K * Wp * Ph[j])
    A[j + 1, 0] = b[j]
for i in range(3):
    for j in range(3):
        A[i + 1, j + 1] = -Mfull[i, j]
detA = sp.factor(sp.simplify(A.det()))
Minv = Mfull.inv()
S = a + (kap ** 2 * (kv.T * Minv * kv)[0] + (K * Wp) ** 2 * (Ph.T * Minv * Ph)[0])
ident = sp.simplify(A.det() - (-1) ** 3 * Mfull.det() * S)
out = {"mutate": MUT, "detA_identity_residual": str(ident), "S": str(sp.simplify(S))}
print("det A = -det(Mfull) * S ; residual:", ident)

# limits
S_p0 = sp.simplify(S.subs(p, 0)) if False else None
Sp = sp.simplify(sp.limit(S, p, 0))
print("S at P0 -> 0:", Sp)
Sa = sp.simplify(sp.limit(S.subs(Fp2, 0), p, a0))
print("S at |P| -> a0/K (F''=0):", Sa)
out["S_P0_0"] = str(Sp); out["S_P_to_a0overK_Fpp0"] = str(Sa)
# Minkowski / FRW with P = 0: S = mu^2/(K N0^3) + kap^2 k^2 / (N0 (K + gam F'' k^2))
print("S(P=0) as k -> 0:", sp.limit(Sp.subs(k2, 0).subs(k3, 0), k1, 0))

# numeric sweep of S's sign over the adopted ranges (dimensionless: K = a0 = 1; gamma F'' k^2 and kappa explicit)
rng = np.random.default_rng(5)
neg = 0; zero = 0; tot = 0; smin = np.inf; flagged = []
Sf = sp.lambdify((K, N0, mu, gam, a0, p, Fp1, Fp2, k1, k2, k3), S, "numpy")
for _ in range(200000):
    pv = rng.uniform(0, 0.999999)
    args = (1.0, rng.uniform(0.5, 2.0), rng.choice([0.0, 10 ** rng.uniform(-3, 9)]), 10 ** rng.uniform(-6, 6), 1.0, pv,
            rng.choice([0.0, 10 ** rng.uniform(-6, 3)]), rng.choice([0.0, 1.0, rng.uniform(0, 3)]),
            *(rng.normal(size=3) * 10 ** rng.uniform(-4, 4)))
    v = float(np.real(Sf(*args)))
    if v <= 0:                                   # re-evaluate exactly (rational arguments) before counting
        ex = S.subs(dict(zip((K, N0, mu, gam, a0, p, Fp1, Fp2, k1, k2, k3), [sp.nsimplify(float(q_), rational=True) for q_ in args])))
        v_ex = sp.N(ex, 60)
        flagged.append({"args": [float(q_) for q_ in args], "float64": v, "exact": str(v_ex)})
        v = float(v_ex)
    tot += 1; smin = min(smin, v)
    if v < 0: neg += 1
    if v == 0: zero += 1
out["sweep"] = {"points": tot, "S_negative_exact": neg, "S_zero_exact": zero, "S_min": smin, "float64_flagged": flagged}
print("sweep:", out["sweep"])
# the locus where S = 0 for k != 0: needs mu = 0, p = 0 and kappa = 0; kappa = 1 + gamma F' >= 1 for the blend (F' >= 0)
# S = a + kappa^2 k.M^-1.k + (K W')^2 Phat.M^-1.Phat with M positive definite (M_L, M_T > 0 on [0, a0), gamma F'' >= 0):
# every term >= 0.  S = 0 at k != 0 needs mu = 0, W' = 0 (P0 = 0) and kappa = 1 + gamma F' = 0, i.e. F' = -1/gamma < 0,
# which the blend never reaches (F' = b f'(q) >= 0).  So for the adopted theory S > 0 at every k != 0.
mt_pos = sp.simplify(MT.subs(p, sp.Symbol("pp", positive=True)))
out["MT"] = str(mt_pos); out["ML"] = str(sp.simplify(ML))
print("M_T =", mt_pos, " M_L =", sp.simplify(ML), " (both > 0 for 0 <= p < a0)")
json.dump(out, open("dof1_r3_MUTATE.json" if MUT else "dof1_r3.json", "w"), indent=1)
