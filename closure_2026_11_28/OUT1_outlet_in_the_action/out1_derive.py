#!/usr/bin/env python3
"""OUT1 sympy lemmas (FROZEN_CRITERIA.md section 2 and KA3 / MT2).
Usage: nice -n 19 python3 -I -B out1_derive.py OUT.json [--mutate MT2] > out1_derive.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

L1  lambda from projecting the P equation (Euler-Lagrange of the P part of PAPER70 Eq. A) on n, in two off-shell
    writings of A: unprojected A_m = -d_m l (PAPER70's lambda) and projected A_m = -h_m^n d_n l (lambda = gamma n.dF').
L2  with PAPER70's lambda, the clock-frame momentum density (energy flux) n^m h^n_k T_mn of T^P + T^W + T^Q vanishes
    identically, for ANY F, any n.dF' (front-crossing rate) and any n.dl. Also KA: n^m n^n T_mn equals PAPER70's
    (mu^2/2K)(Q^2-1) + W + Pi + gamma F.
L3  dust branch of mu_K^2 (Q-1)^2/(2K): energy density and sound speed c_s^2 = (Q-1)/Q (units c = 1).
L4  leaf mode (SV2 dispersion at alpha = beta = lambda_kh = 0): omega^2 = Pi (K f + gamma Fpp k^2); sup group speed
    sqrt(gamma Fpp Pi); no real propagating branch when Pi <= 0 and Fpp = 0.
"""
import sys, json
import sympy as sp

MUT = "--mutate" in sys.argv and sys.argv[sys.argv.index("--mutate") + 1]
out = {"lane": "OUT1", "script": "out1_derive.py", "mutate": MUT or None}
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---------------- local frame at a point: eta = diag(-1,1,1,1), clock normal n^m = (1,0,0,0) -----------------
eta = sp.diag(-1, 1, 1, 1)
nU = sp.Matrix([1, 0, 0, 0]); nD = eta * nU                    # n_m = (-1,0,0,0)
h = eta + nD * nD.T                                           # h_mn
gam, Fp, F, Kc, Wp, Wv, mu, Qs, lam = sp.symbols("gamma Fp F K Wp W mu Q lambda", real=True)
p1, p2, p3 = sp.symbols("P1 P2 P3", real=True)
l = sp.symbols("l0:4", real=True)          # d_m l, l = ln Q (l0 = n.dl: rate along the clock)
d = sp.symbols("d0:4", real=True)          # d_m F'(Pi) (d0 = n.dF': the front-crossing rate)
divP = sp.symbols("divP", real=True)
PU = sp.Matrix([0, p1, p2, p3]); PD = eta * PU               # spatial: n.P = 0
Pabs = sp.sqrt(p1**2 + p2**2 + p3**2)
dl = sp.Matrix(l); dF = sp.Matrix(d)

# ---- L1: Euler-Lagrange of L_P = P^m A_m - W(K|P|) - gamma F(Pi) + lambda n_m P^m, Pi = d_m P^m - P^m A_m --------
# Variation (integration by parts of -gamma F'(Pi) d_m dP^m gives +gamma d_m F'):
#   E_m = A_m (1 + gamma F') + gamma d_m F' - K W' P_m/|P| + lambda n_m = 0  (derived symbolically below on a 1-component
#   toy to confirm the integration-by-parts sign, then used covariantly).
x = sp.symbols("x0:4", real=True)
Pf = [sp.Function("P%d" % i)(*x) for i in range(4)]
Af = [sp.Function("A%d" % i)(*x) for i in range(4)]
Ff = sp.Function("Fs"); Wf = sp.Function("Ws"); lamf = sp.Function("lam")(*x)
Pi_f = sum(sp.diff(Pf[i], x[i]) for i in range(4)) - sum(Pf[i] * Af[i] * (eta[i, i]) for i in range(4))   # P^m A_m with A_m lowered
# use components P^m (upper) and A_m (lower): P^m A_m = sum P[i]*A[i]; redo without eta factor
Pi_f = sum(sp.diff(Pf[i], x[i]) for i in range(4)) - sum(Pf[i] * Af[i] for i in range(4))
nlow = [-1, 0, 0, 0]
Pnorm2 = sum(eta[i, i] * Pf[i]**2 for i in range(4))
Lf = sum(Pf[i] * Af[i] for i in range(4)) - Wf(Kc * sp.sqrt(Pnorm2)) - gam * Ff(Pi_f) + lamf * sum(nlow[i] * Pf[i] for i in range(4))
EL = sp.euler_equations(Lf, Pf, x)
# evaluate on a configuration with P^0 = 0 (n.P = 0); contract with n^m = (1,0,0,0): take the P^0 equation
E0 = EL[0].lhs
FpS = sp.Symbol("Fprime"); dF0 = sp.Symbol("dFprime0")
E0s = E0.subs(Pf[0], 0).doit()
# replace F'(Pi) and its x0-derivative by symbols
E0s = E0s.replace(lambda e: isinstance(e, sp.Subs) or (isinstance(e, sp.Derivative) and e.expr.func == Ff), lambda e: e)
P("L1 raw P^0 Euler-Lagrange equation (P^0 = 0 set):")
P("   ", sp.simplify(E0s))
# The structure is: A_0 + gamma*(A_0*F'(Pi) + d/dx0 F'(Pi)) - lambda (+ W term that vanishes at P^0 = 0) = 0
# Solve covariantly with symbols:
A_unproj = -dl                                      # A_m = -d_m l
A_proj = -(h * dl)                                  # A_m = -h_m^n d_n l  (h symmetric, h^n_m = h_mn in this frame)
def lam_from(Avec):
    Em = Avec * (1 + gam * Fp) + gam * dF - Kc * Wp * PD / Pabs + lam * nD
    eq = (nU.T * Em)[0]                             # n^m E_m = 0
    return sp.solve(sp.Eq(eq, 0), lam)[0]
lam_u = sp.simplify(lam_from(A_unproj)); lam_p = sp.simplify(lam_from(A_proj))
# PAPER70: lambda = (1 + gamma Pi_+) n.d ln N + gamma n.d Pi_+, ln N = -l, Pi_+ -> F'
lam_P70 = (1 + gam * Fp) * (-l[0]) + gam * d[0]
r1 = sp.simplify(lam_u - lam_P70)
P("L1 lambda (unprojected A, PAPER70's writing):", lam_u, "| minus PAPER70:", r1)
P("L1 lambda (projected A):", lam_p, "| = gamma n.dF' exactly:", sp.simplify(lam_p - gam * d[0]) == 0)
P("L1 difference (form-dependent piece) lam_u - lam_p =", sp.simplify(lam_u - lam_p), "(gamma-independent part -l0 = n.d ln N)")
# Check the toy Euler-Lagrange agrees in sign: substitute F' -> FpS etc. by inspection of printed form (reported).
out["L1"] = dict(lambda_unprojected=str(lam_u), lambda_projected=str(lam_p), residual_vs_PAPER70=str(r1))

# ---- L2: clock-frame momentum density of the P, W, Q sectors -------------------------------------------------
lam_use = lam_P70
if MUT == "MT2":
    lam_use = (1 + gam * Fp) * (-l[0]) - gam * d[0]        # sign of gamma n.dF' flipped
    P("MUTATE MT2: lambda with the sign of gamma n.dF' flipped:", lam_use)
calD = dF - Fp * dl                                   # D_m = d_m F' - F' d_m l
PdotA = (PU.T * A_unproj)[0]
def sym2(a, b):  # 2 a_(m b_n)
    return a * b.T + b * a.T
Pi_s = sp.Symbol("Pi", real=True)
TP = eta * PdotA + sym2(PD, dl) + divP * nD * nD.T - lam_use * sym2(nD, PD) \
     + gam * (-eta * F + Pi_s * Fp * h + h * (PU.T * calD)[0] - sym2(PD, calD))
TW = -eta * Wv + Kc * Wp * PD * PD.T / Pabs
TQ = eta * mu**2 * (Qs - 1)**2 / (2 * Kc) + (mu**2 / Kc) * Qs * (Qs - 1) * nD * nD.T
mom = {}
for name, T in (("T^P", TP), ("T^W", TW), ("T^Q", TQ)):
    v = sp.simplify((nU.T * T * h)).applyfunc(sp.simplify)     # n^m T_mn h^n_k
    mom[name] = [sp.simplify(c) for c in v]
    P("L2 clock-frame momentum density of", name, ":", mom[name])
tot = [sp.simplify(sum(mom[k][i] for k in mom)) for i in range(4)]
P("L2 total (P + W + Q):", tot)
L2_ok = all(c == 0 for c in tot)
P("L2 identically zero for any F, any n.dF' (front speed), any n.dl:", L2_ok)
# energy density KA (PAPER70 E5): n n T = (mu^2/2K)(Q^2-1) + W + Pi + gamma F, with Pi = divP - P.A
ennT = sp.simplify((nU.T * (TP + TW + TQ) * nU)[0])
ennT = sp.simplify(ennT.subs(Pi_s, divP - PdotA))
ref = mu**2 * (Qs**2 - 1) / (2 * Kc) + Wv + (divP - PdotA) + gam * F
KA_e = sp.simplify(ennT - ref)
P("KA energy density n n T minus PAPER70 E5:", KA_e)
out["L2"] = dict(momentum_density=dict((k, [str(c) for c in v]) for k, v in mom.items()), total=[str(c) for c in tot],
                 identically_zero=bool(L2_ok), KA_energy_density_residual=str(KA_e))

# ---- L3: dust branch ------------------------------------------------------------------------------------------
pQ = mu**2 * (Qs - 1)**2 / (2 * Kc)                    # p(Q): the Lagrangian term 2 mu^2 (Q-1)^2 /(4K)
epsQ = sp.simplify(Qs * sp.diff(pQ, Qs) - pQ)
cs2 = sp.simplify(sp.diff(pQ, Qs) / sp.diff(epsQ, Qs))
P("L3 dust energy density:", sp.factor(epsQ), "| matches T^Q n n:", sp.simplify(epsQ - mu**2 * (Qs**2 - 1) / (2 * Kc)) == 0)
P("L3 dust sound speed c_s^2 = dp/deps =", cs2, "; p/eps =", sp.simplify(pQ / epsQ))
out["L3"] = dict(eps=str(epsQ), cs2=str(cs2), p_over_eps=str(sp.simplify(pQ / epsQ)))

# ---- L4: leaf mode ------------------------------------------------------------------------------------------------
k, f, Fpp, PiL = sp.symbols("k f Fpp Pi_L", positive=True)
om = sp.sqrt(PiL * (Kc * f + gam * Fpp * k**2))
vg = sp.simplify(sp.diff(om, k))
vg_inf = sp.limit(vg, k, sp.oo)
P("L4 leaf omega^2 =", om**2, "; group speed =", vg, "; k -> oo:", vg_inf, "; k -> 0:", sp.limit(vg, k, 0))
Pineg = sp.Symbol("Pi_neg", negative=True)
om2_skin = (Pineg * (Kc * f + gam * 0 * k**2))
P("L4 in the skin (Pi < 0, F'' = 0): omega^2 =", om2_skin, "-> sign", sp.sign(om2_skin), "(no real propagating branch; not graded)")
out["L4"] = dict(omega2=str(om**2), group_speed=str(vg), group_speed_kinf=str(vg_inf))

ok = (r1 == 0) and L2_ok and (KA_e == 0) and (sp.simplify(lam_p - gam * d[0]) == 0)
word = ("KA3 PASS" if ok else "KA3 FAIL")
if MUT:
    word = ("MT2 BITES (momentum density nonzero)" if not L2_ok else "MT2 DOES NOT BITE")
P("WORD:", word)
out["word"] = word; out["log"] = LOG
json.dump(out, open(sys.argv[1], "w"), indent=1)
