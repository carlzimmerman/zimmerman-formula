#!/usr/bin/env python3
"""G9H1 part I: the exact identity behind branch G (free-falling clock) of form B, checked with sympy.

Criteria: FROZEN_CRITERIA.md (ff06e7db24). Action and stresses as RTS1 (FORM_B_RELATIVISTIC_THEORY.md, sections 2-3).
c = 1, K = 4 pi G. Checks I1-I4 and twin TI. Run: caffeinate -i nice -n 17 python3 -I -B g9h1_identity.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import os, sys, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, RES = [], {"lane": "G9H1", "criteria": "ff06e7db24", "part": "I", "checks": {}}


def say(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    RES["checks"][name] = dict(ok=bool(ok), detail=str(detail))
    say(f"{name} {'PASS' if ok else 'FAIL'}  {detail}")


a0, Kc, gL, mu, b = sp.symbols("a0 K gamma_L mu_K b", positive=True)
p, q, Pi = sp.symbols("p q Pi", real=True)

# ---------------- I1: W and F at zero
W = (a0 ** 2 / Kc) * (-p / a0 - sp.log(1 - p / a0))
Wp = sp.simplify(sp.diff(W, p))
cblend = sp.Rational(122363904, 44610575)
fsmall = cblend * q ** 6                      # the blend near zero (q <= 1/2), RTS1 [R06]
Fbl = b ** 2 * fsmall.subs(q, Pi / b)
Fraw = Pi ** 2 / 2
i1 = dict(W0=sp.simplify(W.subs(p, 0)), Wp0=sp.simplify(Wp.subs(p, 0)),
          Wp_over_p_at0=sp.simplify(sp.limit(Wp / p, p, 0)),
          F0=Fbl.subs(Pi, 0), Fp0=sp.diff(Fbl, Pi).subs(Pi, 0), Fpp0=sp.diff(Fbl, Pi, 2).subs(Pi, 0),
          Fraw0=Fraw.subs(Pi, 0), Frawp0=sp.diff(Fraw, Pi).subs(Pi, 0))
check("I1", i1["W0"] == 0 and i1["Wp0"] == 0 and i1["F0"] == 0 and i1["Fp0"] == 0 and i1["Fraw0"] == 0
      and i1["Frawp0"] == 0, f"{i1}  (W'(p)/p -> {i1['Wp_over_p_at0']} finite, so dW(K|P|)/dP_i = K^2 W'(p)/p P_i -> 0)")

# ---------------- I2: first derivatives of the extra Lagrangian at the branch-G point
P = sp.symbols("P1:4", real=True)
A = sp.symbols("A1:4", real=True)
n = sp.symbols("n0:4", real=True)
Q, lam, D = sp.symbols("Q lambda_m D", real=True)     # D = nabla.P treated as an independent argument
Pmod = sp.sqrt(sum(x ** 2 for x in P))
PA = sum(P[i] * A[i] for i in range(3))
nP = sum(n[i + 1] * P[i] for i in range(3))            # n.P with P spatial components (n0 multiplies P^0 = 0)
PiE = D - PA
pt = {**{x: 0 for x in P}, **{x: 0 for x in A}, Q: 1, lam: 0, D: 0}
args = list(P) + list(A) + [Q, lam, D] + list(n)
d1 = {}
for Fname, Fexpr in (("blend", Fbl), ("raw", Fraw)):
  Lx = 2 * mu ** 2 * (Q - 1) ** 2 / (4 * Kc) + PA - W.subs(p, Kc * Pmod) - gL * Fexpr.subs(Pi, PiE) + lam * nP
  for x in args:
    e = sp.diff(Lx, x)
    if x in P:   # |P| is not smooth at 0: take the limit along P = s e_k for each direction k
        sv = sp.Symbol("s", positive=True)
        e = [sp.limit(e.subs({P[k]: sv, **{P[j]: 0 for j in range(3) if j != k}, **{y: 0 for y in A}, Q: 1, lam: 0,
                              D: 0}), sv, 0) for k in range(3)]
        e = sp.simplify(sum(abs(z) for z in e))
    else:
        e = sp.simplify(e.subs(pt))
    d1[Fname + ":" + str(x)] = e
check("I2", all(v == 0 for v in d1.values()), f"dL_x/d(arg) at P=0, A=0, Q=1, lambda=0, nabla.P=0, blend and raw F: {d1}")

# ---------------- I3: RTS1's stresses and E1-E3 at the point (generic components)
g = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"g{min(i,j)}{max(i,j)}"))
nl = sp.Matrix(sp.symbols("nl0:4"))
h = g + nl * nl.T
Pl = sp.Matrix([0] + list(P))                                  # P_m, spatial
dl = sp.Matrix(sp.symbols("dl0:4"))                            # d_m l, l = ln Q
cD = sp.Matrix(sp.symbols("cD0:4"))                            # calD_m = d F' - F' d l
Fv, Fpv, Wv, Wpv, divP = sp.symbols("Fv Fpv Wv Wpv divP")
TQ = g * mu ** 2 * (Q - 1) ** 2 / (2 * Kc) + (mu ** 2 / Kc) * Q * (Q - 1) * nl * nl.T
TW = -g * Wv + Kc * Wpv * (Pl * Pl.T) / sp.Symbol("Pmod")
sym = lambda u, v: (u * v.T + v * u.T) / 2
TP = g * PA + 2 * sym(Pl, dl) + divP * nl * nl.T - 2 * lam * sym(nl, Pl) \
    + gL * (-g * Fv + Pi * Fpv * h + h * sp.Symbol("PrcDr") - 2 * sym(Pl, cD))
# PrcDr = P^r calD_r is linear in P (P^r = g^{rs} P_s), so it is 0 at P = 0
at = {**{x: 0 for x in P}, **{x: 0 for x in A}, Q: 1, lam: 0, Fv: 0, Fpv: 0, Wv: 0, divP: 0, Pi: 0, sp.Symbol("PrcDr"): 0}
ZQ = sp.simplify(TQ.subs(at)); ZW = sp.simplify(TW.subs(at)); ZP = sp.simplify(TP.subs(at))
E2 = [sp.simplify(((1 + gL * Fpv) * A[i] + gL * sp.Symbol(f"DFp{i}") - 0).subs({**at, sp.Symbol(f"DFp{i}"): 0}))
      for i in range(3)]       # D_m F'(Pi) = 0 where Pi = 0 everywhere; RHS K W' P-hat -> 0 (I2)
lam_E2 = sp.simplify(((1 + gL * Fpv) * sp.Symbol("ndlnN") + gL * sp.Symbol("ndFp")).subs(
    {Fpv: 0, sp.Symbol("ndlnN"): 0, sp.Symbol("ndFp"): 0}))    # N = 1/Q = 1
rhoQ = sp.simplify((sp.Symbol("divFP") / Q + mu ** 2 * (Q - 1) / Kc).subs({Q: 1, sp.Symbol("divFP"): 0}))
check("I3", ZQ == sp.zeros(4, 4) and ZW == sp.zeros(4, 4) and ZP == sp.zeros(4, 4) and all(e == 0 for e in E2)
      and lam_E2 == 0 and rhoQ == 0,
      f"T^Q, T^W, T^P all zero matrices; E2 residual {E2}; lambda from E2 = {lam_E2}; rho_Q = {rhoQ} (E3 then holds)")

# ---------------- I4: unit-rate khronon on a curved static spherical metric with free nu(r), lambda(r)
t, r, th, ph = sp.symbols("t r theta phi", positive=True)
X = (t, r, th, ph)
nu = sp.Function("nu")(r); la = sp.Function("lam")(r)
gm = sp.diag(-sp.exp(nu), sp.exp(la), r ** 2, r ** 2 * sp.sin(th) ** 2)
gi = gm.inv()
Sp = sp.sqrt(sp.exp(la) * (sp.exp(-nu) - 1))          # S'(r), infall/outflow sign irrelevant (squared below)
S = sp.Function("S")(r)
tau = t + S
dtau = [sp.diff(tau, x) for x in X]
Q2 = sp.simplify(-sum(gi[i, j] * dtau[i] * dtau[j] for i in range(4) for j in range(4)))
Q2v = sp.simplify(Q2.subs(sp.Derivative(S, r), Sp))
Gam = [[[sp.simplify(sum(gi[a_, d] * (sp.diff(gm[d, b_], X[c]) + sp.diff(gm[d, c], X[b_]) - sp.diff(gm[b_, c], X[d]))
                         for d in range(4)) / 2) for c in range(4)] for b_ in range(4)] for a_ in range(4)]
Qs = sp.sqrt(Q2)
ul = [-dtau[m] / Qs for m in range(4)]
uu = [sum(gi[m, k] * ul[k] for k in range(4)) for m in range(4)]
Du = [[sp.diff(ul[m], X[k]) - sum(Gam[l][k][m] * ul[l] for l in range(4)) for m in range(4)] for k in range(4)]
acc = [sum(uu[k] * Du[k][m] for k in range(4)) for m in range(4)]
theta_e = sum(gi[k, m] * Du[k][m] for k in range(4) for m in range(4))
Sd = {sp.Derivative(S, (r, 2)): sp.diff(Sp, r), sp.Derivative(S, r): Sp}
acc_v = [sp.simplify(e.subs(Sd)) for e in acc]
theta_v = sp.simplify(theta_e.subs(Sd))
check("I4", sp.simplify(Q2v - 1) == 0 and all(e == 0 for e in acc_v),
      f"Q^2 - 1 = {sp.simplify(Q2v - 1)}; a_m = {acc_v} (free nu(r), lambda(r))")

# also: the mu_K term's khronon variation at Q = 1 (radial reduction tau = t + S + delta(r))
dl_ = sp.Function("delta")(r)
Q2d = Q2.subs(S, S + dl_).doit()
LmuR = sp.sqrt(-gm.det()) * 2 * mu ** 2 * (sp.sqrt(Q2d) - 1) ** 2 / (4 * Kc)
ELmu = sp.euler_equations(LmuR, [dl_], [r])[0].lhs
ELmu_v = sp.simplify(ELmu.subs(dl_, 0).doit().subs(Sd))
check("I4b_muK_variation", sp.simplify(ELmu_v) == 0, f"EL[delta] of the mu_K term at Q = 1: {ELmu_v}")

# ---------------- twin TI: a planted beta theta^2/(4K) must not vanish on the same khronon
beta = sp.Symbol("beta", positive=True)
Lb = sp.sqrt(-gm.det()) * beta * theta_e ** 2 / (4 * Kc)
Lb_d = Lb.subs(S, S + dl_).doit()
ELb = sp.euler_equations(Lb_d, [dl_], [r])[0].lhs
ELb_v = sp.simplify(ELb.subs(dl_, 0).doit().subs({sp.Derivative(S, (r, 3)): sp.diff(Sp, r, 2), **Sd}))
# Schwarzschild exterior as a concrete point
Mm = sp.Symbol("M", positive=True)
schw = {nu: sp.log(1 - 2 * Mm / r), la: -sp.log(1 - 2 * Mm / r)}
th_s = sp.simplify(theta_v.subs(schw).doit())
ELb_s = sp.simplify(ELb_v.subs(schw).doit())
check("TI_bites", th_s != 0 and ELb_s != 0,
      f"theta (Schwarzschild) = {th_s}; EL[delta] of beta theta^2 = {sp.simplify(ELb_s.subs({Mm: 1, r: 5}))} at M=1, r=5")
RES["theta_schw"] = str(th_s)

n_ok = sum(1 for c in RES["checks"].values() if c["ok"])
say(f"{n_ok}/{len(RES['checks'])} checks pass")
with open(os.path.join(HERE, "g9h1_identity.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, "g9h1_identity.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(0 if n_ok == len(RES["checks"]) else 1)
