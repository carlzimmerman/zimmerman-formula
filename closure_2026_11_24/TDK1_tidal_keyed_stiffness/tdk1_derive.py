"""TDK1 sympy derivations (T1a, T1b, T4 edge identity, KA1, KA2). Usage: python3 -I -B tdk1_derive.py tdk1_derive.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Every residual is printed and stored."""
import json, sys, time
import sympy as sp

T0 = time.time(); OUT = {"lane": "TDK1", "part": "derive", "residuals": {}, "statements": {}}
def R(name, expr):
    v = sp.simplify(expr); OUT["residuals"][name] = str(v); print(f"residual {name}: {v}"); return v

# ---------- generic curvature helpers ----------
def christoffel(g, X):
    n = len(X); gi = g.inv()
    return [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n)) / 2)
              for c in range(n)] for b in range(n)] for a in range(n)]
def riemann(g, X):  # R^a_{bcd}
    n = len(X); G = christoffel(g, X)
    Rm = [[[[sp.simplify(sp.diff(G[a][b][d], X[c]) - sp.diff(G[a][b][c], X[d]) + sum(G[a][c][e] * G[e][b][d] - G[a][d][e] * G[e][b][c] for e in range(n)))
             for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
    return Rm
def lower(g, Rm):
    n = g.shape[0]
    return [[[[sp.simplify(sum(g[a, e] * Rm[e][b][c][d] for e in range(n))) for d in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
def weyl(g, X):
    n = len(X); Rm = riemann(g, X); Rl = lower(g, Rm)
    Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(Rm[a][b][a][d] for a in range(n))))
    Rs = sp.simplify(sum(g.inv()[i, j] * Ric[i, j] for i in range(n) for j in range(n)))
    C = {}
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    C[(a, b, c, d)] = sp.simplify(Rl[a][b][c][d] - (g[a, c] * Ric[b, d] - g[a, d] * Ric[b, c] - g[b, c] * Ric[a, d] + g[b, d] * Ric[a, c]) / (n - 2)
                                                  + Rs * (g[a, c] * g[b, d] - g[a, d] * g[b, c]) / ((n - 1) * (n - 2)))
    return C

# ---------- KA1: flat FRW is conformally flat ----------
t, x, y, z = sp.symbols("t x y z", real=True); a = sp.Function("a")(t)
gF = sp.diag(-1, a ** 2, a ** 2, a ** 2)
CF = weyl(gF, [t, x, y, z]); maxC = sp.simplify(sum(sp.Abs(v) for v in CF.values()))
R("KA1_FRW_weyl_sum_abs", maxC)
# W_H on FRW: R3 = 0 (flat leaves), K_ij = a adot delta_ij (g_ij = a^2 delta), K = 3 H
H = sp.Symbol("H"); h3 = sp.eye(3) * a ** 2; Kij = H * h3; Ktr = 3 * H
M = Ktr * Kij - Kij * h3.inv() * Kij; MTF = M - (M.trace() * 0 + (h3.inv() * M).trace()) * h3 / 3
R("T1a_WH_on_FRW", sp.simplify(sum(MTF[i, j] ** 2 for i in range(3) for j in range(3))))

# ---------- KA2 + T1a: weak-field point mass and the spherical identity ----------
G_, Mm, r = sp.symbols("G M r", positive=True)
X3 = sp.symbols("x1 x2 x3", real=True); rr = sp.sqrt(sum(v ** 2 for v in X3))
Phi = -G_ * Mm / rr
Hs = sp.Matrix(3, 3, lambda i, j: sp.diff(Phi, X3[i], X3[j])); E = Hs - Hs.trace() * sp.eye(3) / 3
W = sp.simplify(sum(E[i, j] ** 2 for i in range(3) for j in range(3)))
R("KA2_pointmass_W_minus_6G2M2_over_r6", sp.simplify(W - 6 * G_ ** 2 * Mm ** 2 / rr ** 6))
# general spherical Phi(r): traceless Hessian norm = sqrt(2/3)|g' - g/r|
Pf = sp.Function("P")
Phig = Pf(rr); Hg = sp.Matrix(3, 3, lambda i, j: sp.diff(Phig, X3[i], X3[j])); Eg = Hg - Hg.trace() * sp.eye(3) / 3
Wg = sum(Eg[i, j] ** 2 for i in range(3) for j in range(3))
s = sp.Symbol("s", positive=True); gfun = sp.Function("g")
Wg_s = Wg.subs({X3[0]: s, X3[1]: 0, X3[2]: 0}).doit()
Wg_s = sp.simplify(Wg_s.replace(sp.Derivative, lambda *aa: sp.Derivative(*aa)))
# write in terms of P'(s), P''(s)
P1, P2 = sp.symbols("P1 P2")
Wsub = sp.simplify(Wg_s.subs({sp.Derivative(Pf(s), (s, 2)): P2}).subs({sp.Derivative(Pf(s), s): P1}))
R("T1a_spherical_W_minus_(2/3)(g'-g/r)^2", sp.simplify(Wsub - sp.Rational(2, 3) * (P2 - P1 / s) ** 2))
mfun = sp.Function("m"); rho = sp.Function("rho")
g_r = G_ * mfun(r) / r ** 2; gp = sp.diff(g_r, r).subs(sp.Derivative(mfun(r), r), 4 * sp.pi * r ** 2 * rho(r))
rbar = 3 * mfun(r) / (4 * sp.pi * r ** 3)
R("T1a_identity_g'-g/r-4piG(rho-rhobar)", sp.simplify(gp - g_r / r - 4 * sp.pi * G_ * (rho(r) - rbar)))

# ---------- T1a/T1b: TT reduction (plus polarisation along z) ----------
eps = sp.Symbol("epsilon"); hf = sp.Function("h")(t, z); c = sp.Symbol("c", positive=True)
X4 = [t, x, y, z]
gT = sp.diag(-c ** 2, 1 + eps * hf, 1 - eps * hf, 1)
RmT = lower(gT, riemann(gT, X4))
R0x0x = sp.series(RmT[0][1][0][1], eps, 0, 2).removeO()
R("T1a_Rtxtx_plus_half_hddot_eps", sp.simplify(R0x0x - (-eps * sp.diff(hf, t, 2) / 2)))
# E_ij (s^-2) = R_titj (t coordinate time) at linear order; W = 2 E_xx^2 = (1/2) hddot^2
# spatial (H) form: leaves t = const, induced metric diag(1+eps h, 1-eps h, 1); K_ij = (1/2c?) use K_ij = -(1/2) dh/dt (s^-1)
h3 = sp.diag(1 + eps * hf, 1 - eps * hf, 1); X3s = [x, y, z]
R3m = riemann(h3, X3s); Ric3 = sp.Matrix(3, 3, lambda b, d: sum(R3m[a_][b][a_][d] for a_ in range(3)))
Ric3_lin = Ric3.applyfunc(lambda e: sp.series(e, eps, 0, 2).removeO())
R("T1a_R3xx_lin_plus_half_hzz", sp.simplify(Ric3_lin[0, 0] - (-eps * sp.diff(hf, z, 2) / 2)))
# On shell (GR wave eq hddot = c^2 h_zz): c^2 R3_xx = -(1/2) hddot = E_xx. K K_ij - K_ik K^k_j is O(eps^2). So W_H = W on shell at O(eps^2).
R("T1a_onshell_c2R3xx_minus_Exx", sp.simplify((c ** 2 * Ric3_lin[0, 0] - (-eps * sp.diff(hf, t, 2) / 2)).subs(sp.diff(hf, z, 2), sp.diff(hf, t, 2) / c ** 2)))

# quadratic TT Lagrangians. a = c^4/(32 pi G); b = L_K0 |f'(0)| / W_*; W = (1/2) hddot^2 (C), W_H = (1/2) c^4 h_zz^2 (H).
A_, B_, w, k = sp.symbols("a b omega k", positive=True)
ht, hz, htt, hzz = sp.symbols("h_t h_z h_tt h_zz")
L_C = A_ * (ht ** 2 / c ** 2 - hz ** 2) - B_ * htt ** 2 / 2
L_H = A_ * (ht ** 2 / c ** 2 - hz ** 2) - B_ * c ** 4 * hzz ** 2 / 2
OUT["statements"]["Ostrogradsky_C_d2L/dhtt2"] = str(sp.diff(L_C, htt, 2)); OUT["statements"]["Ostrogradsky_H_d2L/dhtt2"] = str(sp.diff(L_H, htt, 2))
print("d2 L_C / d h_tt^2 =", sp.diff(L_C, htt, 2), " (nonzero: Ostrogradsky)   d2 L_H / d h_tt^2 =", sp.diff(L_H, htt, 2))
# Euler-Lagrange for plane wave exp(i(kz - wt)): each derivative -> factor; dispersion
# For L(h_t, h_z, h_tt, h_zz): EL = -d_t(L_ht) - d_z(L_hz) + d_tt(L_htt) + d_zz(L_hzz) = 0
def disp(L):
    dt, dz = -sp.I * w, sp.I * k
    Lht = sp.diff(L, ht); Lhz = sp.diff(L, hz); Lhtt = sp.diff(L, htt); Lhzz = sp.diff(L, hzz)
    # linear in fields: substitute h_t = dt h, h_z = dz h, ... with h = 1
    sub = {ht: dt, hz: dz, htt: dt ** 2, hzz: dz ** 2}
    return sp.expand(-dt * Lht.subs(sub) - dz * Lhz.subs(sub) + dt ** 2 * Lhtt.subs(sub) + dz ** 2 * Lhzz.subs(sub))
DC = disp(L_C); DH = disp(L_H)
W2 = sp.Symbol("W2", positive=True)
DCp = sp.expand(DC.subs(w, sp.sqrt(W2))); DHp = sp.expand(DH.subs(w, sp.sqrt(W2)))
rootsC = sp.solve(DCp, W2); rootsH = sp.solve(DHp, W2)
print("dispersion C:", sp.factor(DCp), "roots w^2:", rootsC); print("dispersion H:", sp.factor(DHp), "roots w^2:", rootsH)
OUT["statements"]["dispersion_C"] = str(sp.factor(DCp)); OUT["statements"]["roots_C"] = [str(v) for v in rootsC]
OUT["statements"]["dispersion_H"] = str(sp.factor(DHp)); OUT["statements"]["roots_H"] = [str(v) for v in rootsH]
ell2 = sp.Symbol("ell2", positive=True)
R("T1b_H_root_minus_c2k2(1+ell2 k2), ell2=b c^4/(2a)", sp.simplify((rootsH[0] - c ** 2 * k ** 2 * (1 + ell2 * k ** 2)).subs(ell2, B_ * c ** 4 / (2 * A_))))
discC = sp.discriminant(sp.Poly(DCp, W2)); OUT["statements"]["disc_C"] = str(sp.factor(discC)); print("discriminant C (w^2 complex when < 0):", sp.factor(discC))
# second (Ostrogradsky) branch at k -> 0: w^2 -> 2 a/(b c^2) = c^2/ell2
OUT["statements"]["C_ghost_branch_k0"] = str([sp.limit(v, k, 0) for v in rootsC]); print("C roots at k->0:", [sp.limit(v, k, 0) for v in rootsC])
# ell^2 in record units: b = L_K0/W_*, a = c^4/(32 pi G), L_K0 = 2 pi G N^2/mu^2, W_* = (4 pi G rho_DE)^2
Gs, N, mu, rde = sp.symbols("G N mu rho_DE", positive=True)
ell2_rec = sp.simplify((2 * sp.pi * Gs * N ** 2 / mu ** 2) / (4 * sp.pi * Gs * rde) ** 2 * c ** 4 / (2 * c ** 4 / (32 * sp.pi * Gs)))
R("T1c_ell2_minus_2(N/rhoDE)^2/mu^2", sp.simplify(ell2_rec - 2 * (N / rde) ** 2 / mu ** 2))
# n >= 2: f = 1/(1+u^n), f'(0) = 0, so no quadratic term
u, nn = sp.symbols("u n", positive=True)
for n_ in (1, 2, 3):
    fp0 = sp.limit(sp.diff(1 / (1 + u ** n_), u), u, 0); OUT["statements"][f"fprime0_n{n_}"] = str(fp0); print(f"f'(0) for n={n_}:", fp0)
# PPN bound: |u f'(u) / f(u)| = n u^n/(1+u^n) <= n
R("T1d_u_fprime_over_f_plus_n_un_over_1pun", sp.simplify(u * sp.diff(1 / (1 + u ** nn), u) * (1 + u ** nn) + nn * u ** nn / (1 + u ** nn)))

# ---------- T4 edge: static slaving has no mu_K ----------
# Static spherical v3s / ACT2 (HRE1 (c)): constraint for P from varying P: K P - a0 g/(a0+|g|) = 0 ; mu_K enters only N_dust = mu_K^2 h / K.
Kc, P_, a0, gg, muK, hh = sp.symbols("K P a0 g mu_K h", positive=True)
eqP = Kc * P_ - a0 * gg / (a0 + gg)
R("T4_dEqP_dmuK", sp.diff(eqP, muK))
Psol = sp.solve(eqP, P_)[0]; OUT["statements"]["T4_P_static"] = str(Psol)
print("static P =", Psol, "; vanishes only at g = 0 (a0 > 0)")
R("T4_P_at_g0", Psol.subs(gg, 0))

OUT["seconds"] = round(time.time() - T0, 2)
json.dump(OUT, open(sys.argv[1], "w"), indent=1); print("seconds", OUT["seconds"])
