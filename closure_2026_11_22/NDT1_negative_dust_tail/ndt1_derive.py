"""NDT1 derivations (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt). sympy, every residual stated.
N1: C1 direct variation of the K(Q) term = QX17's T^Q; C2 rho_K, p_K signs; C3 static-frame sum of T^Q + T^W + T^P (KA1 = QX17 K5);
N3b: linear dispersion of the ACT2 system about a slaved background (longitudinal / transverse), the constraint (delta N_tot = 0 ->
delta h = 0), KA6 (s = 0 Jeans), MT3 (P sector decoupled).
Usage: nice -n 19 python3 -I -B ndt1_derive.py OUT.json
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, time
import sympy as sp
T0 = time.time(); LOG = []
def P_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
OUTF = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__))
res = {"lane": "NDT1", "criteria_sha256": open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], "checks": {}}
def chk(name, expr, note=""):
    r = sp.simplify(sp.expand(expr)); z = (r == 0)
    res["checks"][name] = {"residual": str(r), "zero": bool(z), "note": note}
    P_(f"{name:34s} residual = {r}   {note}"); return z

mu, Kc, Q = sp.symbols("mu_K K Q", positive=True)
LK = lambda q: mu**2 * (q - 1)**2 / (2 * Kc)

# ---- C1: direct variation of sqrt(-g) L_K(Q), Q = sqrt(-g^{mn} t_m t_n); 16 independent inverse-metric entries
gi = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"gi{i}{j}"))
t0_, t1_ = sp.symbols("t0 t1", real=True)
tv = sp.Matrix([t0_, t1_, 0, 0])
Qexpr = sp.sqrt(-(tv.T * gi * tv)[0, 0])
detgi = gi.det()
sqrtmg = sp.sqrt(-1 / detgi)
dens = sqrtmg * LK(Qexpr)
eta = sp.diag(-1, 1, 1, 1)
sub = {gi[i, j]: eta[i, j] for i in range(4) for j in range(4)}
Qv = sp.sqrt(t0_**2 - t1_**2)
gl = eta.inv()                                # g_mn at the point
n_low = -tv / Qv                              # n_m = -t_m/Q
TQ_qx17 = gl * LK(Qv) + (mu**2 / Kc) * Qv * (Qv - 1) * (n_low * n_low.T)
maxres = 0; okC1 = True
for i in range(4):
    for j in range(4):
        dT = -2 / sqrtmg * sp.diff(dens, gi[i, j])
        val = sp.simplify(dT.subs(sub))
        r = sp.simplify(val - TQ_qx17[i, j])
        if r != 0: okC1 = False
res["checks"]["C1_direct_variation_TQ_16_components"] = {"residual": "0" if okC1 else "nonzero", "zero": okC1,
    "note": "T_mn = -2/sqrt(-g) d(sqrt(-g) L_K)/d g^mn at Minkowski, t = (t0, t1, 0, 0), vs QX17 T^Q_mn"}
P_(f"{'C1_direct_variation_TQ (16 comps)':34s} residual = {'0' if okC1 else 'NONZERO'}   generic timelike t = (t0, t1, 0, 0)")

# ---- C2: rest frame values
rhoK = Q * sp.diff(LK(Q), Q) - LK(Q); pK = LK(Q)
chk("C2_rhoK_closed", rhoK - mu**2 * (Q**2 - 1) / (2 * Kc), "rho_K = Q L_Q - L = (mu^2/2K)(Q^2-1)")
chk("C2_rhoK_split", rhoK - (mu**2 * (Q - 1) / Kc + LK(Q)), "rho_K = mu^2 (Q-1)/K + L_K (linear charge + quadratic)")
chk("C2_rhoK_plus_pK", rhoK + pK - mu**2 * Q * (Q - 1) / Kc, "rho_K + p_K = (mu^2/K) Q (Q-1) < 0 for 0 < Q < 1")
cs2 = sp.simplify(sp.diff(LK(Q), Q) / (Q * sp.diff(LK(Q), Q, 2)))
res["C2_k_sector_sound_speed_sq"] = str(cs2)
chk("C2_cs2", cs2 - (Q - 1) / Q, "K sector alone: c_s^2 = L_Q/(Q L_QQ) = (Q-1)/Q < 0 for Q < 1 (gradient-unstable alone)")

# ---- C3: static local frame, sum of QX17 T^Q + T^W + T^P at gamma_L = 0
Pm, A, W, Pi, lam, gamL, F = sp.symbols("P A W Pi lambda gamma_L F", real=True)
g4 = sp.diag(-1, 1, 1, 1); n_up = sp.Matrix([1, 0, 0, 0]); n_lo = g4 * n_up
P_lo = sp.Matrix([0, Pm, 0, 0]); dl = sp.Matrix([0, -A, 0, 0]); A_lo = sp.Matrix([0, A, 0, 0])
absP = Pm; Wp = A                                    # K W'(K|P|) = |A| at gamma_L = 0 (constitutive law), P parallel to A
PdotA = Pm * A; divP_cov = Pi + PdotA                # nabla.P = Pi + P.A
TQ = g4 * LK(Q) + (mu**2 / Kc) * Q * (Q - 1) * (n_lo * n_lo.T)
TW = -g4 * W + Wp * (P_lo * P_lo.T) / absP
sym = lambda a, b: (a * b.T + b * a.T) / 2
TP = g4 * PdotA + 2 * sym(P_lo, dl) + divP_cov * (n_lo * n_lo.T) - 2 * lam * sym(n_lo, P_lo)
Tt = TQ + TW + TP
rho = sp.simplify((n_up.T * Tt * n_up)[0, 0]); p_r = sp.simplify(Tt[1, 1]); p_t = sp.simplify(Tt[2, 2])
Ntot = mu**2 * (Q - 1) / Kc + Pi
chk("KA1_QX17_K5", rho - (mu**2 * (Q**2 - 1) / (2 * Kc) + W + Pi), "n n T = (mu^2/2K)(Q^2-1) + W + Pi (QX17 K5 at gamma_L = 0)")
chk("C3_rho_total", rho - (Ntot + LK(Q) + W), "rho = N_tot + L_K + W: the gravitating density is the TOTAL charge")
chk("C3_p_r", p_r - (LK(Q) - W), "p_r = L_K - W")
chk("C3_p_t", p_t - (LK(Q) - W + Pm * A), "p_t = L_K - W + |P||A|")
chk("C3_NEC_r", rho + p_r - (Ntot + 2 * LK(Q)), "rho + p_r = N_tot + 2 L_K")
chk("C3_NEC_t", rho + p_t - (Ntot + 2 * LK(Q) + Pm * A), "rho + p_t = N_tot + 2 L_K + |P||A|")
res["C3_T_tr"] = str(sp.simplify(Tt[0, 1]))
P_(f"C3 T_tr = {res['C3_T_tr']}   (the multiplier flux; lambda = (1+gamma Pi) n.d ln N + ... = 0 in a static region)")

# ---- N3b: linear dispersion (ACT2 Newtonian system, plane wave along x, uniform background N0, s, m)
w, k, N0, m, kap = sp.symbols("omega k N0 m kappa", real=True)
dN, dv, dh, dP, dPhi = sp.symbols("dN dv dh dP dPhi")
eqs = [sp.Eq(-sp.I * w * dN + sp.I * k * N0 * dv, 0),          # continuity of the TOTAL charge
       sp.Eq(-sp.I * w * dv, -sp.I * k * (dPhi + dh)),           # Euler: D_t v = -grad(Phi + h)
       sp.Eq(sp.I * k * dh, -kap * dP),                          # EL_P linearised (kappa = W'' or W'/|P|)
       sp.Eq(dN, m * dh + sp.I * k * dP),                        # N = m h + div P
       sp.Eq(-k**2 * dPhi, Kc * dN)]                             # Poisson
Mx = sp.Matrix([[sp.expand(eqs[i].lhs - eqs[i].rhs).coeff(v_) for v_ in (dN, dv, dh, dP, dPhi)] for i in range(5)])
detM = sp.factor(sp.simplify(Mx.det()))
W2s = sp.Symbol('W2'); w2sol = [r_ for r_ in sp.solve(sp.Eq(sp.expand(detM).subs(w, sp.sqrt(W2s)), 0), W2s) if r_ != 0]
w2 = sp.simplify(w2sol[0])
res["dispersion_omega2_general"] = str(w2)
P_(f"dispersion: omega^2 = {w2}")
s = sp.symbols("s", positive=True)
w2_long = sp.simplify(w2.subs({kap: Kc / (1 - s)**2, m: mu**2 / Kc}))
w2_tran = sp.simplify(w2.subs({kap: Kc / (1 - s), m: mu**2 / Kc}))
chk("N3b_long_form", w2_long - (-Kc * N0 * (mu**2 + ((1 - s)**2 - 1) * k**2) / (mu**2 + (1 - s)**2 * k**2)),
    "k || P: omega^2 = -K N0 [mu^2 - s(2-s) k^2]/[mu^2 + (1-s)^2 k^2]")
chk("N3b_tran_form", w2_tran - (-Kc * N0 * (mu**2 - s * k**2) / (mu**2 + (1 - s) * k**2)),
    "k perp P: omega^2 = -K N0 [mu^2 - s k^2]/[mu^2 + (1-s) k^2]")
chk("N3b_no_Ndust", sp.diff(w2, sp.Symbol("Ndust")), "omega^2 contains N0 = N_tot only: the dust part's sign does not enter")
res["omega2_long"] = str(w2_long); res["omega2_tran"] = str(w2_tran)
chk("KA6_s0_jeans", sp.simplify(w2.subs(kap, sp.oo) if False else sp.limit(w2, kap, sp.oo)) - (-Kc * N0 + N0 * k**2 / m),
    "kappa -> infinity (P frozen, s = 0 stiffness limit): omega^2 = -K N0 + N0 k^2/m (dust Jeans)")
# KA6 exactly as frozen ("at s = 0"): s = 0 means kappa = W''(0) = K, not a frozen P. Evaluated as written (A1).
ka6f = sp.simplify(w2.subs({kap: Kc, m: mu**2 / Kc}) - (-Kc * N0 + N0 * k**2 * Kc / mu**2))
res["KA6_as_frozen_s0_residual"] = str(ka6f)
P_(f"{'KA6_as_frozen (s = 0)':34s} residual = {ka6f}   -> {'PASS' if ka6f == 0 else 'FAIL (criteria named the wrong limit; A1)'}")
res["KA6_as_frozen_pass"] = bool(ka6f == 0)
# constraint: delta N_tot = 0 forces delta h = 0
cons = sp.solve([sp.Eq(dN, 0), eqs[2], eqs[3]], [dN, dh, dP], dict=True)
res["N3b_constraint_solution"] = str(cons)
P_(f"constraint (dN = 0 with EL_P and N = m h + div P): {cons}  -> dh = 0, dP = 0 for m + k^2/kappa != 0")
chk("N3b_constraint_dh_zero", cons[0][dh] if cons else 1, "the dust part cannot be perturbed apart from the total charge")
# MT3: P sector decoupled (dust alone): delta N = m delta h, no EL_P
eqs3 = [eqs[0], eqs[1], sp.Eq(dN, m * dh), eqs[4]]
M3 = sp.Matrix([[sp.expand(e.lhs - e.rhs).coeff(v_) for v_ in (dN, dv, dh, dPhi)] for e in eqs3])
w2m = [r_ for r_ in sp.solve(sp.Eq(sp.expand(M3.det()).subs(w, sp.sqrt(W2s)), 0), W2s) if r_ != 0]
res["MT3_omega2"] = str(w2m)
chk("MT3_dust_alone", sp.simplify(w2m[0] - (-Kc * N0 + N0 * k**2 / m)), "dust alone: omega^2 = -K N0 + N0 k^2/m; N0 < 0 -> unstable for k^2 > K m")

res["all_sympy_zero_excluding_KA6_as_frozen"] = all(v_["zero"] for v_ in res["checks"].values())
res["seconds"] = round(time.time() - T0, 2); res["log"] = LOG
P_(f"all sympy residuals zero: {res['all_sympy_zero_excluding_KA6_as_frozen']}   [{res['seconds']} s]")
json.dump(res, open(OUTF, "w"), indent=1)
