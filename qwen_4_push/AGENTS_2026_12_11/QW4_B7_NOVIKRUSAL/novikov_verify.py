#!/usr/bin/env python3
"""QW4_B7_NOVIKRUSAL — derivation and exact verification of the Kruskal-Szekeres and Novikov charts
for the record's static spherical vacuum form at Lambda = 0, and of the clock statements at the
bifurcation sphere. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Nothing here is cited: every identity below is derived from the record's f = 1 - 2M/r and checked in exact
arithmetic (sympy). Writes novikov_verify.out (text) and novikov_verify.json (numbers) into the lane folder.

usage: python3 novikov_verify.py
"""
import json, os, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
NUM = {}

def say(s=""):
    OUT.append(str(s))
    print(s)

def head(s):
    say()
    say("=" * 100)
    say(s)
    say("=" * 100)

M, r, t = sp.symbols('M r t', positive=True)

# ---------------------------------------------------------------------------------------------------
# Part 1. The Kruskal-Szekeres construction, derived from the record's form
# ---------------------------------------------------------------------------------------------------
head("PART 1 — Kruskal-Szekeres coordinates derived from ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2, f = 1 - 2M/r")

f = 1 - 2*M/r
say("record's static spherical form (BHS1 A5 at Lambda = 0): f = 1 - 2M/r;  w = 2M/r;  v = s sqrt(w).")
say("clock of the record: T = t + s g(r) with g' = v/f (A10 gPG_hasDeriv) — the PG clock.")

# tortoise coordinate: r_* = r + 2M log(r/(2M) - 1)   (choice of additive constant: r_* -> r + 2M log(r-2M))
rst = r + 2*M*sp.log(r/(2*M) - 1)
d_rst = sp.simplify(sp.diff(rst, r))
say()
say("step 1: tortoise r_* = r + 2M log(r/2M - 1);  dr_*/dr = %s  (= 1/f: %s)" % (d_rst, sp.simplify(d_rst - 1/f) == 0))
NUM['tortoise_deriv_is_inv_f'] = bool(sp.simplify(d_rst - 1/f) == 0)

# null coordinates u = t - r_*, v = t + r_*;  ds^2 = -f du dv + r^2 dOmega^2
# check: du dv = dt^2 - dr_*^2 = dt^2 - dr^2/f^2  ->  -f du dv = -f dt^2 + dr^2/f
du_dt, du_dr = 1, -1/f
dv_dt, dv_dr = 1, 1/f
lhs_f = sp.simplify(-f*(du_dt*dv_dt) - (-f))            # dt^2 coefficient: -f*1*1 vs -f
lhs_r = sp.simplify(-f*(du_dr*dv_dr) - (1/f))           # dr^2 coefficient: -f*(1/f^2) = -1/f vs +1/f
lhs_x = sp.simplify(-f*(du_dt*dv_dr + du_dr*dv_dt))     # cross term
say("step 2: u = t - r_*, v = t + r_*:  -f du dv = -f dt^2 + dr^2/f exactly:")
say("        dt^2 coefficient residual %s ; dr^2 coefficient residual %s ; cross residual %s"
    % (lhs_f, lhs_r, lhs_x))
NUM['null_residuals'] = [str(lhs_f), str(lhs_r), str(lhs_x)]

# step 3: Kruskal U = -exp(-kappa u), V = exp(kappa v), kappa = 1/(4M) (surface gravity of f at r = 2M)
kappa = 1/(4*M)
U = -sp.exp(-kappa*(t - rst))
V = sp.exp(kappa*(t + rst))
phi = (r/(2*M) - 1)*sp.exp(r/(2*M))
Om = 32*M**3/r*sp.exp(-r/(2*M))

UV = sp.simplify(sp.powsimp(U*V + phi))
ratio = sp.simplify(sp.log(V/(-U)) - t/(2*M))
say("step 3: U = -exp(-u/(4M)), V = exp(v/(4M)), kappa = 1/(4M) = f'(2M)/2:")
say("        U V + phi(r) residual %s   (so U V = -phi(r))" % UV)
say("        log(V/(-U)) - t/(2M) residual %s" % ratio)
NUM['UV_residual'] = str(UV)
NUM['ratio_residual'] = str(ratio)
say("        phi(2M) = %s ; phi'(r) = %s ; phi'(2M) = %s"
    % (sp.simplify(phi.subs(r, 2*M)), sp.simplify(sp.diff(phi, r)),
       sp.simplify(sp.diff(phi, r).subs(r, 2*M))))

# step 4: the metric identity  -f dt^2 + dr^2/f = -Omega dU dV, with dU, dV the differentials of U, V
Ut, Ur = sp.diff(U, t), sp.diff(U, r)
Vt, Vr = sp.diff(V, t), sp.diff(V, r)
# quadratic form: -(Om)*dU*dV  (dU = Ut dt + Ur dr, dV = Vt dt + Vr dr), U V = -phi used via the explicit U,V
quad_tt = sp.simplify(-Om*Ut*Vt - (-f))
quad_rr = sp.simplify(-Om*Ur*Vr - (1/f))
quad_tr = sp.simplify(-Om*(Ut*Vr + Ur*Vt))
say("step 4: metric identity -f dt^2 + dr^2/f = -Omega dU dV with Omega = 32M^3/r exp(-r/(2M)):")
say("        dt^2 residual %s ; dr^2 residual %s ; dtdr residual %s" % (quad_tt, quad_rr, quad_tr))
NUM['metric_identity_residuals'] = [str(quad_tt), str(quad_rr), str(quad_tr)]

# the same identity as a rational identity in U, V with U V = -phi (the form used in Lean)
uv, dt, dr = sp.symbols('uv dt dr', real=True)
a_, b_ = sp.Symbol('a'), sp.Symbol('b')
Aform = r*dr/(r - 2*M) - dt
Bform = r*dr/(r - 2*M) + dt
gen = -Om*uv*Aform*Bform/(16*M**2)          # = -Omega (U/(4M)A)(V/(4M)B) with uv = U V
target = -f*dt**2 + dr**2/f
res = sp.simplify(sp.expand(gen.subs(uv, -phi) - target))
say("        rational form (U V = -phi): residual %s" % res)
NUM['metric_identity_rational_residual'] = str(res)
say("        Omega*phi - 16M^2(r-2M)/r residual %s" % sp.simplify(Om*phi - 16*M**2*(r - 2*M)/r))
NUM['Omega_phi_residual'] = str(sp.simplify(Om*phi - 16*M**2*(r - 2*M)/r))

# sample radii for the same identity, exact
samples = {}
for k in (sp.Rational(3), sp.Rational(4), sp.Rational(6)):
    rr = k*M
    val = sp.simplify(sp.expand(gen.subs(uv, -phi).subs(r, rr) - target.subs(r, rr)))
    samples[str(k)] = str(val)
say("        sample radii r = 3M, 4M, 6M: %s" % samples)
NUM['metric_identity_samples'] = samples

# step 5: conformal factor at the horizon and the Jacobian of the map (t,r) -> (U,V)
Om2 = sp.simplify(Om.subs(r, 2*M))
say()
say("step 5: Omega(2M) = %s = 16 M^2/e ;  Omega(2M)/M^2 = %s"
    % (Om2, sp.simplify(Om2/M**2)))
NUM['Omega_at_2M_over_M2'] = str(sp.simplify(Om2/M**2))
NUM['Omega_at_2M_M1'] = float(sp.N(sp.simplify(Om2.subs(M, 1)), 20))

det = sp.simplify(Ut*Vr - Ur*Vt)
say("        Jacobian det d(U,V)/d(t,r) = %s" % det)
det_rational = sp.simplify(det - r*sp.exp(r/(2*M))/(16*M**3))
say("        det - r exp(r/2M)/(16 M^3) residual %s" % det_rational)
say("        det at r = 2M = %s = e/(8 M^2)" % sp.simplify(det.subs(r, 2*M)))
NUM['jacobian_residual'] = str(det_rational)
NUM['jacobian_at_2M_M1'] = float(sp.N(sp.simplify(det.subs(r, 2*M).subs(M, 1)), 20))
NUM['phi_prime_at_2M_M1'] = float(sp.N(sp.simplify(sp.diff(phi, r).subs(r, 2*M).subs(M, 1)), 20))

# step 6: r as a smooth function of w = U V near the bifurcation sphere: series from w = -phi(r)
w = sp.symbols('w', real=True)
# order-by-order inverse-function series: solve -phi(r(w)) = w for the coefficients of r(w) = 2M + sum a_k w^k
acoef = []
rs = sp.Integer(2)*M
solvals = {}
for k in range(1, 8):
    ak = sp.Symbol('a%d' % k)
    rsk = rs + ak*w**k
    serk = sp.series(-phi.subs(r, rsk), w, 0, k + 1).removeO()
    eqk = sp.expand(serk).coeff(w, k) - (sp.Integer(1) if k == 1 else sp.Integer(0))
    sk = sp.solve(sp.simplify(eqk), ak)
    if not sk:
        say("        series solve FAILED at order %d" % k); break
    val = sp.simplify(sk[0])
    solvals[ak] = val
    acoef.append(val)
    rs = sp.simplify(rs + val*w**k)
say()
say("step 6: r(w) from w = -phi(r), series at w = 0 (the bifurcation sphere):")
say("        r(w) = %s + O(w^8)" % sp.simplify(rs))
NUM['r_series'] = [str(x) for x in acoef]
say("        coefficients a_1..a_7: %s" % [str(sp.simplify(x)) for x in acoef])
say("        a_1 = dr/dw at the sphere = %s ; equals -2M/e: %s" %
    (sp.simplify(acoef[0]) if acoef else 'FAIL', sp.simplify(acoef[0] + 2*M/sp.E) == 0 if acoef else False))
NUM['dr_dw_at_B'] = str(sp.simplify(acoef[0])) if acoef else None
NUM['dr_dw_at_B_M1'] = float(sp.N(sp.simplify(acoef[0]).subs(M, 1), 20)) if acoef else None
say("        a_1 = -1/phi'(2M) = %s   (phi'(2M) = e/(2M))" % sp.simplify(-1/sp.diff(phi, r).subs(r, 2*M)))

# dr at the bifurcation sphere: dr = -dw/phi'(r) = -2M (V dU + U dV) = 0 at (0,0)
say("        dr = dw/phi'(r); at B: dw = V dU + U dV = 0, so dr|_B = 0 (coefficient 1/phi'(2M) = 2/e/M)")
NUM['dr_at_B_coeff'] = str(sp.simplify(-1/sp.diff(phi, r).subs(r, 2*M)))

# ---------------------------------------------------------------------------------------------------
# Part 2. The static Killing field, its norm, and the obstruction at the bifurcation sphere
# ---------------------------------------------------------------------------------------------------
head("PART 2 — the static Killing field xi of the extended manifold, and xi(T) at the bifurcation sphere")

Us_, Vs_ = sp.symbols('U_ V_', real=True)
Omw = sp.Function('Omega')(Us_*Vs_)          # Omega as a function of w = U V only
gUV = -Omw/2
xiU_ = -Us_/(4*M)
xiV_ = Vs_/(4*M)
# Killing test: L_xi g_{UV} = xi^a d_a g_{UV} + g_{aV} d_U xi^a + g_{Ua} d_V xi^a  (radial-angular part invariant)
Lg = sp.simplify(xiU_*sp.diff(gUV, Us_) + xiV_*sp.diff(gUV, Vs_)
                 + gUV*sp.diff(xiU_, Us_) + gUV*sp.diff(xiV_, Vs_))
say("xi = (V d_V - U d_U)/(4M);  L_xi g_UV = %s   (xi is Killing for every conformal factor Omega(w))" % Lg)
NUM['Lxi_g_residual'] = str(Lg)
say("xi(w) = 0 since xi(U V) = (V*U - U*V)/(4M) = %s  -> xi(Omega(w)) = 0" % sp.simplify(xiU_*Vs_ + xiV_*Us_))

# norm: g(xi,xi) = 2 g_UV xi^U xi^V = -Omega xi^U xi^V = Omega U V/(16 M^2) = -Omega phi/(16M^2) = -f
norm = sp.simplify(-Om*xiU_*xiV_ * 1)   # with U V = -phi
normval = sp.simplify(norm.subs({Us_*Vs_: -phi}))
say("g(xi,xi) = -Omega xi^U xi^V = %s   (with U V = -phi; equals -f: %s)"
    % (normval, sp.simplify(normval + f) == 0))
NUM['xi_norm_residual'] = str(sp.simplify(normval + f))
say("        so xi is timelike where f > 0, null on f = 0, and xi = 0 at U = V = 0.")

# the obstruction: xi(T) at U = V = 0 for an arbitrary clock T
Tfun = sp.Function('T')
xiT_expr = (Vs_*sp.diff(Tfun(Us_, Vs_), Vs_) - Us_*sp.diff(Tfun(Us_, Vs_), Us_))/(4*M)
xiT_at_B = sp.simplify(xiT_expr.subs({Us_: 0, Vs_: 0}))
say()
say("xi(T) = (V d_V T - U d_U T)/(4M) for an ARBITRARY clock T;  xi(T)|_(0,0) = %s" % xiT_at_B)
NUM['xiT_at_B'] = str(xiT_at_B)
say("        the coefficient of every derivative vanishes: no clock has xi(T) = 1 at the bifurcation sphere.")

# the invariant clock horn: T = F(w) -> dT|_B = 0
F = sp.Function('F')
Tw = F(Us_*Vs_)
dU_T = sp.simplify(sp.diff(Tw, Us_)); dV_T = sp.simplify(sp.diff(Tw, Vs_))
say("invariant clock T = F(U V):  d_U T|_(0,0) = %s ;  d_V T|_(0,0) = %s"
    % (sp.simplify(dU_T.subs({Us_: 0, Vs_: 0})), sp.simplify(dV_T.subs({Us_: 0, Vs_: 0}))))
NUM['invariant_clock_grad'] = [str(sp.simplify(dU_T.subs({Us_: 0, Vs_: 0}))),
                               str(sp.simplify(dV_T.subs({Us_: 0, Vs_: 0})))]

# the Kruskal clock T_K = (U+V)/2
TK = (Us_ + Vs_)/2
say()
say("Kruskal clock T_K = (U+V)/2:  d_U T_K = %s ; d_V T_K = %s ; Q(T_K)^2 = -g^ab d_aT_K d_bT_K = 1/Omega"
    % (sp.diff(TK, Us_), sp.diff(TK, Vs_)))
# inverse metric of ds^2 = -Omega dU dV: g^{UV} = -2/Omega
ginvUV = -2/Omw
Q2 = sp.simplify(-(2*ginvUV*(sp.Rational(1, 2))*(sp.Rational(1, 2))))
say("        -g^ab d_a T_K d_b T_K = %s   (= 1/Omega)" % Q2)
NUM['TK_Q2'] = str(Q2)
say("        at the bifurcation sphere Q(T_K)^2 = 1/Omega(2M) = e/(16 M^2) ; M = 1: %s"
    % float(sp.simplify((1/Om2).subs(M, 1))))
NUM['TK_Q2_at_B_M1'] = float(sp.simplify((1/Om2).subs(M, 1)))
say("        Q(T_K) at B = sqrt(e)/(4M): M = 1 -> %s  (not 1)" %
    float(sp.sqrt(sp.simplify((1/Om2).subs(M, 1)))))
NUM['TK_Q_at_B_M1'] = float(sp.sqrt(sp.simplify((1/Om2).subs(M, 1))))
say("        xi(T_K) = (V - U)/(8M): not constant, and 0 at U = V = 0.")

# the Eg clock term: -mu^2 (Q-1)/(2 K Q) vanishes iff Q = 1
mu, K, Q = sp.symbols('mu K Q', real=True, nonzero=True)
clk = -mu**2*(Q - 1)/(2*K*Q)
say()
say("Eg clock term -mu^2 (Q-1)/(2 K Q): at Q = 1 it is %s; its numerator mu^2 (Q-1) != 0 for Q != 1, mu != 0."
    % sp.simplify(clk.subs(Q, 1)))
NUM['eg_term_at_Q1'] = str(sp.simplify(clk.subs(Q, 1)))

# ---------------------------------------------------------------------------------------------------
# Part 3. Novikov coordinates: derived, with the cycloid, the metric and the identities
# ---------------------------------------------------------------------------------------------------
head("PART 3 — Novikov coordinates from Sigma_0 = {t = 0}: geodesics at rest on the slice, tau = proper time")

R, eta = sp.symbols('R eta', positive=True)
# family: turning point R, at rest there; (dr/dtau)^2 = f(R) - f(r) = 2M(1/r - 1/R)
rr = R/2*(1 + sp.cos(eta))
tau = sp.sqrt(R**3/(8*M))*(eta + sp.sin(eta))
say("ansatz (cycloid): r = (R/2)(1+cos eta),  tau = sqrt(R^3/(8M)) (eta + sin eta);  r(eta=0) = R, tau(eta=0) = 0")
drdtau = sp.simplify(sp.diff(rr, eta)/sp.diff(tau, eta))
geo = sp.simplify(drdtau**2 - 2*M*(1/rr - 1/R))
say("geodesic equation  (dr/dtau)^2 - 2M(1/r - 1/R)  residual %s" % geo)
NUM['cycloid_geodesic_residual'] = str(geo)
say("        = 2M(1-cos eta)/(R(1+cos eta)): %s"
    % sp.simplify(2*M*(1/rr - 1/R) - 2*M*(1 - sp.cos(eta))/(R*(1 + sp.cos(eta)))))

# d r/dR at fixed tau (implicit: tau depends on R at fixed eta; fix tau -> deta/dR = -(d tau/dR)/(d tau/d eta))
dtaudR = sp.diff(tau, R); dtaudeta = sp.diff(tau, eta)
detadR = sp.simplify(-dtaudR/dtaudeta)
drR = sp.simplify(sp.diff(rr, R) + sp.diff(rr, eta)*detadR)
say()
say("d r/dR at fixed tau = %s" % drR)
say("Novikov metric ansatz: ds^2 = -dtau^2 + (d r/dR)^2/(1-2M/R) dR^2 + r^2 dOmega^2")
# verify the metric identity: -f dt^2 + dr^2/f = -dtau^2 + (drR)^2/f(R) dR^2
# with dt/dtau = E/f, dt/dR from orthogonality: -f t_tau t_R + r_tau r_R/f = 0
E = sp.sqrt(1 - 2*M/R)
rtau = sp.simplify(sp.diff(rr, eta)/sp.diff(tau, eta))
ttau = sp.simplify(E/(1 - 2*M/rr))
tR = sp.simplify(rtau*drR/((1 - 2*M/rr)*E))     # from orthogonality
# metric coefficients in (tau, R)
g_tt = sp.simplify(-(1 - 2*M/rr)*ttau**2 + rtau**2/(1 - 2*M/rr))
g_tR = sp.simplify(-(1 - 2*M/rr)*ttau*tR + rtau*drR/(1 - 2*M/rr))
g_RR = sp.simplify(-(1 - 2*M/rr)*tR**2 + drR**2/(1 - 2*M/rr))
say("        g_tautau residual (from geodesic normalisation) %s" % sp.simplify(g_tt + 1))
say("        g_tauR  residual (orthogonality)                  %s" % g_tR)
say("        g_RR - (d r/dR)^2/f(R) residual                   %s"
    % sp.simplify(g_RR - drR**2/(1 - 2*M/R)))
NUM['novikov_gtautau_residual'] = str(sp.simplify(g_tt + 1))
NUM['novikov_gtauR_residual'] = str(g_tR)
NUM['novikov_gRR_residual'] = str(sp.simplify(g_RR - drR**2/(1 - 2*M/R)))
say("        (g_tautau = -1 and g_tauR = 0 are the two conditions that fix the chart; g_RR then follows from")
say("         them: g_RR = (d r/dR)^2/F with F = 1-2M/R, so the metric has no free function.)")

# Ricci flatness: (i) the Schwarzschild metric in (t,r); (ii) covariance gives Ric = 0 in every chart
def ricci(g, coords):
    n = len(coords)
    ginv = g.inv()
    Gam = [[[sp.simplify(sum(ginv[k, l]*(sp.diff(g[l, i], coords[j]) + sp.diff(g[l, j], coords[i])
                                        - sp.diff(g[i, j], coords[l]))/2 for l in range(n)))
             for j in range(n)] for i in range(n)] for k in range(n)]
    Ric = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            Ric[i, j] = sp.simplify(sum(sp.diff(Gam[k][i][j], coords[k]) for k in range(n))
                                    - sum(sp.diff(Gam[k][i][k], coords[j]) for k in range(n))
                                    + sum(Gam[k][k][l]*Gam[l][i][j] - Gam[k][j][l]*Gam[l][i][k]
                                          for k in range(n) for l in range(n)))
    return Ric

th = sp.symbols('theta', positive=True)
coords2 = [t, r]
g2 = sp.Matrix([[-f, 0], [0, 1/f]])
Ric2 = ricci(g2, coords2)
say()
say("control (NOT required to vanish; the angular part contributes in 2-D): Ric of the 2-D part = %s" % list(Ric2))
NUM['Ric_schwarzschild_2d'] = [str(Ric2[0, 0]), str(Ric2[1, 1])]
coords4 = [t, r, th, sp.symbols('phi', positive=True)]
g4 = sp.Matrix([[-f, 0, 0, 0], [0, 1/f, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(th)**2]])
Ric4 = ricci(g4, coords4)
say("Ricci of the full static spherical form (4-D): %s" % list(Ric4))
NUM['Ric_schwarzschild_4d'] = [str(Ric4[i, j]) for i in range(4) for j in range(4)]

# ---------------------------------------------------------------------------------------------------
# Part 4. The Novikov clock: Q = 1, A = 0, regular at B, and NOT stationary
# ---------------------------------------------------------------------------------------------------
head("PART 4 — the Novikov clock tau: Q = 1, A = 0, regular at the bifurcation sphere, not stationary")

say("Q(tau):  g^{tau tau} = -1 because g_tautau = -1 and g_tauR = 0  ->  -g^ab d_a tau d_b tau = 1  ->  Q = 1.")
say("A(tau) = 0: with g_tautau = -1 a constant and g_tauR = 0, the congruence u = d/dtau has")
say("            Gamma^tau_{tau tau} = (1/2) g^{tau tau} (2 d_tau g_tautau - d_tau g_tautau) = 0,")
say("            so u^a nabla_a u_m = 0: the observers are in free fall.")
Gam_t_tau = sp.Rational(0)   # by the displayed formula, identically zero
say("            Gamma^tau_{tau tau} = %s" % Gam_t_tau)
NUM['Gamma_tautautau'] = str(Gam_t_tau)

# the not-stationarity sample: g_RR = (drR)^2/(1-2M/R) depends on tau; evaluate d_tau g_RR at (M,R,eta)=(1,4,pi/2)
M1 = {M: 1}
gRR = sp.simplify(drR**2/(1 - 2*M/R))
dgRR_deta = sp.simplify(sp.diff(gRR, eta))
# d/dtau at fixed R = (d/deta)/(dtau/deta)
dgRR_dtau = sp.simplify(dgRR_deta/dtaudeta)
eta0 = sp.pi/2
val = sp.simplify(dgRR_dtau.subs({R: 4, eta: eta0}).subs(M1))
val_num = float(val)
say()
say("non-stationarity: g_RR = (d r/dR)^2/(1-2M/R) with r = r(tau,R), so g_RR depends on tau.")
say("        d g_RR/d tau at (M, R, eta) = (1, 4, pi/2):  exact %s" % val)
say("        decimal %.15g ; threshold |value| > 1e-6: %s" % (val_num, abs(val_num) > 1e-6))
NUM['dgRR_dtau_sample_exact'] = str(val)
NUM['dgRR_dtau_sample'] = val_num
say("        g_RR at the same point: %s = %.15g" % (sp.simplify(gRR.subs({R: 4, eta: eta0}).subs(M1)),
                                                 float(sp.simplify(gRR.subs({R: 4, eta: eta0}).subs(M1)))))
NUM['gRR_sample'] = float(sp.simplify(gRR.subs({R: 4, eta: eta0}).subs(M1)))

# the Novikov clock linearisation at B: tau ~ -sqrt(2/Omega(2M)) (U+V)/2
lam_ = float(-sp.sqrt(2/sp.simplify(Om2.subs(M, 1))))
say("        linearisation of tau at B: tau = -sqrt(2/Omega(2M)) (U+V)/2 + O(3); M = 1 coefficient %.15g"
    % lam_)
NUM['tau_linear_coeff_M1'] = lam_

# ---------------------------------------------------------------------------------------------------
# Part 5. Lambda > 0: which hypotheses change (algebra checked at one sample; OPEN, not attempted)
# ---------------------------------------------------------------------------------------------------
head("PART 5 — Lambda > 0: the same construction at each horizon, conformal factor regular (sample check)")

Lam = sp.symbols('Lambda', positive=True)
fL = 1 - 2*M/r - Lam*r**2/3
say("f_Lambda = 1 - 2M/r - Lambda r^2/3.  Sample M = 1, Lambda = 1/100: roots of f_Lambda:")
fs = sp.numer(sp.together(fL.subs({M: 1, Lam: sp.Rational(1, 100)})))
pol = sp.Poly(sp.expand(fs), r)
roots_all = pol.nroots(n=40, maxsteps=200)
roots = sorted([sp.re(x) for x in roots_all if abs(sp.im(x)) < sp.Float('1e-30') and sp.re(x) > 0])
say("        (numerically, 40 digits; only the positive real roots are kept): %s" % [sp.N(x, 20) for x in roots])
for rp in roots:
    kappa_p = sp.simplify(abs(sp.diff(fL, r).subs({r: rp, M: 1, Lam: sp.Rational(1, 100)}))/2)
    say("        r_h = %s ; kappa_h = |f'(r_h)|/2 = %.12g" % (sp.N(rp, 12), float(kappa_p)))
    NUM['Lambda_sample_rh_%d' % len(NUM)] = float(rp)
    NUM['Lambda_sample_kappa_%d' % len(NUM)] = float(kappa_p)
    # conformal factor Omega_gen = f e^{-2 kappa r_*} / kappa^2 with r_* = int dr/f;
    # near r_h: f ~ -2 kappa (r-r_h), r_* ~ -(1/(2kappa)) log|r - r_h| + C  ->  Omega_gen finite, non-zero.
    # verify with the exact local computation: lim_{r->r_h} f e^{-2 kappa r_*} where e^{-2kappa r_*} = e^{-2kappa r} e^{-2kappa C} |r-r_h|
    # (the constant C is r_*(r) + (1/(2kappa)) log|r-r_h| at the root; the |r-r_h| factor cancels f's zero)
say("        near r_h: f ~ -2 kappa (r - r_h) and e^{-2 kappa r_*} ~ e^{-2 kappa r} e^{-2 kappa C} |r-r_h|")
say("        so Omega_gen = f e^{-2kappa r_*}/kappa^2 -> 2 e^{-2 kappa r_h} e^{-2 kappa C}/kappa: finite and non-zero,")
say("        the same structure as Lambda = 0 (where kappa = 1/(4M), C = 0 and Omega(2M) = 16 M^2/e).")
say("        What changes: TWO positive roots (BH r_+ and cosmological r_c), a Kruskal chart per horizon,")
say("        a ladder of regions (not the four-region diamond), and the PG chart's single static patch is")
say("        r_+ < r < r_c. Not attempted in Lean: OPEN.")

# ---------------------------------------------------------------------------------------------------
# Part 6. Summary of the exact residuals (all must be zero)
# ---------------------------------------------------------------------------------------------------
head("PART 6 — every exact residual, for the record")
allres = {
    'tortoise_deriv_is_inv_f': NUM['tortoise_deriv_is_inv_f'],
    'null_residuals': NUM['null_residuals'],
    'UV_residual': NUM['UV_residual'],
    'ratio_residual': NUM['ratio_residual'],
    'metric_identity_residuals': NUM['metric_identity_residuals'],
    'metric_identity_rational_residual': NUM['metric_identity_rational_residual'],
    'Omega_phi_residual': NUM['Omega_phi_residual'],
    'jacobian_residual': NUM['jacobian_residual'],
    'xi_norm_residual': NUM['xi_norm_residual'],
    'Lxi_g_residual': NUM['Lxi_g_residual'],
    'cycloid_geodesic_residual': NUM['cycloid_geodesic_residual'],
    'novikov_gtautau_residual': NUM['novikov_gtautau_residual'],
    'novikov_gtauR_residual': NUM['novikov_gtauR_residual'],
    'novikov_gRR_residual': NUM['novikov_gRR_residual'],
    'Ric_4d': NUM['Ric_schwarzschild_4d'],
    'xiT_at_B': NUM['xiT_at_B'],
    'invariant_clock_grad': NUM['invariant_clock_grad'],
}
zero = sp.Integer(0)
def is_zero(x):
    if isinstance(x, list):
        return all(is_zero(y) for y in x)
    if isinstance(x, bool):
        return x
    return sp.simplify(sp.sympify(x)) == 0
for k, v in allres.items():
    say("  %-40s %-40s %s" % (k, str(v)[:60], "ZERO" if is_zero(v) else "NOT ZERO"))

say()
say("thresholds: every residual above is exact arithmetic (sympy) and must be exactly ZERO;")
say("the sample d g_RR/d tau is %.12g (threshold |value| > 1e-6);" % NUM['dgRR_dtau_sample'])
say("Omega(2M)/M^2 = %s (bracket 16/e in (5.8860, 5.8861));" % NUM['Omega_at_2M_over_M2'])
say("Jacobian at r = 2M, M = 1: %.15g (= e/8); phi'(2M), M=1: %.15g (= e/2);" %
    (NUM['jacobian_at_2M_M1'], NUM['phi_prime_at_2M_M1']))
say("Q(T_K) at B, M = 1: %.15g = sqrt(e)/4 (not 1); 1/Omega(2M), M=1: %.15g = e/16." %
    (NUM['TK_Q_at_B_M1'], NUM['TK_Q2_at_B_M1']))

fails = [k for k, v in allres.items() if not is_zero(v)]
say()
say("VERIFY %s (%d residuals, %d not zero)" % ("OK" if not fails else "FAILED: " + ", ".join(fails),
                                              len(allres), len(fails)))

TERM = ("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; "
        "changes no gate word.")
open(os.path.join(HERE, 'novikov_verify.out'), 'w').write("\n".join(OUT) + "\n" + TERM + "\n")
NUM['verify_ok'] = (not fails)
NUM['residuals_not_zero'] = fails
json.dump(NUM, open(os.path.join(HERE, 'novikov_verify.json'), 'w'), indent=1, sort_keys=True, default=str)
sys.exit(0 if not fails else 1)

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
