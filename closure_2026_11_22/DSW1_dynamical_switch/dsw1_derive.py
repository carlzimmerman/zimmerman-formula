"""DSW1 symbolic derivations (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt).
D1 / D2: energy, momentum and Noether-N identities (1+1D, off shell) for the order-parameter classes C1E / C1D
(arbitrary mu_K^2(sigma), coupling g f(sigma) M(h, P, phi_x)); D2' (i) parity lemma NG-P on the exactly periodic harmonic
flow (M2: free streaming); D3(d) critical-bubble algebra NG-E (ii) (M1: w -> -w); D3(e) the stream-number functional C3
(force supported on J = 0); C2 identity J = rho0/rho; C1L kick-term energy sign; E: marginal cost of held charge
psi_A = Int A dr. M4: explicit gate Theta(t - t_k) in mu_K -> energy residual != 0.
Usage: nice -n 19 python3 -I -B dsw1_derive.py OUT.json [MUTATE]
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json, time
import sympy as sp

T0 = time.time(); OUTF = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
res = {"lane": "DSW1", "criteria_sha256": open("FROZEN_SHA256.txt").read().split()[0], "mutate": MUT}
t, x, q = sp.symbols("t x q", real=True)
K, A_s, cs, g0, a0, tk = sp.symbols("K A c_s g a0 t_k", positive=True)
Mu2 = sp.Function("Mu2"); V = sp.Function("V"); f = sp.Function("f"); Mf = sp.Function("M"); W1 = sp.Function("W")

# ---------------- D1 / D2: 1+1D identities for C1E / C1D (M4 adds an explicit gate in time)
ph, Ph, Pp, sg, rb = [sp.Function(n)(t, x) for n in ("phi", "Phi", "P", "sigma", "rho_b")]
h = -(sp.diff(ph, t) + sp.diff(ph, x)**2 / 2 + Ph)
fl = [ph, Ph, Pp, sg]; ex = [rb]
n = len(fl)
qs = sp.symbols(f"q0:{n}"); qt = sp.symbols(f"qt0:{n}"); qx = sp.symbols(f"qx0:{n}"); es = sp.symbols("e0:1")
tt = sp.Symbol("tt")
gate = sp.Heaviside(tt - tk) if MUT else sp.Integer(0)
hs = -(qt[0] + qx[0]**2 / 2 + qs[1])                      # h built from symbols (phi_t, phi_x, Phi)
m1, m2, m3, m4, m5 = sp.symbols("m1:6", real=True)
Mpoly = m1 * hs + m2 * hs**2 + m3 * qs[2]**2 + m4 * qx[0]**2 + m5 * hs * qs[2]**2   # a generic local measure M(h, P, phi_x)
Lsym = (-qx[1]**2 / (2 * K) - es[0] * qs[1] + (Mu2(qs[3]) + gate) / (2 * K) * hs**2 + hs * qx[2] - W1(qs[2])
        + A_s / 2 * (qt[3]**2 - cs**2 * qx[3]**2) - V(qs[3]) - g0 * f(qs[3]) * Mpoly)
back = {qs[i]: fl[i] for i in range(n)}; back.update({qt[i]: sp.diff(fl[i], t) for i in range(n)})
back.update({qx[i]: sp.diff(fl[i], x) for i in range(n)}); back[es[0]] = rb; back[tt] = t
dLdqt = [sp.diff(Lsym, qt[i]).subs(back) for i in range(n)]; dLdqx = [sp.diff(Lsym, qx[i]).subs(back) for i in range(n)]
dLdq = [sp.diff(Lsym, qs[i]).subs(back) for i in range(n)]
ELq = [dLdq[i] - sp.diff(dLdqt[i], t) - sp.diff(dLdqx[i], x) for i in range(n)]
Lb = Lsym.subs(back)
e = sum(sp.diff(fl[i], t) * dLdqt[i] for i in range(n)) - Lb
S = sum(sp.diff(fl[i], t) * dLdqx[i] for i in range(n))
expl_t = sp.diff(Lsym, es[0]).subs(back) * sp.diff(rb, t) + sp.diff(Lsym, tt).subs(back)
ident_E = sp.simplify(sp.expand(sp.diff(e, t) + sp.diff(S, x) + expl_t + sum(sp.diff(fl[i], t) * ELq[i] for i in range(n))))
pi_ = sum(sp.diff(fl[i], x) * dLdqt[i] for i in range(n))
T = sum(sp.diff(fl[i], x) * dLdqx[i] for i in range(n)) - Lb
expl_x = sp.diff(Lsym, es[0]).subs(back) * sp.diff(rb, x)
ident_M = sp.simplify(sp.expand(sp.diff(pi_, t) + sp.diff(T, x) + expl_x + sum(sp.diff(fl[i], x) * ELq[i] for i in range(n))))
expl_t_clock = sp.simplify(sp.diff(Lsym, tt).subs(back))
P(f"D1 energy identity (off shell): d_t e + d_x S + dL/dt|explicit + Sum q_t EL_q = {ident_E}")
P(f"D1 momentum identity (off shell): d_t pi + d_x T + dL/dx|explicit + Sum q_x EL_q = {ident_M}")
P(f"D1/D2 explicit time dependence of the clock+sigma sector (baryon source rho_b aside): {expl_t_clock}"
  + ("   [M4: explicit gate -> energy NOT conserved]" if MUT else "   [autonomous: energy conserved by Noether]"))
# Noether N: L depends on phi only through (phi_t, phi_x) -> EL_phi = -(d_t N + d_x J), N = -dL/dphi_t
Nn = -dLdqt[0]; Jx = -dLdqx[0]
resN = sp.simplify(sp.expand(ELq[0] - sp.diff(Nn, t) - sp.diff(Jx, x)))
v = sp.diff(ph, x)
fluxcheck = sp.simplify(sp.expand(Jx - Nn * v))
P(f"D1 Noether: EL_phi - (d_t N + d_x J) = {resN}; N = {sp.simplify(Nn)}")
P(f"    flux J - N v = {fluxcheck}  (nonzero only through the explicit phi_x slot of M; 0 if M = M(h, P))")
res["D1"] = dict(energy_identity=str(ident_E), momentum_identity=str(ident_M), explicit_t=str(expl_t_clock),
                 energy_conserved=bool(ident_E == 0 and expl_t_clock == 0), momentum_conserved=bool(ident_M == 0),
                 noether_residual=str(resN), N=str(sp.simplify(Nn))[:300], flux_minus_Nv=str(fluxcheck)[:300])

# ---------------- D4(a) / D5: reductions
s0 = sp.Symbol("sigma_0"); hS, dP, Pv, Mv = sp.symbols("h divP Pv Mv")
mo2 = sp.Symbol("mu_out2", positive=True)
Lsig = Mu2(s0) / (2 * K) * hS**2 + hS * dP - W1(Pv) - V(s0) - g0 * f(s0) * Mv
Lad = mo2 / (2 * K) * hS**2 + hS * dP - W1(Pv)
d4 = sp.simplify(Lsig.subs({Mu2(s0): mo2, V(s0): 0, f(s0): 0}) - Lad)
sig_force = sp.diff(-V(sg) - g0 * f(sg) * Mv + Mu2(sg) / (2 * K) * hS**2, sg)
P(f"D4(a) at sigma = sigma_0 with Mu2(sigma_0) = mu_out^2, V(sigma_0) = 0, f(sigma_0) = 0: L - L_adopted = {d4}; "
  f"sigma_0 is an exact solution iff V'(s0) = f'(s0) = Mu2'(s0) = 0 (force on sigma: {sig_force})")
res["D4a"] = dict(difference=str(d4), identical=bool(d4 == 0))
s, yv, p = sp.symbols("s y p", positive=True)
roots = sp.solve(sp.Eq(s**2 + s * yv - yv, 0), s); pos = [r for r in roots if sp.simplify(r.subs(yv, 1)) > 0]
Wfun = lambda pp: -a0 * pp - a0**2 / K * sp.log(1 - K * pp / a0)
P(f"D5 inside a standing region (sigma = sigma_in constant, v = 0, M = 0 there): the static equations are ACT2's with "
  f"mu_in; balance s^2 + s y - y = 0, positive roots {pos} (lawS_unique)")
res["D5"] = dict(positive_roots=[str(r) for r in pos], unique=bool(len(pos) == 1))

# ---------------- D3(d): critical bubble NG-E (ii); M1 flips w
r, R, Ssurf, dV, gD = sp.symbols("r R S DeltaV gDf", positive=True)
w = sp.Function("w"); Mext = sp.Function("Mext")
sgn_w = -1 if MUT else 1
E_R = sp.Integral(4 * sp.pi * r**2 * (sgn_w * w(r) - dV - gD * Mext(r)), (r, 0, R)) + 4 * sp.pi * R**2 * Ssurf
E1 = sp.diff(E_R, R); E2 = sp.diff(E1, R)
dV_eq = sp.solve(sp.Eq(E1, 0), dV)[0]
E2_eq = sp.simplify(E2.subs(dV, dV_eq))
target = 4 * sp.pi * R**2 * (sgn_w * sp.diff(w(R), R) - gD * sp.diff(Mext(R), R)) - 8 * sp.pi * Ssurf
resB = sp.simplify(sp.expand(E2_eq - target))
P(f"D3(d) bubble: E(R) = Int_0^R 4 pi r^2 [{'-' if MUT else ''}w(r) - DeltaV - gDf Mext(r)] dr + 4 pi R^2 S")
P(f"    equilibrium DeltaV = {sp.simplify(dV_eq)}")
P(f"    E''(R) at equilibrium = {E2_eq};  minus [4 pi R^2 ({'-' if MUT else ''}w' - gDf Mext') - 8 pi S] = {resB}")
res["D3d"] = dict(equilibrium_DeltaV=str(sp.simplify(dV_eq)), E2_at_eq=str(E2_eq), residual=str(resB), sign_w=sgn_w)
# w(s) and its slope along the law profile (point-mass baryons y = 1/x^2; Plummer y = x/(x^2+b^2)^(3/2))
ws = -s - sp.log(1 - s)
dw_ds = sp.simplify(sp.diff(ws, s))
s_of_y = pos[0]; ds_dy = sp.simplify(sp.diff(s_of_y, yv))
xx_, b = sp.symbols("x b", positive=True)
dy_dx_pm = sp.diff(1 / xx_**2, xx_); dy_dx_pl = sp.simplify(sp.diff(xx_ / (xx_**2 + b**2)**sp.Rational(3, 2), xx_))
ds_dy_pos = bool(sp.simplify((yv + 2)**2 - yv * (yv + 4)) == 4)   # numerator y + 2 - sqrt(y(y+4)) > 0 since (y+2)^2 - y(y+4) = 4
P(f"    w(s) = -s - ln(1-s): w'(s) = {dw_ds} > 0; ds/dy = {ds_dy} (positive: {ds_dy_pos}); dy/dx point mass = {dy_dx_pm} < 0; "
  f"Plummer dy/dx = {sp.factor(dy_dx_pl)} (< 0 iff x > b/sqrt 2)")
P(f"    -> along the law profile w_sw(x) falls outward wherever y falls (all x for point-mass baryons): E'' < 0, the static "
  "held region is a critical bubble" + (" [M1: with w -> -w, E'' = -4 pi R^2 dw/dR - 8 pi S > 0 at S = 0: stable]" if MUT else ""))
res["D3d"].update(dw_ds=str(dw_ds), ds_dy=str(ds_dy), ds_dy_positive=bool(ds_dy_pos), dy_dx_point=str(dy_dx_pm), dy_dx_plummer=str(sp.factor(dy_dx_pl)))
# D4(b): equilibrium needs DeltaV = w(R) + 2S/R + gDf Mext(R); with Mext(R) = 0 at the edge (location lemma) DeltaV > 0
P("D4(b) with Mext = 0 at the edge: DeltaV = w(R) + 2S/R > 0, so V(sigma_in) < V(sigma_0) at zero charge: sigma_in is the "
  "lower vacuum wherever nothing crossed; any held region larger than the critical one grows into n = 0 regions")

# ---------------- E: marginal cost of held charge at r0 (NG-L latent mismatch)
Qf = sp.Function("Q"); eps, r0 = sp.symbols("epsilon r_0", positive=True)
Wp_ = sp.Function("Wp")
integrand = 4 * sp.pi * r**2 * W1((Qf(r) + eps) / (4 * sp.pi * r**2))       # for r > r0 the added charge eps sits inside r
dint = sp.simplify(sp.diff(integrand, eps).subs(eps, 0))
P(f"E marginal cost: d/deps [4 pi r^2 W((Q + eps)/(4 pi r^2))] at eps = 0 = {dint}  (= W'(P(r)) = A(r) for r > r0), so "
  f"dE_held/dQ(r0) = Int_r0^R A dr = psi_A(r0)")
Wpp = sp.simplify(sp.diff(Wfun(p), p)); invA = sp.simplify(Wpp.subs(p, a0 * s / K))
P(f"    W'(p) = {Wpp}; at K p = a0 s: A = {invA}")
res["E"] = dict(integrand_derivative=str(dint), A_of_s=str(invA))

# ---------------- D2'(i): parity lemma NG-P (harmonic, exactly periodic) ; M2: free streaming
bq = sp.Symbol("beta", positive=True)
v0 = -bq * sp.sin(q)
if not MUT:
    X = q * sp.cos(t) + v0 * sp.sin(t)
else:
    X = q + v0 * t
J = sp.diff(X, q); Vel = sp.diff(X, t)
per_x = sp.simplify(X.subs(t, t + 2 * sp.pi) - X); per_v = sp.simplify(Vel.subs(t, t + 2 * sp.pi) - Vel)
per_J = sp.simplify(J.subs(t, t + 2 * sp.pi) - J)
jets_equal = all(sp.simplify(sp.diff(X, q, m).subs(t, t + 2 * sp.pi) - sp.diff(X, q, m)) == 0 for m in range(0, 5))
# count zeros of J over one period at fixed q (numeric q = 0.3, beta = 2)
import numpy as np
Jn = sp.lambdify((t,), J.subs({q: 0.3, bq: 2.0}), "numpy")
tg = np.linspace(0.0, 2 * np.pi, 200001); Jv = Jn(tg)
zeros_per_period = int(np.sum(np.sign(Jv[1:]) != np.sign(Jv[:-1])))
P(f"D2'(i) {'M2 free streaming x = q + v0 t' if MUT else 'harmonic flow x = q cos t + v0(q) sin t'}, v0 = -beta sin q: "
  f"x(t+2pi)-x = {per_x}, v(t+2pi)-v = {per_v}, J(t+2pi)-J = {per_J}; label jets (orders 0-4) equal after 2 pi: {jets_equal}; "
  f"sign changes of J over [0, 2pi] at q = 0.3, beta = 2: {zeros_per_period}")
ngp = bool(jets_equal and per_v == 0 and zeros_per_period == 2)
P(f"    -> NG-P {'HOLDS' if ngp else 'construction FAILS'}: "
  + ("the element has the same instantaneous local jet at t and t + 2 pi while n grows by 2, so no function of the jet "
     "equals Theta(n - k), k >= 2" if ngp else "no pair of instants with equal jets and different n"))
res["NGP"] = dict(per_x=str(per_x), per_v=str(per_v), per_J=str(per_J), jets_equal=bool(jets_equal),
                  zeros_per_period=zeros_per_period, holds=ngp)

# ---------------- D3(e): C3 stream-number functional, 1D: L_s = |x_q| F(sigma(x(q)))
xq = sp.Function("x")(t, q); Fs = sp.Function("F"); sx = sp.Function("sigmaX")
Ls = sp.Abs(sp.diff(xq, q)) * Fs(sx(xq))
u = sp.Symbol("u", real=True)
dAbs = sp.diff(sp.Abs(u), u); d2Abs = sp.diff(sp.sign(u), u)
# EL_x = dL/dx - d/dq dL/dx_q ; with |u|' = sign(u), sign'(u) = 2 delta(u)
xqq = sp.Symbol("x_qq"); xqs = sp.Symbol("x_q", real=True); Fp = sp.Symbol("Fprime_sigx")
EL_C3 = sp.Abs(xqs) * Fp - (sp.sign(xqs) * Fp * xqs + 2 * sp.DiracDelta(xqs) * xqq * sp.Symbol("F"))
EL_C3s = sp.simplify(EL_C3.subs(sp.Abs(xqs), sp.sign(xqs) * xqs))
P(f"D3(e) C3 1D: d|u|/du = {dAbs}, d sign(u)/du = {d2Abs}; EL_x = |x_q| F' sigma_x - d_q[sign(x_q) F] = {EL_C3s}")
P("    -> on single-stream ground (x_q != 0) the term exerts no force (it equals Int F(sigma(x)) dx, map-independent: D4); "
  "all its force sits on the caustic set x_q = 0, which carries zero mass: an impulsive force on a null set (not well posed)")
res["D3e"] = dict(dAbs=str(dAbs), dsign=str(d2Abs), EL=str(EL_C3s), force_only_on_caustic=bool(sp.simplify(EL_C3s.subs(sp.DiracDelta(xqs), 0)) == 0))

# ---------------- C2 identity: 1D mass conservation rho x_q = rho0 -> mu(J) is mu(rho0/rho)
rho0, rho = sp.symbols("rho0 rho", positive=True)
P(f"C2: J = x_q = rho0/rho (mass per label fixed), so mu_K(J) = mu_K(rho0/rho): an own-density key (R33); a step of mu_K at J = 0 "
  f"is ACT2 (V) (impulsive memory force); sign J = (-1)^n gives only the parity (NG-P)")
# ---------------- C1L kick term: L += rho0 f(sigma) U(theta), U = (theta + th_c)^2 for theta < -th_c, 0 otherwise
th, thc = sp.symbols("theta theta_c", real=True)
Uq = (th + thc)**2
econtrib = sp.factor(th * sp.diff(Uq, th) - Uq)
P(f"C1L kick term energy density (theta U' - U) on theta < -theta_c: {econtrib} > 0 (both factors negative): bounded below for f >= 0; "
  f"zero on FRW (theta = 3H > 0) and on static ground (theta = 0)")
res["C1L"] = dict(energy_density=str(econtrib))
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUTF, "w"), indent=1, default=str)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
