#!/usr/bin/env python3
"""NEON04 derive (sympy): KA1-KA3, lemma D1 (AEK1's frame on the linear web), the dust's principal symbol with the
relative-speed key, lemma S1 (settled cold part), the disformal alternative's zero point and stiffness.
Frozen criteria: CRITERIA.md (sha256 in CRITERIA_SHA256.txt).
Usage: python3 -I -B neon04_derive.py OUT.json > OUT.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import json, os, sys
import sympy as sp
from sympy.calculus.euler import euler_equations

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]
LOG, RES = [], {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def chk(name, expr, note=""):
    r = sp.simplify(expr); ok = (r == 0)
    RES[name] = dict(residual=str(r), ok=bool(ok), note=note)
    P(f"{name}: residual {r} -> {'PASS' if ok else 'FAIL'}  {note}")
    return ok
sha = open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]
P(f"NEON04 derive; criteria {sha[:12]}")

G, c, mu, h0, V = sp.symbols("G c mu h0 V", positive=True)
eps = sp.symbols("epsilon")
F = sp.Function("F")

# ---------------------------------------------------------------- KA3: p(h, x) to second order
phit, gx, gy, gz, wx, wy, wz, ph = sp.symbols("phi_t g_x g_y g_z w_x w_y w_z Phi1", real=True)
x0 = V**2 / (2 * c**2)
dh = -(eps * phit + eps * V * gx + eps**2 * (gx**2 + gy**2 + gz**2) / 2 + eps * ph) / c**2   # h - h0
dX = (2 * eps * V * (gx - wx) + eps**2 * ((gx - wx)**2 + (gy - wy)**2 + (gz - wz)**2)) / (2 * c**2)  # x - x0
p = (c**4 * mu**2 / (8 * sp.pi * G)) * (h0 + dh)**2 * F(x0 + dX)
ser = sp.series(p, eps, 0, 3).removeO()
p1 = sp.expand(ser.coeff(eps, 1)); p2 = sp.expand(ser.coeff(eps, 2))
F0, F1, F2 = F(x0), sp.Subs(sp.Derivative(F(sp.Symbol("s")), sp.Symbol("s")), sp.Symbol("s"), x0).doit(), \
    sp.Subs(sp.Derivative(F(sp.Symbol("s")), sp.Symbol("s"), 2), sp.Symbol("s"), x0).doit()
rho = c**2 * mu**2 * h0 * F0 / (4 * sp.pi * G)
cs2 = c**2 * h0
L1 = x0 * F1 / F0
L2 = x0**2 * F2 / F0
Dt = phit + V * gx                       # D_t phi = phi_t + V . grad phi (V along x)
E1 = V * (gx - wx)                       # V . (grad phi - w)
gw2 = (gx - wx)**2 + (gy - wy)**2 + (gz - wz)**2
target2 = (rho / (2 * cs2) * (Dt + ph)**2 - rho / 2 * (gx**2 + gy**2 + gz**2) + rho * cs2 * L1 / (2 * V**2) * gw2
           - 2 * rho * L1 / V**2 * (Dt + ph) * E1 + rho * cs2 * L2 / V**4 * E1**2)
def norm(e):
    return sp.simplify(sp.expand(e.doit()))
chk("KA3_second_order_five_terms", norm(p2 - target2), "p(h,x) at 2nd order = the five dust terms of CRITERIA part B")
# first order: the part linear in w is the drag on the frame
p1w = sp.expand(p1.doit()).coeff(wx, 1)
chk("KA3_drag_linear_in_w", norm(p1w - (-rho * cs2 * L1 / V)), "linear term -(rho c_s^2 L1 / V) w_par (background not static)")
chk("KA3_density", norm(sp.diff(p, h0).subs(eps, 0) / c**2 - rho), "rho = p_h / c^2 = c^2 mu^2 h f / (4 pi G)")

# ---------------------------------------------------------------- Hermitian dispersion builder (symbolic)
def herm(terms, n):
    """terms: list of (coef, lA, lB); lA, lB lists of length n (linear forms in Fourier amplitudes); coef*A*B real product."""
    D = sp.zeros(n, n)
    for cf, la, lb in terms:
        for i in range(n):
            for j in range(n):
                D[i, j] += cf * (sp.conjugate(la[i]) * lb[j] + sp.conjugate(lb[i]) * la[j]) / 2
    return D.applyfunc(sp.expand)

w_, k_ = sp.symbols("omega k", real=True)
I = sp.I
# ---------------------------------------------------------------- KA1: Jeans, dust alone, V = 0, key off
mue = sp.symbols("mu_eff", positive=True)
rho_s, cs_s = sp.symbols("rho c_s", positive=True)
lA = [-I * w_, 1]        # (D_t phi + Phi), fields (phi, Phi)
lg = [I * k_, 0]         # grad phi
lP = [0, I * k_]         # grad Phi
D = herm([(rho_s / (2 * cs_s**2), lA, lA), (-rho_s / 2, lg, lg), (-1 / (8 * sp.pi * G), lP, lP)], 2)
Deff = sp.simplify(D[0, 0] - D[0, 1] * D[1, 0] / D[1, 1])
sol = sp.solve(sp.numer(sp.together(Deff)), w_**2)
RES["KA1_omega2"] = [str(s_) for s_ in sol]
chk("KA1_jeans_dispersion", sp.simplify(sol[0] - (cs_s**2 * k_**2 - 4 * sp.pi * G * rho_s)), "omega^2 = c_s^2 k^2 - 4 pi G rho")
chk("KA1_jeans_is_mu_eff", sp.simplify((4 * sp.pi * G * (c**2 * mue**2 * h0 / (4 * sp.pi * G))) / (c**2 * h0) - mue**2),
    "k_J^2 = 4 pi G rho / c_s^2 = mu_eff^2 at any density (FLH1 L1)")

# ---------------------------------------------------------------- KA2: frame alone (AEK1 A2), longitudinal
Cs, s2 = sp.symbols("C s2", positive=True)
la = [-I * w_, I * k_]   # delta a = d_t w + grad Phi, fields (w_L, Phi)
ldiv = [I * k_, 0]
lP2 = [0, I * k_]
D2 = herm([(Cs / (16 * sp.pi * G), la, la), (-s2 / (16 * sp.pi * G), ldiv, ldiv), (-1 / (8 * sp.pi * G), lP2, lP2)], 2)
D2eff = sp.simplify(D2[0, 0] - D2[0, 1] * D2[1, 0] / D2[1, 1])
K0 = sp.simplify(sp.diff(D2eff, w_, 2) / 2 * 16 * sp.pi * G)
chk("KA2_K0", sp.simplify(K0 - 2 * Cs / (2 - Cs)), "frame spin-0 kinetic coefficient 2C/(2 - C) (AEK1 A2)")
w2 = sp.solve(D2eff, w_**2)
chk("KA2_cS2", sp.simplify(w2[0] / k_**2 - s2 * (1 - Cs / 2) / Cs), "c_S^2 = s^2 (1 - C/2)/C (AEK1 A2)")

# ---------------------------------------------------------------- D1: AEK1's frame on the linear web
t, x = sp.symbols("t x", real=True)
Phi, v, Pp, rr = [sp.Function(n)(x, t) for n in ("Phi", "v", "P", "rho")]
c14, Cl = sp.symbols("c14 C_law", real=True)
acc = sp.diff(v, t) + sp.diff(Phi, x)
W = 4 * sp.pi * G * Pp**2 / Cl          # Legendre dual of J = C_law a^2 / (16 pi G) (small a)
Lag = (-sp.diff(Phi, x)**2 / (8 * sp.pi * G) - rr * Phi + Pp * acc - W + c14 * acc**2 / (16 * sp.pi * G)
       - s2 * sp.diff(v, x)**2 / (16 * sp.pi * G))
eqs = [e.lhs - e.rhs for e in euler_equations(Lag, [Phi, v, Pp], [x, t])]
# P equation -> P = C_law a / (8 pi G); Phi equation -> Phi_xx = 4 pi G [rho + d_x(P + c14 a/(8 pi G))]
Psol = sp.solve(eqs[2], Pp)[0]
chk("D1_P_slaved", sp.simplify(Psol - Cl * acc / (8 * sp.pi * G)), "P = C_law a / (8 pi G)")
phieq = sp.simplify(eqs[0].subs(Pp, Psol))
chk("D1_poisson", sp.simplify(phieq - (-rr + sp.diff(Phi, x, 2) / (4 * sp.pi * G)
                                        - sp.diff((Cl + c14) * acc / (8 * sp.pi * G), x))),
    "Phi_xx = 4 pi G rho + 4 pi G d_x(C a / 8 pi G), C = c14 + C_law")
# integrate once (Fourier, decaying): ik Phi = ik Phi_N + (C/2) a  ->  a (1 - C/2) = v_t + ik Phi_N
kk, PhiN, vt, aa = sp.symbols("k Phi_N v_t a")
Cc = sp.symbols("C")
PhiF = sp.symbols("PhiF")
sF = sp.solve([sp.Eq(-kk**2 * PhiF, -kk**2 * PhiN + 4 * sp.pi * G * I * kk * Cc * aa / (8 * sp.pi * G)),
               sp.Eq(aa, vt + I * kk * PhiF)], [PhiF, vt], dict=True)[0]
vt_sol = sp.simplify(sF[vt])
RES["D1_frame_vt"] = str(vt_sol)
chk("D1_frame_falls_in_PhiN_at_C2", sp.simplify(vt_sol.subs(Cc, 2) - (-I * kk * PhiN)), "at C = 2: v_u,t = -grad Phi_N, whatever a")
dust_vt = sp.simplify(-I * kk * sF[PhiF])
chk("D1_dust_falls_in_Phi", sp.simplify(dust_vt.subs(Cc, 2) - (-I * kk * PhiN - aa)), "dust: v_d,t = -grad Phi = -grad Phi_N - a at C = 2")
chk("D1_relative_acceleration", sp.simplify((vt_sol - dust_vt).subs(Cc, 2) - aa), "(v_u - v_d),t = a (the phantom's acceleration)")
RES["D1_general_C"] = dict(frame_vt=str(vt_sol), dust_vt=str(dust_vt))

# ---------------------------------------------------------------- dust principal symbol with the key (k at angle theta)
X, b2, l1, l2, m_, cth = sp.symbols("X beta2 L1 L2 m costheta", real=True)
# divide the dust's principal form by (rho/2c_s^2) k^2 V^2; X = Omega/(k V)
poly = X**2 + 4 * l1 * b2 * cth * X - b2 + l1 * b2**2 + 2 * l2 * b2**2 * cth**2
# derive it: dust alone (w = 0, no gravity), the five terms in Fourier with k = k (cos, sin, 0), V along x
sth = sp.symbols("sintheta", positive=True)
kxx, kyy = k_ * cth, k_ * sth
Om = w_ - kxx * V
lD = [-I * Om]; lE = [I * kxx * V]; lgx = [I * kxx]; lgy = [I * kyy]
cs2s = b2 * V**2
Dd = herm([(rho_s / (2 * cs2s), lD, lD), (-rho_s / 2, lgx, lgx), (-rho_s / 2, lgy, lgy),
           (rho_s * cs2s * l1 / (2 * V**2), lgx, lgx), (rho_s * cs2s * l1 / (2 * V**2), lgy, lgy),
           (-2 * rho_s * l1 / V**2, lD, lE), (rho_s * cs2s * l2 / V**4, lE, lE)], 1)[0, 0]
Dd_norm = sp.expand(Dd / (rho_s * k_**2 * V**2 / (2 * cs2s)))
chk("principal_poly_from_terms", sp.simplify(sp.expand(Dd_norm.subs(w_, X * k_ * V + kxx * V) - poly).subs(sth**2, 1 - cth**2)),
    "the dust's dispersion from the five terms equals poly(X = Omega/(k V))")
chk("dust_kinetic_coefficient_keyed", sp.simplify(sp.diff(Dd, w_, 2) / 2 - rho_s / (2 * cs2s)),
    "omega^2 coefficient rho/(2 c_s^2) > 0 with the key on: no ghost in the dust sector")
disc = sp.factor(sp.discriminant(poly, X) / 4)
RES["principal_disc_over_4"] = str(disc)
chk("principal_disc_form", sp.simplify(disc - b2 * (1 + b2 * (cth**2 * (4 * l1**2 - 2 * l2) - l1))), "disc/4 = beta^2 [1 + beta^2 (cos^2 (4L1^2 - 2L2) - L1)]")
dpos = sp.expand(disc.subs({l1: -m_, l2: m_ * (m_ + 1)}) / b2)
dneg = sp.expand(disc.subs({l1: m_, l2: m_ * (m_ - 1)}) / b2)
RES["disc_alpha_pos_over_beta2"] = str(dpos); RES["disc_alpha_neg_over_beta2"] = str(dneg)
chk("principal_alpha_pos", sp.simplify(dpos - (1 + b2 * (cth**2 * (2 * m_**2 - 2 * m_) + m_))), "alpha > 0: 1 + beta^2 (cos^2 (2m^2 - 2m) + m) > 0 for m >= 1: hyperbolic")
chk("principal_alpha_neg", sp.simplify(dneg - (1 + b2 * (cth**2 * (2 * m_**2 + 2 * m_) - m_))), "alpha < 0: at cos = 0, 1 - beta^2 m < 0 for beta^2 > 1/m: complex")
# the dust's gradient energy along the stream in its own rest frame (gyroscopic term drops out of H)
grad_along = sp.expand(1 - b2 * l1 - 2 * b2 * l2)
RES["gradient_energy_along_stream_factor"] = str(grad_along)
P(f"dust gradient-energy factor along the stream (rest frame): {grad_along}; alpha > 0 power law: "
  f"{sp.expand(grad_along.subs({l1: -m_, l2: m_ * (m_ + 1)}))}")

# ---------------------------------------------------------------- S1: settled cold part
nvec = sp.symbols("n0:4", real=True)
gmet = sp.diag(-1, 1, 1, 1)
nn = sp.Matrix(nvec)
gam_settled = -(nn.T * gmet * nn)[0]
chk("S1_gamma_rel_is_1_when_u_eq_n", sp.simplify(gam_settled.subs(nvec[0], sp.sqrt(1 + nvec[1]**2 + nvec[2]**2 + nvec[3]**2)) - 1),
    "u = n (unit timelike): gamma_rel = 1, x = 0, f = f(0) = FRW stiffness")

# ---------------------------------------------------------------- Part D: the disformal alternative
B, gam, Q, hh, e_ = sp.symbols("B gamma Q h varepsilon", positive=True)
Ld = (1 - Q**2 * (1 - B * gam**2))**2
Q0 = 1 / sp.sqrt(1 - B)
Ld_h = Ld.subs(Q, Q0 * (1 + hh))
target_d = (1 - (1 + hh)**2 * (1 - e_))**2
eps_def = B * (gam**2 - 1) / (1 - B)
chk("D_form", sp.simplify(Ld_h - target_d.subs(e_, eps_def)), "(1 - Q^2 Lambda)^2 = (1 - (1+h)^2 (1 - eps))^2, eps = B (gamma^2 - 1)/(1 - B)")
h_eq = 1 / sp.sqrt(1 - e_) - 1
chk("D_zero_point", sp.simplify(target_d.subs(hh, h_eq)), "zero point h_eq = (1 - eps)^-1/2 - 1 (about eps/2)")
S = sp.simplify(sp.diff(target_d, hh, 2).subs(hh, h_eq) / sp.diff(target_d, hh, 2).subs({hh: 0, e_: 0}))
RES["D_stiffness_ratio_S"] = str(S)
chk("D_stiffness", sp.simplify(S - (1 - e_)), "S(eps) = 1 - eps: soft only in 1 - 1/R_mu <= eps < 1; no zero point for eps >= 1")
RES["D_h_eq_series"] = str(sp.series(h_eq, e_, 0, 3))

RES["all_pass"] = all(v_["ok"] for v_ in RES.values() if isinstance(v_, dict) and "ok" in v_)
P(f"ALL PASS: {RES['all_pass']}")
RES["log"] = LOG
json.dump(RES, open(OUT, "w"), indent=1)
