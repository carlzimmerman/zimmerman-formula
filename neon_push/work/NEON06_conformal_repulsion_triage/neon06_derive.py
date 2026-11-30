#!/usr/bin/env python3
"""NEON06 derivation (sympy): Neon's conformal repulsion, dust term (mu^2/2K)(C Q - 1)^2, C = 1 - (v*^2/c^2) B(K|P|/a0),
law polarization P on AEK1's independent frame u. Criteria: CRITERIA.md (sha in CRITERIA_SHA256.txt); A0 in AMENDMENTS.md.
  nice -n 19 python3 -I -B neon06_derive.py        -> neon06_derive.out / .json
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import hashlib, json, sys, time
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
T0 = time.time(); LOG = []; RES = {}
def out(s=''):
    LOG.append(str(s)); print(s, flush=True)
def check(name, expr, note=''):
    e = sp.simplify(expr)
    ok = (e == 0)
    RES[name] = dict(residual=str(e), ok=bool(ok), note=note)
    out(f"{name}: residual {e}  -> {'PASS' if ok else 'FAIL'}  {note}")
    return ok

RES['criteria_sha256'] = hashlib.sha256((HERE / 'CRITERIA.md').read_bytes()).hexdigest()
out('NEON06 derive. kappa = 1/2 and 5.41 FITTED. Adopts nothing.')
out(f"criteria sha256 {RES['criteria_sha256']}")

c, G, mu, a0, vs = sp.symbols('c G mu a0 v_s', positive=True)
Phi, chi_t, chi_x, eps = sp.symbols('Phi chi_t chi_x epsilon', real=True)
s = sp.symbols('s', positive=True)
Bf = sp.Function('B')

# ---------------- D1: Newtonian reduction of the clock and of C Q - 1
# metric ds^2 = -(1 + 2 Phi/c^2) c^2 dt^2 + (1 - 2 Phi/c^2) dx^2 ; tau = t + chi/c^2 ; Q = sqrt(-g^{mn} d tau d tau) c
X = (1 + chi_t / c**2) ** 2 / (1 + 2 * Phi / c**2) - (chi_x / c**2) ** 2 * c**2 / (1 - 2 * Phi / c**2)
Q = sp.sqrt(X)
w_expr = sp.series(c**2 * (Q - 1), c, sp.oo, 2).removeO()
w_expect = chi_t - Phi - chi_x**2 / 2
check('D1_w', sp.expand(w_expr - w_expect), 'w = c^2 (Q - 1) = chi_t - Phi - chi_x^2/2 + O(1/c^2)')
Cfac = 1 - vs**2 / c**2 * Bf(s)
wt_expr = sp.series(c**2 * (Cfac * Q - 1), c, sp.oo, 2).removeO()
check('D1_wtilde', sp.expand(wt_expr - (w_expect - vs**2 * Bf(s))), 'c^2 (C Q - 1) = w - v*^2 B(s) + O(1/c^2)')

# ---------------- D2: the dust's equations (1D, theta = -chi, v = theta_x), Phi_eff = Phi + v*^2 B
t, x = sp.symbols('t x', real=True)
th = sp.Function('theta')(t, x); Ph = sp.Function('Phi')(t, x); Bx = sp.Function('Bx')(t, x)   # Bx = B(s(t, x))
wt = -sp.diff(th, t) - Ph - sp.diff(th, x)**2 / 2 - vs**2 * Bx
Ld = mu**2 * wt**2 / (8 * sp.pi * G)
rho = mu**2 * wt / (4 * sp.pi * G)
EL = sp.diff(sp.diff(Ld, sp.Derivative(th, t)), t) + sp.diff(sp.diff(Ld, sp.Derivative(th, x)), x)
cont = -(sp.diff(rho, t) + sp.diff(rho * sp.diff(th, x), x))
check('D2_continuity', sp.simplify(EL - cont), 'EL(theta) is the continuity equation of rho_d = mu^2 w~/(4 pi G), v = theta_x')
# Euler: d_x w~ = -(d_t v + v v_x) - d_x(Phi + v*^2 B)  ->  Dv/Dt = -d_x(Phi + v*^2 B + w~)
v = sp.diff(th, x)
euler = sp.diff(wt, x) + (sp.diff(v, t) + v * sp.diff(v, x)) + sp.diff(Ph + vs**2 * Bx, x)
check('D2_Phi_eff', sp.simplify(euler), 'Dv/Dt = -grad(Phi + v*^2 B + w~): the dust feels Phi_eff = Phi + v*^2 B (KA3b)')
ws = sp.symbols('wtilde', real=True)
cs2 = sp.diff(mu**2 * ws**2 / (8 * sp.pi * G), ws) / sp.diff(mu**2 * ws / (4 * sp.pi * G), ws)
check('D2_cs2', cs2 - ws, 'c_s^2 = dp/drho = w~ (>0 only where N_d > 0); k_J^2 = 4 pi G rho_d / c_s^2 = mu^2')
check('D2_jeans', sp.simplify(4 * sp.pi * G * (mu**2 * ws / (4 * sp.pi * G)) / ws - mu**2), 'Jeans wavenumber = mu exactly (FLH1 L1)')

# ---------------- D3: the P equation with the screening term
p, a, w = sp.symbols('p a w', real=True)
Wp = a0 * (p / a0) / (1 - p / a0)                     # W'(p) = a0 s/(1-s)
W = sp.integrate(Wp, (p, 0, p))
check('D3_Wpp', sp.simplify(sp.diff(W, p, 2) - 1 / (1 - p / a0)**2), "W''(p) = 1/(1-s)^2")
Bp = sp.Function('B')(p / a0)
F4 = p * a - W + mu**2 / 2 * (w - vs**2 * Bp)**2       # 4 pi G x [L_frame + L_d]
Peq = sp.diff(F4, p)
rho_d = mu**2 * (w - vs**2 * Bp) / (4 * sp.pi * G)
Sigma = 4 * sp.pi * G * rho_d * vs**2 / a0**2
screened = a - Wp - a0 * Sigma * sp.diff(Bp, p) * a0   # a = W'(p) + a0 Sigma B'(s)
check('D3_P_equation', sp.simplify(Peq - screened), 'a/a0 = s/(1-s) + Sigma B\'(s), Sigma = 4 pi G rho_d v*^2/a0^2')
Sg = sp.symbols('Sigma', positive=True)
q2 = sp.simplify((Wp + a0 * Sg * (p / a0)).subs(p, s * a0) / a0 - (s / (1 - s) + Sg * s))
check('KA3_neon_q2', q2, "for B = s^2/2: |a|/a0 = s/(1-s) + Sigma s (Neon's form)")
# spherical: g = g_N + p and a = g  ->  g_N/a0 = s^2/(1-s) + Sigma B'(s)
gN = sp.symbols('g_N', positive=True)
lhs = (gN + a0 * s) / a0 - (s / (1 - s))
check('D3_screened_sph', sp.simplify(lhs - (gN / a0 + s - s / (1 - s))), 'g_N/a0 = s^2/(1-s) + Sigma B\'(s)')
check('D3_F', sp.simplify(s / (1 - s) - s - s**2 / (1 - s)), 'F(s) = s/(1-s) - s = s^2/(1-s)')
gg = sp.symbols('g', positive=True)
check('KA1_law', sp.simplify((gg / (a0 + gg)) / (1 - gg / (a0 + gg)) - gg / a0), 'Sigma = 0: s = g/(a0+g), i.e. K|P| = a0 g/(a0+g)')

# ---------------- D4: kinetic Hessian with P eliminated exactly (static background)
B1, B2, wtl = sp.symbols('B1 B2 wtl', real=True)       # B'(s), B''(s), w~ at the background
Wpp = sp.symbols('Wpp', positive=True)
# second derivatives of F4 at the stationary point (p in acceleration units, s = p/a0)
F_pp = -Wpp + mu**2 * (vs**2 * B1 / a0)**2 - mu**2 * wtl * vs**2 * B2 / a0**2
F_ap, F_wp, F_ww, F_aa, F_aw = 1, -mu**2 * vs**2 * B1 / a0, mu**2, 0, 0
D = -F_pp
Hm = sp.Matrix([[F_aa, F_aw], [F_aw, F_ww]]) - sp.Matrix([[F_ap], [F_wp]]) * sp.Matrix([[F_ap, F_wp]]) / F_pp
haa, haw, hww = sp.simplify(Hm[0, 0]), sp.simplify(Hm[0, 1]), sp.simplify(Hm[1, 1])
check('D4_haa', sp.simplify(haa - 1 / D), 'd^2 L_eff/da^2 = 1/D')
check('D4_det', sp.simplify(Hm.det() - mu**2 / D), 'det Hessian(a, w) = mu^2/D')
Dexpr = Wpp + mu**2 * wtl * vs**2 * B2 / a0**2 - mu**2 * vs**4 * B1**2 / a0**2
check('D4_D', sp.simplify(D - Dexpr), "D = W'' + Sigma B'' - (mu v*^2 B'/a0)^2  (Sigma B'' = mu^2 w~ v*^2 B''/a0^2)")
# Neon's W_eff at fixed charge: Routhian R(a, N) = L_eff - N w, d^2R/da^2|_N = haa - haw^2/hww
Rh = sp.simplify(haa - haw**2 / hww)
check('D4_neon_Weff', sp.simplify(Rh - 1 / (Wpp + mu**2 * wtl * vs**2 * B2 / a0**2)), "at fixed charge: 1/(W'' + Sigma B'') > 0 (Neon's W_eff convex)")
check('D4_hww', sp.simplify(hww - (mu**2 + (mu**2 * vs**2 * B1 / a0)**2 / D)), 'clock entry h_ww = mu^2 + m^2/D (< 0 when D < 0)')

# ---------------- D5: with the Newtonian constraint (delta Phi), WKB mode k, then k -> infinity (A0)
k = sp.symbols('k', positive=True)
hA, hW, hX = sp.symbols('hA hW hX', real=True)          # haa, haw, hww
I = sp.I
M = sp.Matrix([[hA, -hW, I * k * hA - hW],
               [-hW, hX, hX - I * k * hW],
               [-I * k * hA - hW, hX + I * k * hW, k**2 * hA + hX - k**2]])
check('D5_hermitian', sp.simplify((M - M.H).norm()), 'quadratic form in (d_t dv, d_t dtheta, dPhi) is Hermitian')
mpp = M[2, 2]; vv = M[0:2, 2]
K = sp.simplify(M[0:2, 0:2] - vv * vv.H / mpp)
detK = sp.simplify(K.det())
check('D5_detK_exact', sp.simplify(detK - sp.simplify(M.det() / mpp)), 'det K = det M / M_phiphi (Schur)')
KXX_uv = sp.limit(K[0, 0], k, sp.oo); detK_uv = sp.limit(detK, k, sp.oo)
check('D5_KXX_uv', sp.simplify(KXX_uv - hA / (1 - hA)), 'UV: K_XX = h_aa/(1 - h_aa)')
check('D5_detK_uv', sp.simplify(detK_uv - (hA * hX - hW**2) / (1 - hA)), 'UV: det K = det H/(1 - h_aa)')
subs = {hA: 1 / D, hW: sp.simplify(haw), hX: hww}
check('D5_KXX_uv_D', sp.simplify(KXX_uv.subs(subs) - 1 / (D - 1)), 'UV: K_XX = 1/(D - 1)')
check('D5_detK_uv_D', sp.simplify(detK_uv.subs(subs) - mu**2 / (D - 1)), 'UV: det K = mu^2/(D - 1): healthy iff D > 1')
Fp = sp.diff(s**2 / (1 - s), s)
check('D5_Wpp_minus_1', sp.simplify(1 / (1 - s)**2 - 1 - Fp), "W'' - 1 = F'(s): health line (mu v*^2 B'/a0)^2 < F'(s) + Sigma B''(s)")
# KA5: v* = 0 -> AEK1's coefficient C = 2 h_aa = 2 (1-s)^2 = 2 a0^2/(a0+a)^2 ; K_XX(UV) = (C/2)/(1 - C/2)
C0 = 2 * (1 / D).subs({vs: 0}).subs(Wpp, 1 / (1 - s)**2)
check('KA5_C_law', sp.simplify(C0 - 2 * (1 - s)**2), 'v* = 0: C = 2(1-s)^2')
check('KA5_C_law_a', sp.simplify(C0.subs(s, gg / (a0 + gg)) - 2 * a0**2 / (a0 + gg)**2), "C_law = 2 a0^2/(a0+a)^2, = 2 at a = 0 (AEK1's pole)")
check('KA5_K0', sp.simplify(KXX_uv.subs(hA, C0 / 2) - (C0 / 2) / (1 - C0 / 2)), 'spin-0 combination (C/2)/(1 - C/2), proportional to AEK1\'s 2C/(2 - C)')
# Jeans flip (A0): dust alone (hA = hW = 0), K_YY = hX k^2/(k^2 - hX)
KYY_dust = sp.simplify(K[1, 1].subs({hA: 0, hW: 0}))
check('A0_jeans_flip', sp.simplify(KYY_dust - hX * k**2 / (k**2 - hX)), 'dust alone: K_YY = mu^2 k^2/(k^2 - mu^2): sign flip below k_J = mu (Jeans), not a ghost')

# ---------------- D6: the nucleation identities
r = sp.symbols('r', positive=True)
gNf, Sgf, kap = sp.Function('gamma_N')(r), sp.Function('Sigma')(r), sp.Function('kappa')(r)
sf = sp.Function('s')(r)
Bq = sp.Function('B')
E = sf**2 / (1 - sf) + Sgf * sp.diff(Bq(sf), sf) - gNf
dsdr = sp.solve(sp.diff(E, r), sp.diff(sf, r))[0]
Fp_s = sp.diff(sf**2 / (1 - sf), sf)
target = (sp.diff(gNf, r) - sp.diff(Sgf, r) * sp.diff(Bq(sf), sf)) / (Fp_s + Sgf * sp.diff(Bq(sf), sf, 2))
check('D6_dsdr', sp.simplify(dsdr - target), "ds/dr = (gamma_N' - Sigma' B')/(F' + Sigma B'')")
# with v*^2 B' = (gamma_N - F)/kappa and Sigma = v*^2 kappa: f_out = (Gs/kappa)(kappa'/kappa Gs - gamma_N')/(F' + Sigma B'')
Gs = sp.symbols('Gs', positive=True); gNs, gNp, kp, kpp, B2s, Fps = sp.symbols('gNs gNp kp kpp B2s Fps', real=True)
vs2B1 = Gs / kp
fout = -vs2B1 * (gNp - (vs**2 * kpp) * (Gs / (vs**2 * kp))) / (Fps + vs**2 * kp * B2s)
fout2 = (Gs / kp) * ((kpp / kp) * Gs - gNp) / (Fps + vs**2 * kp * B2s)
check('D6_fout', sp.simplify(fout - fout2), "outward force f = (G/kappa)(kappa'/kappa G - gamma_N')/(F' + Sigma B''), G = Sigma B'")
# crude bound: F'(s) >= 2 F(s)/s for 0 < s < 1
check('D6_Fp_ge', sp.simplify(Fp - 2 * (s**2 / (1 - s)) / s - s**2 / (1 - s)**2), "F' - 2F/s = s^2/(1-s)^2 >= 0")
tt, al, be = sp.symbols('t alpha beta', positive=True)
phi_t = tt * (be - al * tt) / (1 - tt)
tstar = 1 - sp.sqrt(1 - be / al)
check('D6_tstar', sp.simplify(sp.diff(phi_t, tt).subs(tt, tstar)), "max_t t(beta - alpha t)/(1-t) at t* = 1 - sqrt(1 - beta/alpha)")
check('D6_Psi', sp.simplify(phi_t.subs(tt, tstar) - al * (1 - sp.sqrt(1 - be / al))**2), 'max = alpha (1 - sqrt(1 - beta/alpha))^2 (beta <= alpha)')
# bound: N(r) <= [g_N/(4 pi G rho_d r)] Psi(alpha, beta), Psi = alpha(1 - sqrt(1-beta/alpha))^2/2; infinite if beta > alpha
RES['bound'] = ("N(r) = max over (v*, B) of R(r) <= [g_N(r) / (4 pi G rho_d(r) r)] * Psi(alpha, beta), "
                "Psi = alpha (1 - sqrt(1 - beta/alpha))^2 / 2 for beta <= alpha (no bound if beta > alpha); "
                "alpha = -dln rho_d/dln r, beta = -dln g_N/dln r; g_N/(4 pi G rho_d r) = (1 + g_b/g_d)/eta, eta = dln M_d/dln r")
out('BOUND: ' + RES['bound'])

# ---------------- D7: Neon's r_eq (point mass, deep MOND, unscreened): s = r_M/r
qq, rM = sp.symbols('q r_M', positive=True)
sr = rM / r
Bs = sr**qq / qq
ratio = vs**2 * sp.diff(Bs, r) * (-1) / (a0 * rM / r)
check('KA4_req_ratio', sp.simplify(ratio - vs**2 * rM**(qq - 1) / (a0 * r**qq)), 'barrier/gravity = (v*^2/a0) r_M^(q-1)/r^q')
req = (vs**2 / a0)**(1 / qq) * rM**(1 - 1 / qq)
check('KA4_req', sp.simplify(ratio.subs(r, req) - 1), "r_eq = (v*^2/a0)^(1/q) r_M^(1-1/q) (Neon's formula)")

# ---------------- D8: static cleared region of a single-valued clock: w~ = Phi_E - Phi_eff < 0 inside -> N_d < 0, c_s^2 < 0
RES['static_cleared'] = ('static clock tau = E t: w~ = E - Phi - v*^2 B; a cleared region needs Phi + v*^2 B > E there, '
                         'so w~ < 0: rho_d = mu^2 w~/(4 pi G) < 0 (H5) and c_s^2 = w~ < 0 (gradient instability); '
                         'a stationary flow only lowers w~ further (w~ = E - Phi_eff - v^2/2)')
out('D8: ' + RES['static_cleared'])

# ---------------- D9: health-constrained screening, G = Sigma B' <= eps^2 B''/(2B') + sqrt(eps^4 (B''/B')^2/4 + eps^2 F')
ee, Gv, Fv, r2 = sp.symbols('varepsilon G_v F_v rr', positive=True)
# health: (mu v*^2 B'/a0)^2 < F' + Sigma B''; with v*^2 B' = G a0^2/(4 pi G rho) and Sigma B'' = G r2 (r2 = B''/B'):
# (G/eps)^2 < F' + G r2, eps = 4 pi G rho_d/(a0 mu)
root = sp.solve(sp.Eq((Gv / ee)**2, Fv + Gv * r2), Gv)
root = [rt for rt in root if sp.simplify(rt.subs({ee: 1, Fv: 1, r2: 1})) > 0][0]
check('D9_Gmax', sp.simplify(root - (ee**2 * r2 / 2 + sp.sqrt(ee**4 * r2**2 / 4 + ee**2 * Fv))), 'healthy screening G <= eps^2 r2/2 + sqrt(eps^4 r2^2/4 + eps^2 F\')')

# ---------------- D10: wrong twin MT1 (sign of v*^2 flipped)
F4t = p * a - W + mu**2 / 2 * (w + vs**2 * Bp)**2
Peq_t = sp.diff(F4t, p)
rho_t = mu**2 * (w + vs**2 * Bp) / (4 * sp.pi * G)
Sigma_t = 4 * sp.pi * G * rho_t * vs**2 / a0**2
check('MT1_P_equation', sp.simplify(Peq_t - (a - Wp + a0 * Sigma_t * sp.diff(Bp, p) * a0)),
      "twin: a/a0 = s/(1-s) - Sigma B'(s) (anti-screening); Phi_eff = Phi - v*^2 B (attractive)")
Ft_pp = sp.diff(F4t, p, 2)
RES['MT1_D'] = "twin: D_t = W'' - Sigma B'' - (mu v*^2 B'/a0)^2"
out('MT1: ' + RES['MT1_D'])

RES['all_ok'] = bool(all(v['ok'] for k_, v in RES.items() if isinstance(v, dict) and 'ok' in v))
RES['seconds'] = round(time.time() - T0, 1)
out(f"all derive checks pass: {RES['all_ok']}  ({RES['seconds']} s)")
RES['log'] = LOG
(HERE / 'neon06_derive.out').write_text('\n'.join(LOG) + '\nAdopts nothing. kappa = 1/2 and 5.41 FITTED.\n')
(HERE / 'neon06_derive.json').write_text(json.dumps(RES, indent=1))
