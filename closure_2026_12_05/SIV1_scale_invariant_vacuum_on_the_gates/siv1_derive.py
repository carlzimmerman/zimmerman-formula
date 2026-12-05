"""SIV1 derivations (sympy + one small numerical orbit). Information only; a test of a published theory.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

usage: nice -n 17 python3 -I -B siv1_derive.py <lane_dir>
Checks the SIV equations read in SOURCES.md (PROVISIONAL web reads) so that the lane does not rest on a transcription.
"""
import json, os, sys

import numpy as np
import sympy as sp

lane = sys.argv[1]
out, J = [], {}


def say(s=""):
    out.append(s)


def chk(name, ok, note=""):
    J[name] = bool(ok)
    say(f"{name}: {'PASS' if ok else 'FAIL'}  {note}")


t, tau, tau0, Om, G, M, c, H0, n, r, v, rho, rhoc = sp.symbols(
    "t tau tau0 Omega_m G M c H0 n r v rho rho_c", positive=True)
lam = sp.Function("lam")(t)

# --- KA1: lambda constant -> kappa = 0 -> Newton exactly (S1 eqs. 40, 56; mass M(t) ~ 1/lambda also constant)
x, y = sp.symbols("x y", real=True)
X, Y = sp.Function("X")(t), sp.Function("Y")(t)
kap = -sp.diff(lam, t) / lam
R3 = (X ** 2 + Y ** 2) ** sp.Rational(3, 2)
eom = [sp.diff(X, t, 2) + G * M * X / R3 - kap * sp.diff(X, t), sp.diff(Y, t, 2) + G * M * Y / R3 - kap * sp.diff(Y, t)]
newton = [sp.diff(X, t, 2) + G * M * X / R3, sp.diff(Y, t, 2) + G * M * Y / R3]
L0 = sp.Symbol("L0", positive=True)
res = [sp.simplify(e.subs(lam, L0).doit() - nn) for e, nn in zip(eom, newton)]
chk("KA1_lambda_const_is_Newton", all(r_ == 0 for r_ in res), f"residuals {res}")

# --- SIV gauge lambda = t0/t gives kappa = 1/t (S1 eq. 44)
t0 = sp.Symbol("t0", positive=True)
k_siv = sp.simplify((-sp.diff(t0 / t, t) / (t0 / t)))
chk("kappa_is_1_over_t", sp.simplify(k_siv - 1 / t) == 0, f"kappa = {k_siv}")

# --- time conversion: t = b + (tau/tau0)(1 - b), b = Om^(1/3)  => kappa_tau = (dt/dtau)/t, at tau0: psi0/tau0
b = Om ** sp.Rational(1, 3)
t_of_tau = b + tau / tau0 * (1 - b)
kap_tau = sp.diff(t_of_tau, tau) / t_of_tau          # (1/t) dt/dtau: the coefficient in the tau-frame equation
psi0 = sp.simplify(kap_tau.subs(tau, tau0) * tau0)
chk("psi0_is_1_minus_Om13", sp.simplify(psi0 - (1 - b)) == 0, f"psi0 = {psi0}")

# --- eq. 72 xi and eq. 78
xi = 2 * (1 - b) / (1 - Om)
chk("eq78", sp.simplify(sp.sqrt(2) * (1 - b) / xi - (1 - Om) / sp.sqrt(2)) == 0)

# --- eq. 70 -> eq. 74 identity with v^2 = GM/r, M = 4pi/3 rho r^3, H0 = xi/tau0, rho_c = 3H0^2/(8 pi G)
x70 = (1 - b) * v * r ** 2 / (tau0 * G * M)
sub = {v: sp.sqrt(G * M / r)}
x70s = x70.subs(sub).subs(M, sp.Rational(4, 3) * sp.pi * rho * r ** 3)
x74 = sp.sqrt(2) * (1 - b) / xi * sp.sqrt((3 * (xi / tau0) ** 2 / (8 * sp.pi * G)) / rho)
q7074 = sp.simplify(x70s / x74)        # sympy leaves Abs(xi) from sqrt(xi^2); xi > 0 for 0 < Om < 1
q_num = [float(q7074.subs(Om, o)) for o in (0.045, 0.25, 0.315, 0.5)]
chk("eq70_to_eq74_identity", sp.simplify(q7074.free_symbols - {Om} == set()) and max(abs(q_ - 1) for q_ in q_num) < 1e-14,
    f"ratio {q7074} = {q_num} for Om 0.045-0.5")
# the same x in acceleration form at the system's OWN radius: g_c(r) = 4pi/3 G rho_c r -> depends on r
gN = sp.Rational(4, 3) * sp.pi * G * rho * r
gc_r = sp.Rational(4, 3) * sp.pi * G * rhoc * r
chk("eq75_same_r_is_eq74", sp.simplify(sp.sqrt(gc_r / gN) - sp.sqrt(rhoc / rho)) == 0,
    "g_c taken at the system radius: r cancels; a constant a0 needs g_c at r_H0 (eq. 80)")

# --- eq. 80 = eq. 81 (a0), and kappa per footing
rH = n * c / H0
a0_80 = (1 - Om) ** 2 / 2 * sp.Rational(4, 3) * sp.pi * G * (3 * H0 ** 2 / (8 * sp.pi * G)) * rH
chk("eq80_inner", sp.simplify(a0_80 - (1 - Om) ** 2 / 4 * n * c * H0) == 0)
a0_81 = n * c * (1 - Om) * (1 - b) / (2 * tau0)
chk("eq80_eq_eq81", sp.simplify(a0_80.subs(H0, xi / tau0) - a0_81) == 0)
rcrit = 3 * H0 ** 2 / (8 * sp.pi * G)
k_can = sp.simplify(a0_80 / (c * sp.sqrt(G * (1 - Om) * rcrit)))
k_alt = sp.simplify(a0_80 / (c * sp.sqrt(G * rcrit)))
OL = sp.Symbol("Omega_L", positive=True)
chk("kappa_can_form", sp.simplify(k_can.subs(Om, 1 - OL) - n * OL ** sp.Rational(3, 2) * sp.sqrt(sp.pi / 6)) == 0,
    f"kappa_can = {sp.simplify(k_can.subs(Om, 1 - OL))}")
chk("kappa_alt_form", sp.simplify(k_alt.subs(Om, 1 - OL) - n * OL ** 2 * sp.sqrt(sp.pi / 6)) == 0,
    f"kappa_alt = {sp.simplify(k_alt.subs(Om, 1 - OL))}")
ka2 = float(k_can.subs({Om: 1 - sp.Rational(685, 1000), n: 1}))
chk("KA2_tabulated_0410", abs(ka2 - 0.410) <= 0.001, f"kappa_can(Omega_L 0.685, n 1) = {ka2:.4f}")
J["KA2_value"] = ka2

# --- a0(z) eq. 16 from eqs. 7, 8, 10 (S3): a^(3/2) = (t^3 - Om)/(1 - Om), a = 1/(1+z); a_M(t) ~ (t^3 - Om)/t^4
z = sp.Symbol("z", positive=True)
t3 = Om + (1 - Om) * (1 + z) ** sp.Rational(-3, 2)
aM = lambda T3: (T3 - Om) / T3 ** sp.Rational(4, 3)       # times c/2 and the constant dt/dtau
ratio = sp.simplify(aM(t3) / aM(sp.Integer(1)))
eq16 = (1 + z) ** sp.Rational(-3, 2) * ((1 - Om) * (1 + z) ** sp.Rational(-3, 2) + Om) ** sp.Rational(-4, 3)
diffs = [float((ratio - eq16).subs({Om: o, z: zz})) for o in (0.045, 0.3) for zz in (0.5, 1, 2.33)]
chk("eq16_rederived", max(abs(d_) for d_ in diffs) < 1e-12, f"max diff {max(abs(d_) for d_ in diffs):.1e}")
r03 = [float(eq16.subs({Om: 0.3, z: zz})) for zz in (1, 2)]
chk("eq16_paper_numbers", abs(r03[0] - 0.79) < 0.01 and abs(r03[1] - 0.58) < 0.01, f"Om 0.3: z1 {r03[0]:.3f}, z2 {r03[1]:.3f}")
slope0 = sp.simplify(sp.diff(sp.log(eq16, 10), z).subs(z, 0))
chk("slope_at_z0", sp.simplify(slope0 - (1 - 4 * Om) / sp.log(100)) == 0, f"d log10 a0/dz at 0 = {slope0}")
J["eq16"] = str(eq16)

# --- review eq. 28 is a perfect square
k, gn = sp.symbols("k g_N", positive=True)
e28 = gn + k ** 2 / 2 + sp.sqrt(4 * gn * k ** 2 + k ** 4) / 2
chk("eq28_square", sp.simplify(e28 - (k / 2 + sp.sqrt(gn + k ** 2 / 4)) ** 2) == 0, "g -> k^2 at g_N -> 0")

# --- two-body secular drift (S2): tangential force eps*v along v, GM growing at rate eps
eps, Lm, GMs, a_ = sp.symbols("epsilon L GM a", positive=True)
# circular, adiabatic: L^2 = GM a; dL/dt = eps L (torque r * eps v); d(GM)/dt = eps GM
adot_over_a = sp.simplify(2 * eps - eps)
chk("adiabatic_adot_over_a", adot_over_a == eps, "d ln a = 2 d ln L - d ln GM = eps")
# numerical orbit with exaggerated eps, units GM0 = 1, a0 = 1
eps_n = 2e-3


def acc(s, tt):
    xx, yy, vx, vy = s
    gm = np.exp(eps_n * tt)
    rr = np.hypot(xx, yy) ** 3
    return np.array([vx, vy, -gm * xx / rr + eps_n * vx, -gm * yy / rr + eps_n * vy])


s = np.array([1.0, 0.0, 0.0, 1.0]); tt, h, T = 0.0, 2e-3, 300.0
rs, ts, vs = [], [], []
while tt < T:
    k1 = acc(s, tt); k2 = acc(s + h / 2 * k1, tt + h / 2); k3 = acc(s + h / 2 * k2, tt + h / 2); k4 = acc(s + h * k3, tt + h)
    s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); tt += h
    rs.append(np.hypot(s[0], s[1])); vs.append(np.hypot(s[2], s[3])); ts.append(tt)
rs, ts, vs = np.array(rs), np.array(ts), np.array(vs)
fit = np.polyfit(ts, np.log(rs), 1)[0]
vdrift = np.polyfit(ts, np.log(vs), 1)[0]
chk("numeric_orbit_adot", abs(fit / eps_n - 1) < 0.02, f"d ln r/dt = {fit:.5f} vs eps {eps_n}")
chk("numeric_orbit_vconst", abs(vdrift) < 0.02 * eps_n, f"d ln v/dt = {vdrift:.2e}")
J["numeric"] = {"dlnr_dt": fit, "dlnv_dt": vdrift, "eps": eps_n}

# --- G5: null geodesics are conformally invariant (Christoffel change contracted with a null vector is parallel to it)
T_, X_, Y_, Z_ = sp.symbols("T X Y Z")
crd = [T_, X_, Y_, Z_]
A, B, C, D = [sp.Function(nm)(*crd) for nm in ("A", "B", "C", "D")]
sig = sp.Function("sigma")(*crd)
gmat = sp.diag(-A, B, C, D)


def christ(g):
    gi = g.inv()
    return [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, bb], crd[cc]) + sp.diff(g[d, cc], crd[bb]) - sp.diff(g[bb, cc], crd[d]))
                                for d in range(4)) / 2) for cc in range(4)] for bb in range(4)] for a in range(4)]


G1c, G2c = christ(gmat), christ(sp.exp(2 * sig) * gmat)
kx, ky, kz = sp.symbols("k_x k_y k_z", real=True)
kt = sp.sqrt((B * kx ** 2 + C * ky ** 2 + D * kz ** 2) / A)     # null: -A kt^2 + B kx^2 + C ky^2 + D kz^2 = 0
kv = [kt, kx, ky, kz]
dG = [sp.simplify(sum((G2c[a][bb][cc] - G1c[a][bb][cc]) * kv[bb] * kv[cc] for bb in range(4) for cc in range(4))) for a in range(4)]
sdot = sum(sp.diff(sig, crd[i]) * kv[i] for i in range(4))
okn = all(sp.simplify(dG[a] - 2 * sdot * kv[a]) == 0 for a in range(4))
chk("null_geodesics_conformal", okn, "delta Gamma k k = 2 (k.dsigma) k: only a reparametrisation; light feels no lambda term")

# --- G4: principal symbol of the TT mode for lambda(t)^2 x (EH quadratic Lagrangian ~ hdot^2 - h'^2)
hh = sp.Function("h")(t, x)
Lq = lam ** 2 * (sp.diff(hh, t) ** 2 - sp.diff(hh, x) ** 2)
EL = sp.diff(sp.diff(Lq, sp.diff(hh, t)), t) + sp.diff(sp.diff(Lq, sp.diff(hh, x)), x)
w, kk = sp.symbols("omega k_w", positive=True)
second = sp.expand(EL).coeff(sp.Derivative(hh, (t, 2))), sp.expand(EL).coeff(sp.Derivative(hh, (x, 2)))
cT2 = sp.simplify(-second[1] / second[0])
chk("G4_cT_equals_c", cT2 == 1, f"principal symbol ratio c_T^2 = {cT2}; lambda_dot enters only first-order (friction)")

say()
say("ALL DERIVATION CHECKS PASS" if all(v_ for k_, v_ in J.items() if isinstance(v_, bool)) else "A DERIVATION CHECK FAILED")
J["all_pass"] = all(v_ for k_, v_ in J.items() if isinstance(v_, bool))
open(os.path.join(lane, "siv1_derive.out"), "w").write("\n".join(out) + "\n")
json.dump(J, open(os.path.join(lane, "siv1_derive.json"), "w"), indent=1, default=str)
print("\n".join(out))
