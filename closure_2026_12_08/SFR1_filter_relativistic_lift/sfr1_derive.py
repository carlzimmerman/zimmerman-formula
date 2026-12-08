"""SFR1 derivations D1-D4 (criteria sections 2). sympy plus operator identities. Adopts nothing.
kappa = 1/2, 5.41 and ell FITTED. Writes sfr1_derive.out / .json.
"""
import os, json
import numpy as np
import sympy as sp
import scipy.linalg as sla
np.seterr(all="ignore")  # Accelerate BLAS raises spurious matmul warnings; results checked by the identity

HERE = os.path.dirname(os.path.abspath(__file__))
out = []; res = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

k, w, mu, a, Ph, ch, F, m, rho = sp.symbols('k w mu a Phi chi F m rho', real=True)

# D1 placement, static linear Fourier form (units 4 pi G = 1): L = -k^2 Phi^2 + k^2 (Phi - chi)^2 + w k^2 (F chi)^2 - 2 rho Phi
# (a) F in W only. Linear static W term: W_Q quadratic coefficient m: -(k^2) m (F chi)^2 ... use the phantom response:
# (sign of m: the W term enters with + m so that m > 0 is the phantom boost.)
# Static NR equations of SFA1: k^2 chi = rho (Poisson) and k^2 (Phi - chi) = F m k^2 F chi, i.e. Phi = phi_N + F m F phi_N.
La = -k**2 * Ph**2 + k**2 * (Ph - ch)**2 + m * k**2 * (F * ch)**2 + 2 * rho * Ph
sa = sp.solve([sp.diff(La, Ph), sp.diff(La, ch)], [Ph, ch], dict=True)[0]
phiN = rho / k**2
okA = sp.simplify(sa[Ph] - (phiN + F * m * F * phiN)) == 0 and sp.simplify(sa[ch] - phiN) == 0
P("D1a filter in W only: chi =", sp.simplify(sa[ch]), "; Phi =", sp.factor(sa[Ph]), "; equals phi_N + F m F phi_N:", okA)
# (b) F also in the mixing: (Phi - F chi)^2 and W(F chi): psi = F chi is a redefinition
Lb = -k**2 * Ph**2 + k**2 * (Ph - F * ch)**2 + m * k**2 * (F * ch)**2 + 2 * rho * Ph
sb = sp.solve([sp.diff(Lb, Ph), sp.diff(Lb, ch)], [Ph, ch], dict=True)[0]
okB = sp.simplify(sb[Ph] - (phiN + m * phiN)) == 0
P("D1b filter in mixing and W: Phi =", sp.factor(sb[Ph]), "; equals the UNFILTERED phi_N (1 + m):", okB)
res['D1a_filter_in_W_gives_SFA1'] = bool(okA); res['D1b_filter_in_mixing_is_unfiltered'] = bool(okB)

# D2 kinetic form, frozen Fourier: GMA1's L with H -> w F^2 k^2
L = -k**2 * Ph**2 + k**2 * (Ph - a - ch)**2 + w * F**2 * k**2 * ch**2 + mu**2 * (Ph - a)**2
sol = sp.solve([sp.diff(L, Ph), sp.diff(L, ch)], [Ph, ch], dict=True)[0]
c_mix = sp.factor(sp.simplify(L.subs(sol) / a**2))
c0 = sp.simplify(c_mix.subs(mu, 0))
P("D2 kinetic coefficient, mu = 0:", c0, "; general mu:", c_mix)
res['D2_kinetic_mu0'] = str(c0); res['D2_kinetic_mu'] = str(c_mix)
res['D2_kinetic_is_k2wF2'] = bool(sp.simplify(c0 - k**2 * w * F**2) == 0)
lim = sp.limit(c_mix.subs({F: 1 / k**2}), k, sp.oo)
P("D2 general mu, F ~ 1/k^2 (Y1 tail), k -> oo: kinetic ->", lim)
res['D2_kinetic_floor_mu'] = str(lim)

# operator identity: elimination with mixing gives <a, F H0 F a>; Sylvester inertia
rng = np.random.default_rng(7); errs = []; iner = []
for n in (6, 11, 17):
    B = rng.normal(size=(n, n)); Lm = B @ B.T + n * np.eye(n)
    H0 = rng.normal(size=(n, n)); H0 = H0 + H0.T
    Fm = rng.normal(size=(n, n)); Fm = Fm + Fm.T + 0.1 * np.eye(n)      # symmetric, indefinite, nonsingular
    Hf = Fm @ H0 @ Fm
    av = rng.normal(size=n)
    Q = np.block([[np.zeros((n, n)), -Lm], [-Lm, Lm + Hf]])
    bvec = np.concatenate([-Lm @ av, np.zeros(n)])
    z = np.linalg.solve(Q, -bvec)
    val = z @ Q @ z + 2 * z @ bvec - av @ Lm @ av
    errs.append(abs(val - av @ Hf @ av) / abs(av @ Hf @ av))
    e0 = np.linalg.eigvalsh(H0); e1 = np.linalg.eigvalsh(Hf)
    iner.append((int((e0 < 0).sum()), int((e1 < 0).sum())))
P("D2 operator identity rel. err (n 6, 11, 17):", [f"{x:.1e}" for x in errs], "; inertia (neg H0, neg F H0 F):", iner,
  "(F indefinite: the sign of F^ does not matter)")
res['D2_identity_relerr'] = max(errs); res['D2_sylvester'] = all(i == j for i, j in iner)

# D3: Laplace-Beltrami of a time-dependent 3-metric has no d/dt
t, x, y, z = sp.symbols('t x y z', real=True)
X = [x, y, z]
g = sp.Matrix(3, 3, lambda i, j: sp.Function(f'g{min(i,j)}{max(i,j)}')(t, x, y, z))
u = sp.Function('u')(t, x, y, z)
detg = sp.Function('detg')(t, x, y, z)      # sqrt(det) kept symbolic; gi symbolic inverse
gi = sp.Matrix(3, 3, lambda i, j: sp.Function(f'h{min(i,j)}{max(i,j)}')(t, x, y, z))
LB = sum(sp.diff(detg * gi[i, j] * sp.diff(u, X[j]), X[i]) for i in range(3) for j in range(3)) / detg
has_t = any(isinstance(d, sp.Derivative) and t in d.variables for d in LB.atoms(sp.Derivative))
P("D3 leaf Laplace-Beltrami contains a time derivative:", has_t)
# velocity Hessian of the field sector (Y1 / Pp local form): Lagrangian in (chi, u_j, lam_j, Phi) and their t-derivatives
fs = [sp.Function(nm)(t, x) for nm in ('chi', 'u1', 'u2', 'lam1', 'lam2', 'Phi')]
chi_, u1, u2, l1, l2, Phf = fs
ell = sp.symbols('ell', positive=True); Wf = sp.Function('W')
Lloc = (-sp.diff(Phf, x)**2 + sp.diff(Phf - chi_, x)**2 + Wf(sp.diff(u2, x))
        + l1 * (u1 - ell**2 / 2 * sp.diff(u1, x, 2) - chi_) + l2 * (u2 - ell**2 / 2 * sp.diff(u2, x, 2) - u1))
vel = [sp.Symbol(f'v{i}') for i in range(len(fs))]
Lv = Lloc.subs({sp.diff(f, t): v for f, v in zip(fs, vel)})
hess = sp.hessian(Lv, vel)
P("D3 P2 local form: velocity Hessian is zero:", hess == sp.zeros(len(fs)))
# GA: entire function of D^2 only; F^ > 0 for every member on k ell in [0, 1e3]
kk = np.logspace(-4, 3, 2001)
pos = {'GA': bool(np.all(np.exp(-kk[kk < 30]**2 / 2) > 0)),
       'Y1': bool(np.all(1 / (1 + kk**2) > 0)), 'P2': bool(np.all((1 + kk**2 / 2)**-2 > 0)),
       'P4': bool(np.all((1 + kk**2 / 4)**-4 > 0))}
P("D3 F^ > 0 (analytic for GA: exp of a real number; numeric for Y1, P2, P4):", pos)
res['D3_no_time_derivative'] = (not has_t) and hess == sp.zeros(len(fs)); res['D3_Fpos'] = pos

# D4 high-k pencil: omega^2 = rho k^2 / c_F
for nm, Ff in (('GA', sp.exp(-k**2 / 2)), ('Y1', 1 / (1 + k**2)), ('P4', (1 + k**2 / 4)**-4), ('none', sp.Integer(1))):
    om2 = -sp.Symbol('R', positive=True) * k**2 / (k**2 * w * Ff**2)
    P(f"D4 {nm}: omega^2 for rho~ = -R (mu = 0, ell = 1):", sp.simplify(om2), "; k -> oo:", sp.limit(om2.subs(w, 1), k, sp.oo))
res['D4'] = 'unbounded for every low-pass member; bounded unfiltered'


# D5 (the orchestrator's pointer, verified): does a member add a pole?
# The auxiliaries carry no time derivative, so their propagators depend on k only, not on omega: a pole of F^ in k
# (Pp: k^2 = -p/ell^2) is a static screening length ell/sqrt(p), not a propagating mode. The khronon's dispersion
# omega^2(k) = rho k^2 / (w k^2 F^2) is analysed for poles in omega and for poles at real k.
om, kk2 = sp.symbols('omega k2', real=True)
for nm, Fk in (('GA', sp.exp(-kk2 / 2)), ('Y1', 1 / (1 + kk2)), ('P2', (1 + kk2 / 2)**-2), ('P4', (1 + kk2 / 4)**-4)):
    o2 = sp.simplify(sp.Symbol('rho') / (sp.Symbol('w') * Fk**2))
    poles_real = sp.solve(sp.denom(sp.together(o2)), kk2)
    real_pos = [z for z in poles_real if z.is_real and z >= 0]
    Fpoles = sp.solve(sp.denom(sp.together(Fk)), kk2)
    P(f"D5 {nm}: omega^2(k) = {o2}; poles of omega^2 at real k^2 >= 0: {real_pos}; poles of F^ in k^2: {Fpoles} "
      f"(omega-independent: {not Fk.has(om)})")
    res[f'D5_{nm}'] = dict(omega2=str(o2), real_poles=[str(z) for z in real_pos], F_poles=[str(z) for z in Fpoles])
P("D5 reading: no member adds a pole in omega or at real k. Pp's F^ poles sit at k^2 = -p/ell^2 (Yukawa decay of the static"
  " auxiliaries, ell/sqrt(p)); GA's F^ is entire without zeros. Both make 1/F^2 entire, so omega^2 has no pole; for GA"
  " 1/F^2 = exp(k^2 ell^2) grows faster than any polynomial, Pp as k^(4p). The pointer's 'pole' is not a mode.")

json.dump(res, open(os.path.join(HERE, 'sfr1_derive.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'sfr1_derive.out'), 'w').write("\n".join(out) + "\n")
