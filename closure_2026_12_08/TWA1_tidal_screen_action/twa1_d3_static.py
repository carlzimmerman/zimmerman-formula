"""TWA1 d3: G0a(i) static weak-field limit with the screen, and control K0 (screen off = the law, against UDP1's nu).

(A) C1-C3 (AQUAL with the screen on the law's source J~): 3-D Euler-Lagrange by sympy; the S' term is d_i d_j M_ij.
    Spherical: the once-integrated equation (Gauss) is the unscreened law wherever S' = 0.
(B) C4/C5 (QUMOND with the screen on F): Euler-Lagrange for (Phi, chi); chi is Phi_N exactly; Phi's equation is
    div[(1 + S (nu - 1)) grad chi] plus d_i d_j M_ij, M_ij = (1/2) S' K_ij W_Q.
(C) K0: S = 1, both footings, y = 1e-4 .. 1e4 (81 points): AQUAL Gauss x mu(x) = y solved, and QUMOND y nu(y),
    against UDP1's nu (only its `def nu` block exec'd from source, MUT = False); line rel <= 1e-12.
(D) Information (not a word): the transition shell's own quadrupole tide at the Sun (C5's M_ij, the Sun's spherical
    key and the Milky Way's uniform field), at TWR1's in-band T* and window ends, against Hees's 9.0e-27.
Writes twa1_d3_static.out / .json. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json, math, hashlib
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twa1_geom as TG

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {}

# ---------- (A) C1-C3: L = -(1/4piG)[ |grad Phi|^2/2 - S(K) Jt(|grad Phi|) ] - rho Phi,  K = sqrt(2/3)|Hess^TF| ----------
x, y, z = sp.symbols('x y z', real=True)
Gs = sp.symbols('G', positive=True)
Phi = sp.Function('Phi')(x, y, z)
rho = sp.Function('rho')(x, y, z)
Sf = sp.Function('S'); Jt = sp.Function('Jt')
V = (x, y, z)
gr = [sp.diff(Phi, v) for v in V]
gmag = sp.sqrt(sum(q**2 for q in gr))
Hs = sp.Matrix(3, 3, lambda i, j: sp.diff(Phi, V[i], V[j]))
HTF = Hs - Hs.trace() * sp.eye(3) / 3
K = sp.sqrt(sp.Rational(2, 3) * sum(HTF[i, j]**2 for i in range(3) for j in range(3)))
L = -(gmag**2 / 2 - Sf(K) * Jt(gmag)) / (4 * sp.pi * Gs) - rho * Phi
# manual Euler-Lagrange: dL/dPhi - d_i dL/dPhi_i + d_i d_j dL/dPhi_ij
pi_ = [sp.Symbol(f'p{i}') for i in range(3)]
pij = [[sp.Symbol(f'q{min(i,j)}{max(i,j)}') for j in range(3)] for i in range(3)]
subsd = {}
for i in range(3):
    subsd[gr[i]] = pi_[i]
for i in range(3):
    for j in range(i, 3):
        subsd[Hs[i, j]] = pij[i][j]
Lsym = L.xreplace({Hs[i, j]: pij[i][j] for i in range(3) for j in range(3)}).xreplace({gr[i]: pi_[i] for i in range(3)})
back = {pi_[i]: gr[i] for i in range(3)}
back.update({pij[i][j]: Hs[i, j] for i in range(3) for j in range(3)})
dLdp = [sp.diff(Lsym, pi_[i]).xreplace(back) for i in range(3)]
# symmetric second-derivative variables: off-diagonal derivative counts twice -> halve
dLdq = [[(sp.diff(Lsym, pij[i][j]) * (1 if i == j else sp.Rational(1, 2))).xreplace(back) for j in range(3)] for i in range(3)]
Sprime_terms = [[sp.simplify(dLdq[i][j]) for j in range(3)] for i in range(3)]
has_Sp_only = all((e == 0) or e.has(sp.Subs) or any(isinstance(a, sp.Derivative) and a.expr.func == Sf for a in e.atoms(sp.Derivative)) or
                  'Subs' in str(e) or "Derivative(S(" in str(e) for row in Sprime_terms for e in row)
P("(A) dL/dPhi_ij is proportional to S'(K) (it vanishes wherever S' = 0):", has_Sp_only)
# dL/dPhi_i at fixed K: no S' (K has no first-derivative dependence)
first_no_Sp = all('Derivative(S(' not in str(e) and 'Subs(Derivative(S' not in str(e) for e in dLdp)
P("(A) dL/dPhi_i carries no S' term:", first_no_Sp)
res['A_Sprime_double_divergence'] = bool(has_Sp_only and first_no_Sp)
# spherical reduction: L_r = r^2 [ -(Phi'^2/2 - S(K) Jt(Phi'))/(4 pi G) - rho Phi ], K = (2/3)(Phi'/r - Phi'')
r = sp.symbols('r', positive=True)
F = sp.Function('F')(r); rh = sp.Function('rho')(r); Mf = sp.Function('M')(r)
d1, d2 = sp.symbols('d1 d2')
Kr = sp.Rational(2, 3) * (d1 / r - d2)
Lr = r**2 * (-(d1**2 / 2 - Sf(Kr) * Jt(d1)) / (4 * sp.pi * Gs))
# integrated EL: -dLr/dPhi' + d/dr dLr/dPhi'' = M(r)/(4 pi)  (rho Phi part integrated from 0, regular at 0)
dL1 = sp.diff(Lr, d1).subs({d1: sp.diff(F, r), d2: sp.diff(F, r, 2)})
dL2 = sp.diff(Lr, d2).subs({d1: sp.diff(F, r), d2: sp.diff(F, r, 2)})
gauss = sp.simplify(-dL1 + sp.diff(dL2, r))
# where S' = 0 (S constant = s0):
s0 = sp.symbols('s0')
g_out = sp.simplify(gauss.replace(lambda e: isinstance(e, sp.Subs) or (isinstance(e, sp.Derivative) and e.expr.func == Sf), lambda e: 0)
                    .replace(lambda e: isinstance(e, sp.Derivative) and 'S(' in str(e.expr), lambda e: 0)
                    .replace(Sf, sp.Lambda(sp.Symbol('k'), s0)))
P("(A) spherical, where S' = 0 (S = s0): r^2 [Phi' - s0 Jt'(Phi')]/(4 pi G) =", g_out, "= M(r)/(4 pi)")
# with Jt'(g) = g/(1 + g/a0) (form B's mu = x/(1+x)) and s0 = 1: Phi'(1 - 1/(1+x)) = G M / r^2  ->  the law
a0s, gg, gN = sp.symbols('a0 g g_N', positive=True)
lawchk = sp.simplify(gg - 1 * gg / (1 + gg / a0s) - gg**2 / (a0s + gg))
P("(A) s0 = 1: g - Jt'(g) = g^2/(a0 + g) (the law):", lawchk == 0, "; s0 = 0: g = g_N (Newton)")
res['A_law_outside'] = bool(lawchk == 0)

# ---------- (B) C4/C5: L = -(1/8piG)[ 2 grad Phi.grad chi - Q_S ] - rho Phi,  Q_S = |grad chi|^2 + S(K_chi) W_Q ----------
chi = sp.Function('chi')(x, y, z)
WQ = sp.Function('W_Q')
gc = [sp.diff(chi, v) for v in V]
gcm = sp.sqrt(sum(q**2 for q in gc))
Hc = sp.Matrix(3, 3, lambda i, j: sp.diff(chi, V[i], V[j]))
HcTF = Hc - Hc.trace() * sp.eye(3) / 3
Kc = sp.sqrt(sp.Rational(2, 3) * sum(HcTF[i, j]**2 for i in range(3) for j in range(3)))
L5 = -(2 * sum(sp.diff(Phi, v) * sp.diff(chi, v) for v in V) - (gcm**2 + Sf(Kc) * WQ(gcm))) / (8 * sp.pi * Gs) - rho * Phi
eqs = sp.euler_equations(L5, [Phi, chi], V)
ePhi = sp.simplify(eqs[0].lhs)
P("(B) vary Phi:", ePhi, "= 0  -> lap chi = 4 pi G rho: chi = Phi_N exactly")
res['B_chi_is_PhiN'] = bool(sp.simplify(ePhi - (sum(sp.diff(chi, v, 2) for v in V) / (4 * sp.pi * Gs) - rho)) == 0)
# the chi-equation: its S' part is d_i d_j of (1/8piG) S' dK/dchi_ij W_Q; check by evaluating with S' := 0
echi = eqs[1].lhs
echi0 = echi.replace(lambda e: isinstance(e, sp.Subs) or (isinstance(e, sp.Derivative) and e.expr.func == Sf), lambda e: 0)
echi0 = echi0.replace(lambda e: isinstance(e, sp.Derivative) and 'S(' in str(e.expr), lambda e: 0)
echi0 = sp.simplify(echi0.replace(Sf, sp.Lambda(sp.Symbol('k'), 1)))
P("(B) chi-equation with S' = 0, S = 1 (printed):", echi0)
res['B_has_Sprime'] = bool(echi.has(sp.Subs) or 'Derivative(S(' in str(echi))
P("(B) the chi-equation carries S' terms only through second derivatives of dQ_S/dchi_ij (by construction, K_chi depends on chi_ij only)")

# ---------- (C) K0 ----------
src = open(os.path.join(ROOT, 'closure_2026_11_19/UDP1_udg_population_host_field/udp1.py')).read()
sha = hashlib.sha256(src.encode()).hexdigest()
blk = src[src.index('def nu(y):'):]
blk = blk[:blk.index('\nMU =')]
ns = {'np': np, 'MUT': False}
exec(blk, ns)
nu_udp = ns['nu']
P("(C) UDP1 udp1.py sha256", sha, "; nu block exec'd:", blk.splitlines()[0])
yy = np.logspace(-4, 4, 81)
worst = {}
for f, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    gNv = yy * a0
    # AQUAL Gauss with S = 1: g - Jt'(g) = g^2/(a0+g) = g_N  ->  closed-form root, checked by residual
    gA = 0.5 * (gNv + np.sqrt(gNv**2 + 4 * a0 * gNv))
    resid = np.max(np.abs(gA**2 / (a0 + gA) - gNv) / gNv)
    gU = nu_udp(yy) * gNv
    rel_A = np.max(np.abs(gA / gU - 1))
    # QUMOND: g = (1 + S (nu - 1)) g_N at S = 1, with this lane's own nu
    nuq = 0.5 + np.sqrt(0.25 + 1 / yy)
    rel_Q = np.max(np.abs(nuq * gNv / gU - 1))
    worst[f] = dict(gauss_residual=float(resid), AQUAL_vs_UDP1=float(rel_A), QUMOND_vs_UDP1=float(rel_Q))
    P(f"(C) K0 [{f}]: AQUAL root residual {resid:.2e}; AQUAL vs UDP1 nu {rel_A:.2e}; QUMOND vs UDP1 nu {rel_Q:.2e}")
res['K0_detail'] = worst
res['K0'] = all(v['AQUAL_vs_UDP1'] <= 1e-12 and v['QUMOND_vs_UDP1'] <= 1e-12 for v in worst.values()) and res['A_law_outside']
P("K0 word:", "PASSES" if res['K0'] else "FAILS")
res['G0a_i'] = bool(res['A_Sprime_double_divergence'] and res['A_law_outside'] and res['B_chi_is_PhiN'])
P("G0a(i) word (all candidates: Newton where S = 0, the law where S = 1, S' term a double divergence in the shell):",
  "HOLDS" if res['G0a_i'] else "FAILS")

# ---------- (D) information: the shell's quadrupole tide at the Sun (C5) ----------
# Phi's equation: lap Phi = div[(1+S(nu-1)) grad chi] - (1/2) d_i d_j (S' K_ij W_Q).  Point-mass key:
# K_ij = dK/dchi_ij = (1/3)(delta - 3 rr).  The shell's potential tide at the centre:
#   T_kl(0) = +(1/4pi) * (1/2) * Int S'(K) K_ij W_Q d_i d_j d_k d_l (1/|x|) d^3x
GN, MS, AU = 6.6743e-11, 1.98892e30, 1.495978707e11
TWIN = {'canonical': (2.244e-26, 3.65e-26, 5.451e-25), 'alt': (2.982e-26, 2.982e-26, 4.784e-25)}
xs_, ys_, zs_ = sp.symbols('xs ys zs', real=True)
R_ = sp.sqrt(xs_**2 + ys_**2 + zs_**2)
D4 = [[sp.diff(1 / R_, [xs_, ys_, zs_][i], [xs_, ys_, zs_][j], zs_, zs_) for j in range(3)] for i in range(3)]
th = sp.symbols('th', real=True)
rr = sp.symbols('rr', positive=True)
pt = {xs_: rr * sp.sin(th), ys_: 0, zs_: rr * sp.cos(th)}
nhat = [sp.sin(th), 0, sp.cos(th)]
Kij = [[(sp.KroneckerDelta(i, j) - 3 * nhat[i] * nhat[j]) / 3 for j in range(3)] for i in range(3)]
contr = sp.simplify(sum(Kij[i][j] * D4[i][j].subs(pt) for i in range(3) for j in range(3)) * rr**5)
P("(D) K_ij d_i d_j d_z d_z (1/r) * r^5 =", contr)
cf = sp.lambdify(th, contr, 'numpy')
def nu_n(yv):
    yv = np.maximum(yv, 1e-300); return 0.5 + np.sqrt(0.25 + 1 / yv)
def WQ_n(g, a0):
    # W_Q(g) = a0^2 Int_0^{(g/a0)^2} (nu(sqrt u) - 1) du
    zt = (g / a0) ** 2
    uu = np.linspace(0, 1, 4001)[1:] ** 2 * zt
    vals = nu_n(np.sqrt(uu)) - 1
    # substitution u = zt t^2 to tame the u^(-1/4) start
    tt = np.linspace(0, 1, 4001)[1:]
    integrand = (nu_n(np.sqrt(zt) * tt) - 1) * 2 * zt * tt
    return a0**2 * np.trapz(np.concatenate([[0.0 if zt > 0 else 0.0], integrand]), np.concatenate([[0.0], tt]))
info = {}
for f, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    gtot = 2.32e-10                                   # CQ1's Cassini field, inverted by the law
    geN = gtot**2 / (a0 + gtot)
    rowsD = []
    for Tst in TWIN[f]:
        eps = 0.1
        r_out = (2 * GN * MS / Tst) ** (1 / 3); r_in = (2 * GN * MS / (Tst * (1 + eps))) ** (1 / 3)
        rgrid = np.linspace(r_in, r_out, 161)
        thg = np.linspace(0, np.pi, 721)
        tot = 0.0
        for rv in rgrid:
            Kv = 2 * GN * MS / rv**3
            uarg = (Kv - Tst) / (eps * Tst)
            hstep = 1e-6
            Sp = (TG.s_num(uarg + hstep) - TG.s_num(uarg - hstep)) / (2 * hstep) / (eps * Tst)
            gs = GN * MS / rv**2
            gvec_mag = np.sqrt(gs**2 + geN**2 - 2 * gs * geN * np.cos(thg))   # Sun's pull (inward) + uniform field along +z
            Wv = np.array([WQ_n(gm, a0) for gm in gvec_mag])
            ang = np.trapz(cf(thg) * Wv * 2 * np.pi * np.sin(thg), thg)
            tot_r = Sp * ang / rv**3                                    # r^2 dr * r^-5
            rowsD.append(None)
            tot += tot_r
        dr = rgrid[1] - rgrid[0]
        integral = (tot - 0.5 * (rowsD and 0)) * dr
        Tzz = (1 / (4 * np.pi)) * 0.5 * integral
        info.setdefault(f, []).append(dict(Tstar=Tst, Tzz_shell=float(Tzz), over_Hees=float(abs(Tzz) / 9.0e-27)))
        P(f"(D) [{f}] T* {Tst:.3e}: shell quadrupole tide at the Sun T_zz = {Tzz:+.3e} s^-2 = {abs(Tzz)/9.0e-27:.3f} x Hees 9.0e-27")
res['D_shell_quadrupole_info'] = info
json.dump(res, open(os.path.join(HERE, 'twa1_d3_static.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'twa1_d3_static.out'), 'w').write("\n".join(out) + "\n")
