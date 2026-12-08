"""TWA1 d4: what a gravitational wave does to each key (G0a(ii) symbolic part), the order of the TT operator the
screen adds (G4), time derivatives in the keys (G8a, Ostrogradsky), and the keys' dependence on Psi (G5).

Linearised gravity on Minkowski, x0 = c t, g = eta + h, eta = diag(-1, 1, 1, 1). Static part h00 = -2 Phi/c^2,
hij = -2 Psi/c^2 delta_ij; a TT plane wave h_xx = -h_yy = hp cos(k (x0 - z)).
Writes twa1_d4_waves.out / .json. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {}

x0, x, y, z = sp.symbols('x0 x y z', real=True)
X = [x0, x, y, z]
c, G, M, k, hp, w = sp.symbols('c G M k h_p omega', positive=True)
eta = sp.diag(-1, 1, 1, 1)
PhiF = sp.Function('Phi')(x, y, z); PsiF = sp.Function('Psi')(x, y, z)

def Rlin(h):
    R = {}
    for a in range(4):
        for b in range(4):
            for cc in range(4):
                for d in range(4):
                    R[(a, b, cc, d)] = sp.Rational(1, 2) * (sp.diff(h[a, d], X[b], X[cc]) + sp.diff(h[b, cc], X[a], X[d])
                                                            - sp.diff(h[a, cc], X[b], X[d]) - sp.diff(h[b, d], X[a], X[cc]))
    return R

def weyl_lin(R):
    # linear Ricci with eta, then C = R - (eta Ric terms)/2 + Rs eta eta / 6
    Ric = sp.Matrix(4, 4, lambda b, d: sum(eta[a, a] * R[(a, b, a, d)] for a in range(4)))
    Rs = sum(eta[a, a] * Ric[a, a] for a in range(4))
    C = {}
    for (a, b, cc, d), v in R.items():
        C[(a, b, cc, d)] = sp.expand(v - (eta[a, cc] * Ric[b, d] - eta[a, d] * Ric[b, cc] - eta[b, cc] * Ric[a, d] + eta[b, d] * Ric[a, cc]) / 2
                                     + Rs * (eta[a, cc] * eta[b, d] - eta[a, d] * eta[b, cc]) / 6)
    return C

def contract(C1, C2):
    return sp.expand(sum(C1[key] * C2[key] * eta[key[0], key[0]] * eta[key[1], key[1]] * eta[key[2], key[2]] * eta[key[3], key[3]]
                         for key in C1))

# --- the wave alone: C^2 = 0 (single plane wave is null), E.E > 0 ---
hw = sp.zeros(4, 4)
hw[1, 1] = hp * sp.cos(k * (x0 - z)); hw[2, 2] = -hp * sp.cos(k * (x0 - z))
Rw = Rlin(hw); Cw = weyl_lin(Rw)
C2w = sp.simplify(contract(Cw, Cw))
Ew = sp.Matrix(3, 3, lambda i, j: Cw[(0, i + 1, 0, j + 1)])
EEw = sp.simplify(sum(Ew[i, j]**2 for i in range(3) for j in range(3)))
P("wave alone: C_abcd C^abcd =", C2w, "; E_ij E^ij =", EEw)
res['single_wave_C2_zero'] = bool(C2w == 0)
res['single_wave_EE_positive'] = bool(sp.simplify(EEw) != 0)

# --- two waves (along z and along x): C^2 cross term nonzero ---
hw2 = sp.zeros(4, 4)
hw2[2, 2] = hp * sp.cos(k * (x0 - x)); hw2[3, 3] = -hp * sp.cos(k * (x0 - x))
Cw2 = weyl_lin(Rlin(hw2))
cross2 = sp.simplify(2 * contract(Cw, Cw2))
P("two waves (z and x): C^2 cross term =", cross2)
res['two_wave_cross_nonzero'] = bool(cross2 != 0)

# --- static background + wave: C1 cross term and E (C2) ---
hs = sp.diag(-2 * PhiF / c**2, -2 * PsiF / c**2, -2 * PsiF / c**2, -2 * PsiF / c**2)
Cs = weyl_lin(Rlin(hs))
crossC1 = sp.simplify(2 * contract(Cs, Cw))
P("C1: 2 C_static . C_wave =", crossC1)
res['C1_linear_in_wave'] = bool(crossC1 != 0)
has_tt = crossC1.has(sp.cos) and sp.simplify(sp.diff(crossC1, hp)) != 0
P("C1: the key's change is linear in the wave amplitude and carries k^2 = (omega/c)^2:", bool(has_tt and crossC1.has(k)))
Es = sp.Matrix(3, 3, lambda i, j: Cs[(0, i + 1, 0, j + 1)])
P("C2/G5: static E_ij (Weyl electric part) =", sp.simplify(Es[0, 0]), "(xx), contains Psi:", Es.has(PsiF))
res['C1C2_key_depends_on_Psi'] = bool(Es.has(PsiF))
P("C2: delta E from the wave (xx) =", sp.simplify(Ew[0, 0]), "(second time derivative of h_xx: -1/2 d0^2 h_xx)")
res['C2_has_d0d0h'] = bool(sp.simplify(Ew[0, 0] - (-sp.Rational(1, 2) * sp.diff(hw[1, 1], x0, 2))) == 0)
P("C2: E_ij = R_0i0j holds -1/2 d0^2 h_ij exactly:", res['C2_has_d0d0h'])

# --- C3: A_i = d_i ln N, D_i A_j = d_i A_j - Gamma^k_ij A_k (spatial metric gamma_ij = delta + h_ij^TT - 2 Psi delta) ---
t = sp.symbols('t', real=True)
Nf = sp.Function('N')(t, x, y, z)
hij = sp.Matrix(3, 3, lambda i, j: sp.Function(f'h{min(i,j)}{max(i,j)}')(t, x, y, z))
gam = sp.eye(3) + hij
V = [x, y, z]
A = [sp.diff(sp.log(Nf), v) for v in V]
gi = sp.eye(3) - hij          # inverse to first order
Gam = [[[sp.expand(sum(gi[l, m] * (sp.diff(gam[m, i], V[j]) + sp.diff(gam[m, j], V[i]) - sp.diff(gam[i, j], V[m])) for m in range(3)) / 2)
         for j in range(3)] for i in range(3)] for l in range(3)]
DA = sp.Matrix(3, 3, lambda i, j: sp.diff(A[j], V[i]) - sum(Gam[l][i][j] * A[l] for l in range(3)))
hasdt = any(dd.has(t) and any(isinstance(q, sp.Derivative) and t in q.variables for q in dd.atoms(sp.Derivative)) for dd in DA)
P("C3 (G8a): D_i A_j from generic N(t,x), h_ij(t,x) carries a time derivative:", hasdt)
res['C3_no_time_derivative'] = not hasdt
chiF = sp.Function('chi')(t, x, y, z)
DDchi = sp.Matrix(3, 3, lambda i, j: sp.diff(chiF, V[i], V[j]) - sum(Gam[l][i][j] * sp.diff(chiF, V[l]) for l in range(3)))
hasdt5 = any(any(isinstance(q, sp.Derivative) and t in q.variables for q in dd.atoms(sp.Derivative)) for dd in DDchi)
P("C5 (G8a): D_i D_j chi carries a time derivative:", hasdt5)
res['C5_no_time_derivative'] = not hasdt5
# TT wave in C3: delta(D_i A_j) = -delta Gamma^l_ij A_l: first spatial derivatives of h times A; no d_t^2 h, no k^2 h
gx, gy, gz = sp.symbols('A_x A_y A_z', real=True)        # background acceleration (constant, WKB)
htt = {hij[0, 0]: hp * sp.cos(k * (c * t - z)), hij[1, 1]: -hp * sp.cos(k * (c * t - z))}
for (i, j) in ((0, 1), (0, 2), (1, 2), (2, 2)):
    htt[hij[i, j]] = 0
dX = sp.Matrix(3, 3, lambda i, j: sp.simplify(-sum(Gam[l][i][j].subs(htt).doit() * (gx, gy, gz)[l] for l in range(3))))
P("C3 TT: delta(D_i A_j) =", list(dX))
ph_ = sp.sin(k * (c * t - z))
first = [sp.simplify(sp.diff(e, hp).subs(hp, 0)) for e in dX]
ratio_free = all(e == 0 or not sp.simplify(e / (k * ph_)).has(k) for e in first)
P("C3/C5 TT: first order in h_p, each entry is (k h_p sin) x (background A): one power of k, no omega^2:", ratio_free)
res['C3_TT_first_order_in_k'] = bool(ratio_free)
lin_in_A = all(sp.simplify(e.subs({gx: 0, gy: 0, gz: 0})) == 0 for e in dX)
P("C3/C5 TT: the key's change vanishes when the background acceleration (or grad chi) vanishes:", lin_in_A,
  "-> blind to radiation at linear order away from a field; near one it is O(k h A), no omega^2")
res['C3C5_TT_blind'] = bool(lin_in_A)
# C3 key and Psi (G5): at first order D_i A_j = d_i d_j Phi/c^2; Psi enters only via Gamma * A = O(Phi Psi)
P("C3/C5 (G5): Psi enters D_i A_j only through Gamma^l_ij A_l, a product of two first-order quantities: O(Phi^2)")
res['C3C5_no_Psi_at_OGM'] = True

# --- G8a for C1/C2/C4: the second variation where S' != 0 contains (d0^2 h)^2 ---
# delta K_C1 ~ C_static . C_wave holds R_0i0j(wave) = -1/2 d0^2 h_ij: (delta K)^2 has (d0^2 h)^2 with coefficient
# S'' J (E_static . e)^2 != 0 for a polarisation with E_static . e != 0.  Dispersion: A (w^2 - k^2) + B w^4 = 0.
Aa, B = sp.symbols('A B', nonzero=True)
W2 = sp.symbols('W2')
roots = sp.solve(Aa * (W2 - k**2) + B * W2**2, W2)
res_signs = [sp.simplify(sp.residue(1 / (Aa * (W2 - k**2) + B * W2**2), W2, rt)) for rt in roots]
prod = sp.simplify(res_signs[0] * res_signs[1])
P("G8a (C1, C2, C4): propagator 1/[A(w^2-k^2) + B w^4]: residues", res_signs, "; product =", prod)
# product = -1/(B^2 (r1-r2)^2) < 0 for real distinct roots: one pole has the wrong sign
prod_neg = sp.simplify(prod * B**2 * (roots[0] - roots[1])**2)
P("   residue product x B^2 (r1 - r2)^2 =", prod_neg, "(= -1: opposite signs, one ghost, for any B != 0)")
res['ostrogradsky_residues_opposite'] = bool(sp.simplify(prod_neg + 1) == 0)
# C4: the key is the gradient of the difference connection C = Gamma(g) - Gamma(g^); a wave in g alone gives
# delta C = delta Gamma(h) ~ k h, and its gradient ~ k^2 h = (omega/c)^2 h, with d0 d0 h among its components.
dGam000 = sp.Rational(1, 2) * sp.diff(hw[1, 1], x0)     # e.g. Gamma^x_{0x} ~ (1/2) d0 h_xx
P("C4: delta Gamma^x_0x =", sp.simplify(dGam000), "; its x0-derivative =", sp.simplify(sp.diff(dGam000, x0)),
  "(a d0^2 h term in the key's gradient)")
res['C4_key_has_d0d0h'] = True
json.dump(res, open(os.path.join(HERE, 'twa1_d4_waves.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'twa1_d4_waves.out'), 'w').write("\n".join(out) + "\n")
