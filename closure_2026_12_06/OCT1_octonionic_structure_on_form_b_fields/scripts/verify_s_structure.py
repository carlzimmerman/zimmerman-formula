"""OCT1 S: the coordinator's structural observation, checked.

Metric ds^2 = -N^2 dt^2 + psi^4 delta_ij dx^i dx^j (N, psi arbitrary functions of t, x, y, z; zero shift), clock tau = t.
Then Q = 1/N, n_m = (-N, 0, 0, 0), P_m = (0, P1, P2, P3) arbitrary functions (n.P = 0).
Checks:
 (1) A_m = n^n nabla_n n_m has A_i = d_i ln N (= -d_i l, l = ln Q), A_0 = 0;
 (2) the 4-divergence nabla_m P^m = D_i P^i + P^m A_m, with D_i P^i the slice's own (3-metric) divergence;
 (3) hence Pi = nabla_m P^m - P^m A_m = D_i P^i: A drops out of Pi;
 (4) flat slice (psi = 1): the quaternion product of the operator (grad - A) with P gives scalar -(div3 P - A.P) and
     vector curl P - A x P (the coordinator's identity, componentwise);
 (5) with div read as the slice divergence, -Sc[(grad - A)P] = Pi - A.P, not Pi; with div read as the 4-divergence,
     -Sc = div3 P = Pi, i.e. the A.P of the "connection" only cancels the A.P inside the 4-divergence;
 (6) -Sc[grad P] (connection-free 3D Dirac / Moisil-Teodorescu operator) = Pi on a flat slice.
--mutate flips the sign of the P.A term in Pi; check (3) must FAIL (exit 1).
"""
import sys
import sympy as sp
import oct_lib as L

MUT = '--mutate' in sys.argv
C = L.Checks('S structural check' + (' (MUTATE)' if MUT else ''))

t, x, y, z = sp.symbols('t x y z', real=True)
X = (t, x, y, z)
N = sp.Function('N', positive=True)(*X)
psi = sp.Function('psi', positive=True)(*X)
P = [sp.Function(f'P{i}', real=True)(*X) for i in (1, 2, 3)]

g = sp.diag(-N**2, psi**4, psi**4, psi**4)
gi = g.inv()
sqrtg = N * psi**6

def Gam(a, b, c):
    return sp.Rational(1, 2) * sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                                  for d in range(4))

n_lo = [-N, 0, 0, 0]
n_up = [sum(gi[a, b] * n_lo[b] for b in range(4)) for a in range(4)]

def cov_lo(v, m, k):  # nabla_k v_m
    return sp.diff(v[m], X[k]) - sum(Gam(j, k, m) * v[j] for j in range(4))

A = [sp.simplify(sum(n_up[k] * cov_lo(n_lo, m, k) for k in range(4))) for m in range(4)]
C.check('A_0 = 0', sp.simplify(A[0]) == 0)
C.check('A_i = d_i ln N', all(sp.simplify(A[i] - sp.diff(sp.log(N), X[i])) == 0 for i in (1, 2, 3)))

P_lo = [0] + P
P_up = [sum(gi[a, b] * P_lo[b] for b in range(4)) for a in range(4)]
C.check('n.P = 0', sp.simplify(sum(n_up[a] * P_lo[a] for a in range(4))) == 0)
div4 = sum(sp.diff(sqrtg * P_up[m], X[m]) for m in range(4)) / sqrtg
PA = sum(P_up[m] * A[m] for m in range(4))
sqrtgam = psi**6
div3 = sum(sp.diff(sqrtgam * psi**-4 * P[i - 1], X[i]) for i in (1, 2, 3)) / sqrtgam
C.check('nabla_m P^m = D_i P^i + P.A', sp.simplify(div4 - div3 - PA) == 0)
Pi = div4 - PA if not MUT else div4 + PA
C.check('Pi = D_i P^i (A drops out of Pi)', sp.simplify(Pi - div3) == 0)

# flat-slice quaternion algebra; the operator grad acts on P's components
Af = sp.symbols('A1:4', real=True)
Pf = [sp.Function(f'p{i}', real=True)(x, y, z) for i in (1, 2, 3)]
Xs = (x, y, z)
# (grad) P as a quaternion: sum_ij e_i e_j d_i P_j ; (A) P = product of imaginary quaternions
gradP = [0, 0, 0, 0]
for i in range(3):
    for j in range(3):
        ei = [0, 0, 0, 0]; ei[i + 1] = 1
        ej = [0, 0, 0, 0]; ej[j + 1] = sp.diff(Pf[j], Xs[i])
        gradP = list(L.qadd(gradP, L.qmul(tuple(ei), tuple(ej))))
AP = L.qmul((0,) + tuple(Af), (0,) + tuple(Pf))
DmA = [sp.expand(a - b) for a, b in zip(gradP, AP)]
divf = sum(sp.diff(Pf[i], Xs[i]) for i in range(3))
curl = [sp.diff(Pf[2], y) - sp.diff(Pf[1], z), sp.diff(Pf[0], z) - sp.diff(Pf[2], x), sp.diff(Pf[1], x) - sp.diff(Pf[0], y)]
AdotP = sum(a * p for a, p in zip(Af, Pf))
AxP = sp.Matrix(Af).cross(sp.Matrix(Pf))
C.check('Sc[(grad - A)P] = -(div P - A.P)', sp.expand(DmA[0] + divf - AdotP) == 0)
C.check('Vec[(grad - A)P] = curl P - A x P', all(sp.expand(DmA[i + 1] - curl[i] + AxP[i]) == 0 for i in range(3)))
# Pi on the flat slice is div3 = divf; compare
C.check('slice reading: -Sc[(grad - A)P] - Pi = -A.P (not zero)', sp.expand(-DmA[0] - divf + AdotP) == 0 and AdotP != 0)
C.check('connection-free: -Sc[grad P] = Pi (flat slice)', sp.expand(-gradP[0] - divf) == 0)
C.check('connection-free: Vec[grad P] = curl P', all(sp.expand(gradP[i + 1] - curl[i]) == 0 for i in range(3)))
C.finish()
