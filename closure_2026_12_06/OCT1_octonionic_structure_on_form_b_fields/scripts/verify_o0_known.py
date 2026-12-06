"""OCT1 O0: known answers before any candidate.

(i) Cayley-Dickson octonions: alternative, Moufang, norm multiplicative, conj anti-automorphism, NOT associative,
    associator of basis units e1, e2, e4 non-zero; 7 imaginary units square to -1 and anticommute.
(ii) imaginary quaternions: u v = -u.v + u x v componentwise.
(iii) KDL1 identity: a0 = kappa sqrt(G rho), Lambda = 8 pi G rho  =>  a0^2 / Lambda = kappa^2 / (8 pi); kappa = 1/2 iff
      I1 = 1/(32 pi).
--mutate plants a sign error in the doubling (the conj on d dropped) and must exit 1.
"""
import sys
import sympy as sp
import oct_lib as L

MUT = '--mutate' in sys.argv
C = L.Checks('O0 known answers' + (' (MUTATE)' if MUT else ''))

if MUT:
    def omul(x, y):
        a, b, c, d = x[:4], x[4:], y[:4], y[4:]
        left = L.qsub(L.qmul(a, c), L.qmul(d, b))           # planted: conj(d) -> d
        right = L.qadd(L.qmul(d, a), L.qmul(b, L.qconj(c)))
        return tuple(sp.expand(t) for t in left + right)
    L.omul = omul

x, y, z = L.osym('x'), L.osym('y'), L.osym('z')
zero = (0,) * 8

# alternativity
C.check('left alternative (x x) y = x (x y)', L.oassoc(x, x, y) == zero)
C.check('right alternative (y x) x = y (x x)', L.oassoc(y, x, x) == zero)
# norm multiplicative
C.check('|x y|^2 = |x|^2 |y|^2', sp.expand(L.onorm2(L.omul(x, y)) - L.onorm2(x) * L.onorm2(y)) == 0)
# Moufang: z (x (z y)) = ((z x) z) y
m1 = L.omul(z, L.omul(x, L.omul(z, y)))
m2 = L.omul(L.omul(L.omul(z, x), z), y)
C.check('Moufang z(x(zy)) = ((zx)z)y', all(sp.expand(a - b) == 0 for a, b in zip(m1, m2)))
# non-associative
e = [L.basis(i) for i in range(8)]
ass = L.oassoc(e[1], e[2], e[4])
C.check('associator [e1, e2, e4] non-zero', any(t != 0 for t in ass))
print('   [e1,e2,e4] =', ass)
C.check('not associative for generic x, y, z', L.oassoc(x, y, z) != zero)
# imaginary units
ok = all(L.omul(e[i], e[i]) == tuple(-1 if k == 0 else 0 for k in range(8)) for i in range(1, 8))
ok = ok and all(tuple(sp.expand(a + b) for a, b in zip(L.omul(e[i], e[j]), L.omul(e[j], e[i]))) == zero
                for i in range(1, 8) for j in range(1, 8) if i != j)
C.check('e_i^2 = -1 and e_i e_j = -e_j e_i (i != j)', ok)

# (ii) imaginary quaternion product
u = sp.symbols('u1:4', real=True)
v = sp.symbols('v1:4', real=True)
pq = L.qmul((0,) + u, (0,) + v)
dot = sum(a * b for a, b in zip(u, v))
crs = sp.Matrix(u).cross(sp.Matrix(v))
C.check('u v = -u.v + u x v', sp.expand(pq[0] + dot) == 0 and all(sp.expand(pq[i + 1] - crs[i]) == 0 for i in range(3)))

# (iii) KDL1 identity
kap, G, rho = sp.symbols('kappa G rho', positive=True)
a0 = kap * sp.sqrt(G * rho)
Lam = 8 * sp.pi * G * rho
I1 = sp.simplify(a0**2 / Lam)
C.check('I1 = kappa^2/(8 pi)', sp.simplify(I1 - kap**2 / (8 * sp.pi)) == 0)
C.check('kappa = 1/2  <=>  I1 = 1/(32 pi)', sp.simplify(I1.subs(kap, sp.Rational(1, 2)) - 1 / (32 * sp.pi)) == 0)
C.finish()
