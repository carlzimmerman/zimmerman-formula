"""ECS2R check B: why 'fall-off r^(-1/2) at least' has to be read as square-summable. Flat space written in the coordinates
x -> x + Y(x), Y of degree 1/2: its metric falls off exactly like r^(-1/2), R = 0, and the energy integral is not 0.
Claim by hand: energy = (1/32 pi) Int_(unit sphere) |Y|^2. Exact for Y = a r^(1/2) n, and by numbers for an uneven Y."""
import sympy as sp, numpy as np
x = sp.symbols('x1:4', real=True); r = sp.sqrt(sum(c**2 for c in x)); a = sp.symbols('a', positive=True)
def energy_density(Y):                       # (d_j g_ij - d_i g_jj) n_i r^2 / (16 pi)
    J = sp.Matrix(3,3,lambda i,j: (1 if i==j else 0) + sp.diff(Y[i],x[j])); g = J.T*J
    return sum((sum(sp.diff(g[i,j],x[j]) for j in range(3)) - sp.diff(sum(g[j,j] for j in range(3)),x[i]))*x[i]/r for i in range(3))*r**2/(16*sp.pi)
s = sp.symbols('s', positive=True)
e = energy_density([a*c/r**sp.Rational(1,2) for c in x]).subs({x[0]:0,x[1]:0,x[2]:s})
print("even Y = a r^(1/2) n: energy through the sphere r = s :", sp.simplify(4*sp.pi*e), "; far away:", sp.limit(4*sp.pi*e, s, sp.oo), " hand: a^2/8")
# uneven case
n1,n2,n3 = [c/r for c in x]; Phi = [0.3*n1*n2+0.2*n3, 0.5*n3**2-0.1, 0.4*n1-0.7*n2*n3*n1]
Y = [sp.sqrt(r)*P for P in Phi]
F = sp.lambdify(x, energy_density(Y), 'numpy'); P2 = sp.lambdify(x, sum(P**2 for P in Phi), 'numpy')
c,w = np.polynomial.legendre.leggauss(24); ph = np.arange(48)*2*np.pi/48; C,PH = np.meshgrid(c,ph,indexing='ij'); W = w[:,None]*(2*np.pi/48)
S = np.sqrt(1-C**2); n = (S*np.cos(PH),S*np.sin(PH),C)
hand = np.sum(W*P2(*n))/(32*np.pi)
for R in (1e2,1e4,1e6):
    print("uneven Y, r = %.0e: energy integral %.8f ; hand %.8f" % (R, np.sum(W*F(*[R*k for k in n])), hand))
