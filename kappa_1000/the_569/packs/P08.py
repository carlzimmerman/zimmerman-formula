"""Pack P08: the small computations. Standard library only; prints the same each time."""
from math import *
from fractions import Fraction as F

def root(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = (a+b)/2
        if (f(m) > 0) == (fa > 0): a = m
        else: b = m
    return (a+b)/2
QK = sqrt(8*pi/3)            # a0 = q c H_L gives kappa = q*QK

# T183: lattice step y = b/R from: energy of the screening dislocations = rho_DE c^2
y = root(lambda y: y - log(2/y)/(12*pi), 0.01, 1)
print('T183 step over radius y = %.5f, q = 1/(2 pi y) = %.4f, kappa = %.4f' % (y, 1/(2*pi*y), QK/(2*pi*y)))

# T189: Z(N) = int dD exp(-N w), w = -ln(1-D) - D, is e^N N!/N^(N+1): the Stirling series.
# ln of it has the terms B_2k/(2k(2k-1)); exponentiate and look at the late terms.
M = 60
B = [F(0)]*(M+2); B[0] = F(1)
for m in range(1, M+2):
    s = F(0); c = 1
    for k in range(m):
        s += c*B[k]; c = c*(m+1-k)//(k+1)
    B[m] = -s/(m+1)
l = [F(0)]*(M+1)
for k in range(1, M//2+1): l[2*k-1] = B[2*k]/(2*k*(2*k-1))
a = [F(1)]+[F(0)]*M
for n in range(1, M+1): a[n] = sum(j*l[j]*a[n-j] for j in range(1, n+1))/n
for n in (21, 41, 57):       # singularities at +-iA: a[n+2]/a[n] -> -n(n+1)/A^2
    r = float(a[n+2]/a[n]); print('T189 n = %d: ratio of late terms %.3f (negative: the singularities are imaginary), A = %.5f, 2 pi = %.5f' % (n, r, sqrt(-n*(n+1)/r), 2*pi))
N = 2.0; h = 1e-4            # direct check of the closed form
Z = sum(exp(N*(log(1-D)+D)) for D in (1-(i+.5)*h for i in range(int(40/h))))*h
print('T189 check at N = 2: integral %.6f, closed form %.6f' % (Z, exp(N)*gamma(N+1)/N**(N+1)))

# T198: edge theorem with background rho_DE, region filling the patch:
# 3/(2 q^2) = E - ln(1+E), D = 1/(2q), E = D/(1-D) = 1/(2q-1)
f = lambda q: 1.5/q**2 - (1/(2*q-1) - log(1+1/(2*q-1)))
q = root(f, 0.5001, 5)
signs = [f(0.5001+i*0.001) > 0 for i in range(20000)]
print('T198 q = %.5f, kappa = %.5f, edge strength E = %.4f, changes of sign for q up to 20: %d' % (q, q*QK, 1/(2*q-1), sum(signs[i] != signs[i+1] for i in range(len(signs)-1))))

# T177, T196: two waves (speeds 0.95 and 1.05) mixed by m2 (1+cos Gx) (1 -1; -1 1):
# lowest branch at small wavenumber k, by inverse iteration on the Bloch matrix
def low(k, m2, n=6):
    d = 2*(2*n+1); A = [[0.0]*d for _ in range(d)]
    for i in range(2*n+1):
        for s in (0, 1):
            A[2*i+s][2*i+s] += ((0.95, 1.05)[s]*(k+i-n))**2
            for t in (0, 1):
                g = m2 if s == t else -m2
                A[2*i+s][2*i+t] += g
                for j in (i-1, i+1):
                    if 0 <= j <= 2*n: A[2*i+s][2*j+t] += g/2
    v = [1.0]*d; lam = 0
    for _ in range(30):
        Mx = [r[:]+[x] for r, x in zip(A, v)]
        for c in range(d):
            p = max(range(c, d), key=lambda r: abs(Mx[r][c])); Mx[c], Mx[p] = Mx[p], Mx[c]
            for r in range(c+1, d):
                u = Mx[r][c]/Mx[c][c]
                if u: Mx[r] = [x-u*z for x, z in zip(Mx[r], Mx[c])]
        w = [0.0]*d
        for r in range(d-1, -1, -1): w[r] = (Mx[r][d]-sum(Mx[r][c]*w[c] for c in range(r+1, d)))/Mx[r][r]
        nn = sqrt(sum(x*x for x in w)); lam = 1/nn; v = [x/nn for x in w]
    return sqrt(lam)
for m2 in (0.01, 0.1, 0.586**2, 1, 10, 100):
    print('T177/T196 mixing %.4g: speed of the common wave %.5f (bound: not below 0.95)' % (m2, low(0.02, m2)/0.02))

# sizes, SI, rounded; H_L from a dark energy density of 5.8e-27 kg/m^3
G, c, hb = 6.674e-11, 2.998e8, 1.0546e-34
rho = 5.8e-27; H = sqrt(8*pi*G*rho/3); tP = sqrt(hb*G/c**5)
print('H_L = %.3g /s; T176 central charge pi/(tP H)^2 = %.1e; T187 cells %.1e; T189 N at a0 = c H_L: %.1e; T199 (c/H_L)/Planck length = %.1e'
      % (H, pi/(tP*H)**2, 1/(4*pi*(tP*H)**2), 1/(4*pi*(tP*H)**2), 1/(tP*H)))
D4 = (16*pi**2*rho*c**2*(hb*c)**3)**0.25
print('T180 gap %.2g eV, Planck energy over gap = %.2g' % (D4/1.602e-19, sqrt(hb*c**5/G)/D4))
print('T185 s0 = %.4f, q per x = %.3f' % (0.915966/(2*pi)+log(2)/8, (0.915966/(2*pi)+log(2)/8)/(pi*0.0071)))
