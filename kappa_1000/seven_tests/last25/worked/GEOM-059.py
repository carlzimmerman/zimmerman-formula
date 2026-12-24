# GEOM-059: bending of a closed sheet. Convention: energy = (k/2) Int (2H)^2 dA. k = beta c^6/(G a0), tension t = gamma a0 c^2/G.
from math import pi, sqrt, sin, cos
def ell(c, n=20000):       # spheroid with half-axes 1, 1, c
    t = 0; h = pi/n
    for i in range(n):
        th = (i+.5)*h; g = sqrt(cos(th)**2+c*c*sin(th)**2)
        k1 = c/g**3; k2 = c/g
        t += .5*(k1+k2)**2*2*pi*sin(th)*g*h
    return t
print("1. Bending energy / k: 8 pi = %.4f. Spheroids c = 0.5, 1, 1.001, 2: %s" % (8*pi, ", ".join("%.4f" % ell(c) for c in (.5, 1, 1.001, 2))))
print("   sphere of any size the same; crossing itself needs 16 pi = %.4f or more (Li-Yau)" % (16*pi))
print("2. With tension: energy 4 pi R^2 t + 8 pi k falls all the way to R = 0: no resting radius.")
print("3. Crossover radius^2 = k/t; extra energy 8 pi k over (4 pi/3) R^3 -> s = 24 pi gamma^1.5/sqrt(beta)")
def s(b, g):
    R = sqrt(b/g); direct = 8*pi*b/(4*pi/3*R**3)*4*pi
    assert abs(direct-24*pi*g**1.5/sqrt(b)) < 1e-9*direct
    return direct
for name, g in (("flux on both sides, gamma = 1/2pi", 1/(2*pi)), ("flux on one side, gamma = 1/4pi", 1/(4*pi))):
    print("   "+name)
    for b in (1., 1/(8*pi), 1/(16*pi), .01, .001):
        k = sqrt(4*pi/s(b, g)); print("     beta=%.4f  s=%8.3f  pull at R: %.3f a0  kappa %.3f / %.3f" % (b, s(b, g), sqrt(g/b), k, k/1.21))
    print("     kappa = 1/2 needs beta = %.2e" % ((24*pi*g**1.5/(16*pi))**2))
print("4. Pull at R set equal to a0 (beta = gamma): kappa = 1/sqrt(6 gamma)")
for g in (1/(2*pi), 1/(4*pi)):
    k = sqrt(4*pi/s(g, g)); assert abs(k-1/sqrt(6*g)) < 1e-12
    print("     gamma=%.4f  kappa %.3f / %.3f" % (g, k, k/1.21))
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
