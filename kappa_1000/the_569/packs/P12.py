# Numbers behind pack P12. Runs by itself, prints the same each time.
from mpmath import mp, mpf, quad
import mpmath as m
mp.dps = 25
def w(D): return -m.log(1 - D) - D            # W in a0^2/(4 pi G)
k = lambda s: float(m.sqrt(4*m.pi/s))

print("T276: mean of W inside the sphere where g = a0, round a point mass (form B)")
def E_of(u):                                   # g/a0 at r = u sqrt(GM/a0)
    n = 1/u**2; return (n + m.sqrt(n*n + 4*n))/2
R = m.sqrt(2)
print("   check g/a0 at u = sqrt 2:", m.nstr(E_of(R), 10))
s = 3/R**3*quad(lambda u: u**2*(m.log(1+E_of(u)) - E_of(u)/(1+E_of(u))), [0, 0.1, 0.5, R])
print("   s =", m.nstr(s, 12), " kappa =", k(s))
print("   edge value s = ln2 - 1/2: kappa =", k(m.log(2) - 0.5))

print("T279: the hole whose three horizons meet, f = 1-2M/r+Q^2/r^2-L r^2/3, L = 1")
r = 1/m.sqrt(2); Q2 = mpf(1)/4; M = m.sqrt(2)/3
f = lambda x: 1 - 2*M/x + Q2/x**2 - x**2/3
print("   f, f', f'' at r^2 = 1/2:", [m.nstr(m.chop(m.diff(f, r, n), 1e-9), 6) for n in (0, 1, 2)], " field Q/r^2 =", m.nstr(m.sqrt(Q2)/r**2, 8))

print("T280, T293: energy of W round a point charge outside the radius where the load is 1")
small = lambda q: q*q*sum(q**j/(j + 2) for j in range(30))      # W for small loads
I = quad(lambda t: (w(t*t) if t > 0.3 else small(t*t))/t**4, [0, 0.3, 0.9, 1])
print("   integral =", m.nstr(I, 10), " (1 + 2 ln 2)/3 =", m.nstr((1 + 2*m.log(2))/3, 10))

print("T286: static sector, L = E P - W; smallness of (L - W) and of the operator the flow needs")
for D in (0.1, 0.01, 0.001):
    D = mpf(D); W = w(D); L = D*D/(1-D) - W
    print("   load", m.nstr(D, 3), " (L-W)/2 over load^3:", m.nstr((L-W)/2/D**3, 8),
          " over W^2:", m.nstr((L-W)/2/W**2, 8), " (L-W)/(2W)^1.5:", m.nstr((L-W)/(2*W)**1.5, 8))

print("T292, T297: static electric field in the de Sitter patch, r in c/H: (r^2 A')' = l(l+1) A/(1-r^2)")
print("   regular at the horizon, A = r^(-l-1)(1+...) + k_l r^l (1+...); k_l here is zero within the error of the start")
A1 = lambda r: 1/r**2 - 1
print('   exact for l = 1: A = 1/r^2 - 1, left side minus right side at r = 0.3:', m.nstr(m.chop(m.diff(lambda r: r*r*m.diff(A1, r), mpf('0.3')) - 2*A1(mpf('0.3'))/(1 - mpf('0.09')), 1e-6), 5))
def series(p, l, r, N=4000):
    # A = r^p sum a_n r^(2n);   (1-z)[r^2A''+2rA'] = l(l+1)A
    a = mpf(1); tot = a; z = r*r; zz = mpf(1); q = lambda s: s*(s+1)
    for n in range(1, N):
        s0 = p + 2*n; a = a*q(s0-2)/(q(s0) - l*(l+1)); zz *= z; t = a*zz; tot += t
        if abs(t) < mpf(10)**-24: break
    return r**p*tot
for l in (1, 2, 3):
    # horizon solution A = y(1 + ...), y = 1-r: integrate inwards by Taylor steps from y = 1e-6 to r = 0.5
    y0 = mpf(10)**-8
    c = mpf(l*(l+1))/2
    # near y=0: y A'' - 2 y A' ~ c(1 + y/2) A -> A = y + a2 y^2, 2 a2 = 2 + c
    a2 = (2 + c)/2
    F = lambda y, Y: [Y[1], 2*Y[1]/(1-y) + l*(l+1)*Y[0]/((1-y)**2*(1-(1-y)**2))]
    # RK4 in log y
    def rhs(t, Y):
        y = m.exp(t); d = F(y, Y); return [y*d[0], y*d[1]]
    t = m.log(y0); T = m.log(mpf(1)/2); n = 3000; h = (T-t)/n
    Y = [y0 + a2*y0**2, 1 + 2*a2*y0]
    for i in range(n):
        k1 = rhs(t, Y); k2 = rhs(t+h/2, [Y[j]+h/2*k1[j] for j in (0,1)])
        k3 = rhs(t+h/2, [Y[j]+h/2*k2[j] for j in (0,1)]); k4 = rhs(t+h, [Y[j]+h*k3[j] for j in (0,1)])
        Y = [Y[j]+h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]) for j in (0,1)]; t += h
    r0 = mpf(1)/2; A, dA = Y[0], -Y[1]
    g, dg = series(l, l, r0), m.diff(lambda x: series(l, l, x), r0)
    d, dd = series(-l-1, l, r0), m.diff(lambda x: series(-l-1, l, x), r0)
    al = (A*dg - dA*g)/(d*dg - dd*g); be = (A*dd - dA*d)/(g*dd - dg*d)
    print("   l =", l, " k_l =", m.nstr(be/al, 9))
