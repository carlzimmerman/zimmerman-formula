"""HALO: numbers behind RESULT.md. Plain Python, about a second. SI inside.
python3 halo_numbers.py            -> all checks must pass, exit 0
python3 halo_numbers.py MUTATE     -> wrong coefficient (8 pi for 16 pi); must fail, exit 1
Information only; adopts nothing."""
import sys
from math import pi, log, sqrt, exp
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
G, MPC, KPC = 6.6743e-11, 3.0857e22, 3.0857e19
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
OBH2, X = 0.02237, 5.41
RHOB0 = OBH2 * 1.8784e-26            # kg/m3, ordinary matter today
RHOC0 = X * RHOB0                    # cold dark energy today
K = (8 if MUT else 16) * pi
bad = []
def check(name, ok, txt):
    print(("PASS " if ok else "FAIL ") + name + ": " + txt)
    if not ok: bad.append(name)
def d(f, x, h):                      # 4th-order first derivative
    return (8*(f(x+h)-f(x-h)) - (f(x+2*h)-f(x-2*h)))/(12*h)

print("cold density today %.3e kg/m3" % RHOC0)
print("\n1. CONTACT: E = 16 pi G rho^4/w^2 (ln y + c) + B (w/rho)^2, y = 8 pi G rho^2/(a0 w); units G = a0 = 1")
def E1(rho, w, c, B): return K*rho**4/w**2*(log(8*pi*rho**2/w) + c) + B*(w/rho)**2
def mu_static(v2, r, c, B):          # E_rho + (1/r^2)(r^2 E_w)' on rho = v2/(4 pi r^2), falling outward
    A = v2/(4*pi); rho = lambda s: A/s**2; w = lambda s: 2*A/s**3
    Er = d(lambda q: E1(q, w(r), c, B), rho(r), rho(r)*2e-3)
    fl = lambda s: s*s*d(lambda q: E1(rho(s), q, c, B), w(s), w(s)*2e-3)
    return Er + d(fl, r, r*2e-3)/r**2
worst = 0
for v2 in (0.3, 1.0, 4.0):           # three speeds, NO ordinary matter anywhere
    for c, B in ((-0.5, 0.0), (0.7, 2.0)):
        ref = mu_static(v2, 10*v2, c, B) + v2*log(10*v2)
        for r in (3*v2, 30*v2, 100*v2):
            worst = max(worst, abs(mu_static(v2, r, c, B) + v2*log(r) - ref)/v2)
check("static", worst < 1e-5, "phi + dE/drho is constant to %.1e v^2 for three speeds and no ordinary matter" % worst)

def need_b(y, c=-0.5): return max(0.0, -(6*(log(y)+c)+5))/(32*pi)   # B >= need_b v^4/G for E_ww >= 0
def forest_box(a0, R):               # least B for halos of 50 to 300 km/s followed to R
    best = 0
    for i in range(251):
        v = (50+i)*1e3
        for j in range(400):
            r = R*(0.01)**(j/399.0); y = v*v/(a0*r)
            if y <= 1: best = max(best, need_b(y)*v**4/G)
    return best
z, kc = 3.0, 5.0; kp = kc*(1+z)/MPC
res = {}
for name, a0 in FOOT.items():
    B = forest_box(a0, 300*KPC); rho = RHOC0*(1+z)**3
    print("\n%s: B = %.2e J/m = %.3f (300 km/s)^4/G" % (name, B, B*G/(3e5)**4))
    for v in (170e3, 300e3):
        r = v/sqrt(4*pi*G*rho); r3 = v*v/(4*pi*G*(300*KPC)**2)
        print("  halo of %3.0f km/s: density at 300 kpc = %.2f of the mean at z 3; has that mean at %.0f kpc, y %.3f" % (v/1e3, r3/rho, r/KPC, v*v/(a0*r)))
    for over in (1, 3):
        q = 2*B*kp**4/(over*rho)/(4*pi*G*over*rho)
        print("  z 3, k 5 per Mpc comoving, density %d x mean: stiffness over gravity %.1e; growth stops above k %.2f per Mpc" % (over, q, kc*q**-0.25))
        res[name, "c", over] = q
    check("contact stops the forest "+name, res[name, "c", 3] > 10, "%.1e" % res[name, "c", 3])
    N = 40000; I = 0
    for i in range(N):                # pull of two isothermal halos on each other, F = I v^4/G
        u = (i+0.5)/N
        for t, jac in ((u, 1.0), (1/u, 1/u**2)):
            I += 0.5*(1+(1-t*t)/(2*t)*log((1+t)/abs(1-t)))*jac/N
    print("  pairs of 150 km/s, halos overlapping: contact force 12 pi B over gravity %.0f (I = %.3f)" % (12*pi*B/(I*(150e3)**4/G), I))

print("\n2. READS THE BARYONS: E(rho, D), deep limit, dE/drho = C(v^2) + v^2 ln y, v^2 = a0 D/(4 pi G rho), y = sqrt(D/a0)")
Er = lambda rho, D: (D/(4*pi*rho))*0.5*log(D)          # G = a0 = 1, C = 0 (softest healthy choice up to y = 1)
w2 = 0
for y in (0.05, 0.2, 0.8):
    for v2 in (0.5, 3.0):
        D = y*y; rho = D/(4*pi*v2)
        cs = rho*d(lambda q: Er(q, D), rho, rho*1e-3)
        f = 4*pi*rho*d(lambda q: Er(rho, q), D, D*1e-3)
        w2 = max(w2, abs(cs - v2*log(1/y))/v2, abs(f - (0.5 - (cs/v2)*(1.0 if not MUT else 2.0))))
check("identity", w2 < 1e-6, "d(force on ordinary matter)/d ln rho = a0 (1/2 - cs^2/v^2) to %.1e" % w2)
for name, a0 in FOOT.items():
    print(name)
    for zz, k0, dl in ((3, 5, 1.0), (3, 5, 0.1), (3, 1, 0.3), (2, 0.2, 0.2)):
        rho = RHOC0*(1+zz)**3; k = k0*(1+zz)/MPC
        D = 4*pi*G*rho/X*dl/k; y = sqrt(D/a0); v2 = a0*D/(4*pi*G*rho)
        q = v2*log(1/y)*k*k/(4*pi*G*rho)
        print("  z %d, k %.1f, contrast %.1f: y %.4f, state of a halo of %.0f km/s at %.0f kpc, stiffness over gravity %.1f" % (zz, k0, dl, y, sqrt(v2)/1e3, v2/(a0*y)/KPC, q))
        res[name, "r", zz, k0, dl] = q
    check("reads-baryons stops the forest "+name, res[name, "r", 3, 5, 1.0] > 10, "%.0f" % res[name, "r", 3, 5, 1.0])
print("force on stars, difference between 1e11 and 1e8 Msun at the same pull of ordinary matter, in units of the pull itself (no footing in it):")
for y in (0.05, 0.1, 0.2, 0.3, 0.6):
    df = -(0.5 - log(1/y))*0.5*log(1e3)
    print("  y %.2f: %.2f a0 = %.1f times g" % (y, df, df/y))
print("smallest possible worst slope for y 0.1 to 0.6, any C: %.2f a0 per e-fold of rho" % (0.5*log(6)))
print("\n" + ("ALL PASS" if not bad else "FAILED: " + ", ".join(bad)))
sys.exit(1 if bad else 0)
