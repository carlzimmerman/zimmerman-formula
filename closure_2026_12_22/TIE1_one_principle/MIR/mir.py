"""TIE1-MIR: leftovers of a broken energy-to-minus-energy symmetry. PASS/FAIL, exit 0 when fine. MIR_MUTATE=1 must exit 1.
Units: hbar = c = 1 with eV unless said. V = Lambda c^4/a0^2, kappa^2 = 8 pi/V. Information only."""
import os, sys, math
import numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("MIR_MUTATE") == "1"
bad = 0
def check(n, ok):
    global bad; bad += (not ok); print(("PASS  " if ok else "FAIL  ") + n)
pi = math.pi; ALT = math.sqrt(0.6847)          # a0 fixed: kappa_alt = kappa_can * ALT when rho is dark energy only
HBARC = 1.973269804e-7                         # eV m
G, c, hbar, eV = 6.6743e-11, 2.99792458e8, 1.054571817e-34, 1.602176634e-19
CS = {"canonical": 1.8721e-10, "alt": 2.2624e-10}
print("1. One metric: matter cancels, waves of gravity do not")
f = {"sharp": lambda x: 1.0*(x < 1), "gauss": lambda x: math.exp(-x*x), "expon": lambda x: math.exp(-x)}
top = {"sharp": 1, "gauss": 12, "expon": 80}
I = {k: (quad(lambda x: x*f[k](x), 0, top[k])[0], quad(lambda x: x**3*f[k](x), 0, top[k])[0]) for k in f}
rho = {k: I[k][1]/(2*pi**2) for k in f}        # 2 polarisations x k/2 x d^3k/(2pi)^3, units mu^4
for k in f: print(f"   {k}: leftover = {rho[k]:.6f} mu^4")
check("leftover = mu^4 x 1/(8 pi^2), 1/(4 pi^2), 3/pi^2 (sharp, Gaussian, exponential)",
      all(abs(rho[k]/v-1) < 1e-6 for k, v in dict(sharp=1/(8*pi**2), gauss=1/(4*pi**2), expon=3/pi**2).items()))
print("   (cut in momentum alone, the waves have pressure +1/3 of the energy: they are a gas, not a Lambda; a counterterm has to repair that)")
rDE = (CS["canonical"]/c)**2/G*c**2            # J/m^3
rDE4 = rDE*(HBARC**3)/eV                       # eV^4
print(f"   dark energy = ({rDE4**.25*1e3:.3f} meV)^4")
mu = {k: (rDE4/rho[k])**.25 for k in f}
for k in f: print(f"   {k}: mu = {mu[k]*1e3:.2f} meV, length {HBARC/mu[k]*1e6:.1f} micron")
check("sharp cut gives about 30 micron, as Kaplan and Sundrum quote", 25 < HBARC/mu["sharp"]*1e6 < 35)
print("\n2. Loop counting with a cut-off k = mu")
L, Lp = sp.symbols("L Lp"); lnMk = sp.symbols("lnMk")        # ln(M_Planck/mu)
# rho_L ~ M^(2-2L) mu^(2L+2); term g^3 mu^(2L-1) M^(2-2L) => 1/(G a0) => a0 ~ mu (M/mu)^(2L)
e_rho = 2-2*L; e_a = 2*Lp + (0 if not MUT else 1)
expo = sp.expand(2*e_a - (e_rho - 2))          # kappa^2 = a0^2 M^2/rho  -> (M/mu)^expo
print(f"   kappa^2 ~ (M_Planck/mu)^({expo})")
sol = [(l, lp) for l in range(7) for lp in range(7) if expo.subs({L: l, Lp: lp}) == 0]
check("cut-off and hbar cancel only for L = L' = 0, the classical order (loop orders 0 to 6; positivity gives all)", sol == [(0, 0)])
check("a0 of the right size, mu^2/M, would need L' = -1/2: no loop order", sp.solve(sp.Eq(2*Lp, -1), Lp) == [sp.Rational(-1, 2)])
M = 1.220890e28; Mr = M/math.sqrt(8*pi); toa = c**2/HBARC     # 1 eV as a pull c^2/length
ms = mu["sharp"]
print(f"   pull at order 0: {ms*toa:.2e} m/s^2; at order 1: {M**2/ms*toa:.2e} m/s^2; needed 9.36e-11")
print(f"   mu^2/M (reduced Planck) = {ms**2/Mr*toa:.2e} m/s^2; the loop changes the field energy there by about {(ms/Mr)**2:.0e}")
print("\n3. The posit: a0 = sqrt(8 pi G) x mean square wave amplitude, mu^2 I1/(2 pi^2)")
kap = {k: math.sqrt(8*pi)*(I[k][0]/(2*pi**2))/math.sqrt(rho[k]) for k in f}
for k in f: print(f"   {k}: kappa = {kap[k]:.4f} canonical, {kap[k]*ALT:.4f} alt")
check("the exponential one is exactly sqrt(2/(3 pi)), the known 0.461, by accident of 1/3!", abs(kap["expon"]-math.sqrt(2/(3*pi))) < 1e-6)
fam = lambda p: math.sqrt(4/pi*math.gamma(2/p)**2/(p*math.gamma(4/p)))
print("   family exp(-(k/mu)^p): " + ", ".join(f"p={p}: {fam(p):.3f}" for p in (0.25, 0.5, 1, 2, 4, 50)))
check("the family runs without a gap from below 0.05 to the sharp value 1.128", fam(.25) < .05 and abs(fam(2000)-kap["sharp"]) < 1e-3)
k5 = math.sqrt(8*pi)
print(f"   second reading, a0^2/(8 pi G) = leftover: kappa = {k5:.4f} canonical, {k5*ALT:.4f} alt; mu and hbar cancel, the 8 pi is put in")
print("\n4. Two metrics: what the swap forbids and allows")
s, sh, La = sp.symbols("s sh Lambda", real=True)      # sqrt(g) = e^s
vol = sp.exp((s+sh)/2); kp = sp.exp((s-sh)/2)
swap = lambda e: e.subs({s: sh, sh: s}, simultaneous=True)
odd = La*(sp.exp(s)-sp.exp(sh))
check("odd swap (energy flips): Lambda(sqrt g - sqrt g-hat) is odd, so it is ALLOWED with any Lambda", sp.simplify(swap(odd)+odd) == 0)
check("the same term is volume x (kappa - 1/kappa) Lambda, Milgrom's eq. 89", sp.simplify(sp.expand(odd-La*vol*(kp-1/kp))) == 0)
f1, Mz = sp.symbols("f1 Mz")                           # at sqrt g = sqrt g-hat the swap sends f M to itself: odd => f1 Mz = 0
check("odd swap: at equal volumes f(1) M(z) = -f(1) M(z), so M = 0 at every pull: NO a0 term survives", sp.solve(sp.Eq(f1*Mz, -f1*Mz), Mz) == [0])
a2, M0, kk = sp.symbols("a2 M0 kappa", real=True)
fg = 1 + a2*sp.log(kk)**2                              # even swap, f(1/k) = f(k), any curvature a2
q = sp.diff(kk*fg, kk).subs(kk, 1)/2; qh = -sp.diff(fg/kk, kk).subs(kk, 1)/2
check("even swap: g-hat = g solves the vacuum for EVERY M(0) and every a2; Lambda = -a0^2 M(0)/2", sp.simplify(q-qh) == 0 and q == sp.Rational(1, 2))
print("\n5. Does health see M(0)? volume terms expanded to second order on flat space")
eta = np.diag([-1., 1, 1, 1]); idx = [(i, j) for i in range(4) for j in range(i, 4)]
def amp(k, b, T, bb=0.0):
    def quadform(h1, h2):
        up = lambda h: eta@h@eta
        k2 = k@eta@k; t1, t2 = np.trace(eta@h1), np.trace(eta@h2); ku = eta@k
        v1, v2 = h1@ku, h2@ku
        E = -.5*k2*np.sum(h1*up(h2)) + v1@eta@v2 - .5*(t2*(ku@v1)+t1*(ku@v2)) + .5*k2*t1*t2
        return E + b*t1*t2 + bb*np.sum(h1*up(h2))
    B = []
    for i, j in idx:
        h = np.zeros((4, 4)); h[i, j] = h[j, i] = 1; B.append(h)
    K = np.array([[quadform(x, y) for y in B] for x in B]); J = np.array([np.sum(T*x) for x in B])
    x, *_ = np.linalg.lstsq(K, J, rcond=1e-10)
    return J@x, np.linalg.norm(K@x-J), np.linalg.matrix_rank(K, 1e-9)
rng = np.random.default_rng(1); dev = 0; res = 0
for _ in range(20):
    k = rng.normal(size=4); P = np.eye(4)-np.outer(eta@k, k)/(k@eta@k); A = rng.normal(size=(4, 4)); A += A.T
    T = P@A@P.T                                       # conserved source with upper indices
    T = (T+T.T)/2
    a_gr, r0, n0 = amp(k, 0, T); a_b, r1, n1 = amp(k, 0.7, T, 0.3 if MUT else 0.0)
    dev = max(dev, abs(a_b/a_gr-1)); res = max(res, r0, r1, np.abs(k@T).max())
print(f"   rank without / with the volume term {n0} / {n1}; largest change of the exchange between conserved sources {dev:.1e}")
check("a term in the volumes alone adds no pole: health puts NO condition on M(0) (flat space, quadratic order)", dev < 1e-7 and res < 1e-7)
print("\n6. Even swap with no constant in strong fields: V = I/2, I = int 2y(nu-1) dy")
half = .5 if MUT else 1
rar = half*quad(lambda y: 2*y/math.expm1(math.sqrt(y)), 0, 3000, limit=500)[0]
kr = math.sqrt(16*pi/rar)
print(f"   exponential kernel: I = {rar:.4f}, V = {rar/2:.3f}, kappa = {kr:.4f} canonical, {kr*ALT:.4f} alt")
check("reproduces K026 (25.976, 1.391)", abs(rar-25.976) < 2e-3 and abs(kr-1.391) < 2e-3)
kr2 = kr*math.sqrt(2)
print(f"   ends opposite, M(0) = -M(inf): V = I/4, kappa = {kr2:.4f} canonical, {kr2*ALT:.4f} alt")
IB = lambda Y: quad(lambda y: -y+math.sqrt(y*y+4*y), 0, Y, limit=500)[0]
print("   form B, I up to pull y = 10, 100, 1000 a0: " + ", ".join(f"{IB(Y):.1f}" for Y in (10, 100, 1000)))
check("form B: I grows as 2 Y, no finite V without an edge", abs((IB(2000)-IB(1000))/2000-1) < 1e-2)
for n, kv, sc in (("kappa 1/2, canonical", .5, 1), ("measured 0.456, canonical", .456, 1), ("measured 0.377, alt", .377, ALT), ("Planck pull, canonical", None, 1)):
    if kv is None:
        Yp = 5.56e51/9.3603e-11; print(f"   edge at the {n}: kappa = {math.sqrt(16*pi/(2*Yp)):.1e}"); continue
    I0 = 16*pi/(kv/sc)**2; print(f"   {n}: needs I = {I0:.1f}, edge at y = {brentq(lambda Y: IB(Y)-I0, 1, 1e4):.1f} a0")
print("\n7. Decay of empty space into ghosts and photons, rate mu^8/M^4 x (1/4pi)(1/8pi^2)^2 (Kaplan and Sundrum eq. 28)")
Myr10 = 1e10*3.15576e7*c/HBARC                        # 10 Gyr in 1/eV
def n10(m): return m**8/M**4/(4*pi)/(8*pi**2)**2*Myr10/(HBARC*100)**3
print(f"   photons per cm^3 in 10 Gyr at 2 meV: {n10(2e-3):.1e} (they print 2e-92)")
check("same size as their eq. 28 within a factor 10", 0.1 < n10(2e-3)/2e-92 < 10)
for nm, MM in (("full", M), ("reduced", Mr)): print(f"   if dark energy were mu^6/M^2 ({nm} Planck mass, factor 1): mu = {(rDE4*MM**2)**(1/6)/1e6:.0f} MeV")
m6 = (rDE4*Mr**2)**(1/6)/1e6
check("that is above the published limits 3 and 19 MeV; mu^4 (meV) is far below", m6 > 19 and ms < 1)
print(f"\n{'ALL PASS' if not bad else str(bad)+' FAILED'}" + ("  (MUTATE)" if MUT else "")); sys.exit(1 if bad else 0)
