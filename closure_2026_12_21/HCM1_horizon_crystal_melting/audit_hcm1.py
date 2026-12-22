"""Independent audit of HCM1. Own routes only; imports nothing from the lane. Run: python3 audit_hcm1.py"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize
pi = math.pi; c = 2.99792458e8; G = 6.6743e-11; hb = 1.054571817e-34
Mpc = 3.0856775815e22; Gyr = 3.15576e16; Msun = 1.98841e30; H0 = 67.4e3 / Mpc; OL = 0.6847
rc = 3 * H0**2 / (8 * pi * G); RHO = {"canonical": OL * rc, "alt": rc}; A0 = {f: 0.5 * c * math.sqrt(G * r) for f, r in RHO.items()}
tri = 2 / math.sqrt(3); top = 0.5 * math.sqrt(tri)

print("1. Ceiling, by direct search over (B/mu, sound^2, stiffness over the melting line, lattice shape)")
def kap(ratio, v2, over, shape):                       # kappa^2 = 4 pi k/(s a_c); s b^2 = over 16 pi k (T s)/Y
    y = 4 * ratio / (1 + ratio)**2 * v2                # Y/(T s)
    return math.sqrt(4 * pi * shape * y / (16 * pi * over))
best = max(kap(r, 1, 1, tri) for r in np.geomspace(0.01, 100, 20001))
print(f"   largest {best:.6f} at B = mu; formula {top:.6f}; b^2 = a_c {kap(1,1,1,1):.4f}; springs B = 2 mu {kap(2,1,1,tri):.4f}")
for n in (1, 2, 3, 6): print(f"   {n} sites per cell of the triangular lattice, b = lattice step: ceiling {top*math.sqrt(n):.4f}" + ("   (honeycomb)" if n == 2 else ""))

print("2. 16 pi by own routes")
from scipy.special import j0
U = lambda r: quad(lambda q: (1 - j0(q)) / q, 0, 1)[0] + math.log(r) + quad(lambda q: (1 - j0(q)) / q, 1, 200, limit=2000)[0] - math.log(200)
ang = quad(lambda p: math.sin(p)**2, 0, 2 * pi)[0] / (2 * pi)**2
print(f"   Fourier: pair energy per e-fold = 1/{1/ang/pi:.4f} pi x Y b^2 (expected 1/(4 pi)); r^3 r^(-K/4pi) converges for K > {4/ang/pi:.4f} pi")
print(f"   energy against entropy: one defect Y b^2/(8 pi) per e-fold against 2 k T per e-fold gives K = {2*8:.0f} pi")
print("   both use the same physical input (the energy of a defect); so do the flow equations, whose term 2 - K/(8 pi) already holds 16 pi")

print("3. Square lattice (three moduli, not isotropic by symmetry): edge-defect energy, all sound speeds <= c")
def Yeff(p):
    c11, c12, c66 = p
    if min(c11, c66, c11 - c12, c11 + c12) <= 0: return 0
    vm = 0
    for t in np.linspace(0, pi / 4, 91):
        C, S = math.cos(t), math.sin(t)
        m = np.array([[c11*C*C + c66*S*S, (c12 + c66)*C*S], [(c12 + c66)*C*S, c66*C*C + c11*S*S]]); vm = max(vm, np.linalg.eigvalsh(m)[-1])
    return 2 * (c11 + c12) * math.sqrt(c66 * (c11 - c12) / (c11 * (c11 + c12 + 2 * c66))) / vm
rng = np.random.default_rng(1); bst = max((Yeff(p), tuple(p)) for p in rng.uniform([.01, -1, .01], [1, 1, 1], (4000, 3)))
r = minimize(lambda p: -Yeff(p), bst[1], method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-10)); q = r.x / r.x[0]
print(f"   largest effective Y/(T s) {-r.fun:.5f} at c12/c11 {q[1]:.3f}, c66/c11 {q[2]:.3f} (isotropic: c66 = (c11-c12)/2). So 1/2 is the square lattice's own ceiling, reached only when tuned isotropic")

print("4. Free energy: 2N coordinates, one by one, by quadrature")
def F1(k): return -math.log(quad(lambda u: math.exp(-k * u * u / 2), -40 / math.sqrt(k), 40 / math.sqrt(k), limit=400)[0])
print("   largest miss of 2 F1(1+x) - 2 F1(1) - x against ln(1+x) - x:", f"{max(abs(2*(F1(1+x)-F1(1)) - math.log1p(x)) for x in (.01,.3,1,10,100)):.1e}")
for x in (0.1, 1, 10):
    g = x; e = lambda g: g*g/2 - (g - math.log1p(g)); h = 1e-5; print(f"   x = {x}: slope of total energy {(e(g+h)-e(g-h))/2/h:.6f}, form B {x*x/(1+x):.6f}")

print("5. a0 and the data")
rows = dict(canonical=[(.533,.087),(.545,.115),(.520,.252),(.444,.154),(.266,.105),(.456,.053)], alt=[(.441,.072),(.453,.097),(.430,.209),(.367,.128),(.220,.087),(.377,.044)])
for ft in RHO:
    m, e = rows[ft][-1]
    print(f"   {ft:9s} a0 at 1/2 {A0[ft]:.4e}, at ceiling {2*top*A0[ft]:.4e}; (value - ceiling)/error " + " ".join(f"{(a-top)/s:+.2f}" for a, s in rows[ft]) + f"; mean under 1/2 by {(0.5-m)/e:.2f}; largest value-2err {max(a-2*s for a,s in rows[ft]):.3f}; doubled {2*m:.3f} +- {2*e:.3f}")
w1 = 1/np.array([.087,.1355,.252,.154,.105])**2; v = np.array([.533,.545,.520,.444,.266]); print(f"   canonical weighted mean by hand (Milky Way error symmetrised) {(w1*v).sum()/w1.sum():.3f} +- {w1.sum()**-.5:.3f}")
qd = -1.5 * (1 - OL); hay = 1 + qd / 2; print(f"   alt: today's Hubble sphere is not de Sitter. With the Hayward-Kodama temperature (factor {hay:.3f}) T S = {hay:.3f} rho V and the alt ceiling is {top*math.sqrt(hay):.3f}")

print("6. Pull against the sound rule")
print("   ceiling at x: " + ", ".join(f"{x}: {top/math.sqrt(1+x):.4f}" for x in (0, .155, 1, 10, 100)) + f"; kappa 1/2 up to x = {(2*top)**2-1:.4f}")
for k in (.533, .456, .377): print(f"   kappa {k}: x up to {(top/k)**2-1:.3f}")
gs = 229e3**2 / (8.2e-3 * Mpc); ge = G * Msun / 1.495978707e11**2
for ft in A0: print(f"   {ft:9s} Galaxy at the Sun x = {gs/A0[ft]:.2f}; Sun at the Earth x = {ge/A0[ft]:.2e}")
print(f"   for comparison: 1e8 Msun of baryons spread to 3 kpc gives x = {(lambda n:(n+math.sqrt(n*n+4*n))/2)(G*1e8*Msun/(3e-3*Mpc)**2/A0['canonical']):.3f}; 5e10 Msun at 300 kpc x = {(lambda n:(n+math.sqrt(n*n+4*n))/2)(G*5e10*Msun/(.3*Mpc)**2/A0['canonical']):.3f}")

print("7. Quantum against heat, horizon's own temperature")
lP = math.sqrt(hb * G / c**3); b = math.sqrt(64 * pi) * lP
for ft, r in RHO.items():
    R = c / math.sqrt(8 * pi * G * r / 3); rat = 4 / math.sqrt(3) * 2 * pi * R / b; v2 = 1 / rat
    print(f"   {ft:9s} fastest wave {rat:.2e} k T; LONGEST wave (l = 1, 2) {2*pi*math.sqrt(2):.1f}, {2*pi*math.sqrt(6):.1f} k T; every wave classical needs (sound/c)^2 < {v2:.1e}, i.e. kappa < {top*math.sqrt(v2):.0e}")
print(f"   4/sqrt 3 = {4/math.sqrt(3):.4f} (zone corner/edge of the spring sheet); step {b/lP:.2f} Planck lengths; hot enough within {b/lP/(4/math.sqrt(3)*2*pi):.3f} Planck lengths")
print("   cold sheet: free energy goes as sqrt(1+x)-1; beyond first order / x^2: " + ", ".join(f"x={x}: {(1+x/2-math.sqrt(1+x))/x**2:.4f} against heat {(x-math.log1p(x))/x**2:.4f}" for x in (.1, 1, 10)))

print("8. Loose grains")
chk = lambda B, gN: ((B+gN) + math.sqrt(max((B+gN)**2-4, 0))) / 2
print("   edge law: largest miss", f"{max(abs((chk(2,g)-1)**2/chk(2,g)/g-1) for g in (1e-3,.1,1,50)):.1e}")
w = chk(2.02, 0); print(f"   held 1 % above the edge: G larger by {1/(1-1/w**2):.2f}; law good down to x = 0.01 needs the edge met to {0.01**2/2:.0e}")
for n in (.5, 1, 2, 4):
    B = 1 + 1/n; gN = 1e-9; s = brentq(lambda w: w + w**-n/n - B - gN, 1, 1.01, xtol=1e-15) - 1; print(f"   n = {n}: a0/holding pull {s*s/gN/B:.4f}, 2n/(1+n)^2 = {2*n/(1+n)**2:.4f}")
cH = math.sqrt(8 * pi / 3); print(f"   grain height/(hbar/m c) = cH/(2 pi a0) = {cH/0.5/2/pi:.3f} at kappa 1/2; at 0.456 {cH/.456/2/pi:.3f}")
print(f"   real test of classical heat in a uniform pull: k T > (hbar^2 m a0^2/2)^(1/3) needs m c^2/(hbar H) < {2*(cH/.5)**2/(2*pi)**3:.3f}; slow grains need m c^2/(hbar H) >> {1/(2*pi):.3f}: no window, but a miss of order one, not 1e61")
k2 = .25; print(f"   grains' heat content falls by N k ln(1+x), N k/S = kappa^2/4 pi = {k2/4/pi:.4f}. With T s counted for the whole sheet, K3 and K4 at kappa 1/2 then fail above x = {math.exp((1-k2/top**2)/(k2/4/pi))-1:.0f}")

print("9. Time. Flat layers as in the lane, then a round infall that the lane's formula does not cover")
for ft, r in RHO.items():
    a = A0[ft]; t = lambda x, r=r: math.sqrt(2/(1+x)/(4*pi*G*r))/Gyr; need = 1/(4*pi*G*(.1*Gyr)**2)
    print(f"   {ft:9s} density {r:.3e}; flat: " + ", ".join(f"x={x}: {t(x):.1f}" for x in (.01,.1,1,10)) + f" Gyr; 0.1 Gyr needs {need/r:.0f} x = {need*Mpc**3/1e18/Msun:.4f} Msun/pc^3; shift needed at x = 1: {a/2/(4*pi*G*r)/Mpc:.0f} Mpc")
    for M in (1e9, 5e10):
        out = []
        for x in (.1, 1, 10):
            gN0 = x*x/(1+x)*a; r0 = math.sqrt(G*M*Msun/gN0); ex = x*a - gN0
            R = (r0**3 + 3*ex*r0**2/(4*pi*G*r))**(1/3)
            s = lambda y: (lambda n: (n+math.sqrt(n*n+4*n*a))/2)(G*M*Msun/y**2)
            lg = np.linspace(math.log(r0), math.log(R), 4001); yy = np.exp(lg); gg = np.array([s(y) for y in yy]); I = np.concatenate([[0], np.cumsum((gg[1:]*yy[1:]+gg[:-1]*yy[:-1])/2*np.diff(lg))])
            P = I[-1] - I; vv = np.sqrt(2*np.maximum(P, 0)); T = sum((yy[i+1]-yy[i])*2/(vv[i+1]+vv[i]) for i in range(4000))
            out.append(f"x={x}: from {R/Mpc*1e3:.0f} kpc to {r0/Mpc*1e3:.1f} kpc in {T/Gyr:.2f} Gyr")
        print(f"             round, sticking grains, {M:.0e} Msun, full pull from the start: " + "; ".join(out))

print("10. Hand trials of section 8")
print(f"   Eyring 1/sqrt(2 pi) {1/math.sqrt(2*pi):.3f}; quanta at one Planck length, Maxwell-Boltzmann count, sqrt 2/pi {math.sqrt(2)/pi:.3f} (Bose count {math.sqrt(2)/pi*math.sqrt(pi**2/6):.3f}); cH/2pi {cH/2/pi:.3f}; cH/6 {cH/6:.3f}; cH/2 {cH/2:.3f}")
print(f"   half the volume mean of H^2 r: {cH*3/8:.3f}; half the volume mean of the Newtonian 4 pi G rho r/3 = H^2 r/2: {cH*3/16:.3f}")
tr = [.485,.479,.462,.456,.331,.34,.423,.299,1.77,2.31,.342,1,.5,5.01,2.89,.4515,.43,.564,.399,.557,1.67]; print(f"   trials listed in the criteria: {len(tr)}, between 0.40 and 0.56: {sum(.4<=t<=.56 for t in tr)}")
