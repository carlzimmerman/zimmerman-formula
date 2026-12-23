"""Own numbers for REVIEW.md. Nothing imported from FGT. Run: python3 review.py > review.out. Information only."""
import math, sys
import numpy as np
c, G, hb = 299792458., 6.6743e-11, 1.054571817e-34
rng = np.random.default_rng(7); bad = 0
def ok(n, x, t):
    global bad; bad += (not x); print(("PASS  " if x else "FAIL  ") + n + ": " + t)
s = 1.8721e-10; H = math.sqrt(8*math.pi/3)*s/c; a0 = c*H/(2*math.pi); rho = (s/c)**2/G; Gyr = 3.15576e16; pc = 3.0856776e16
print(f"a0 {a0:.4e}, H {H:.4e}, rho {rho:.3e}")
print("\n1. MASTER EQUATION  d r(x,x')/dt = -i (m g/hbar)(x-x') r - (m a0/hbar)|x-x'| r. Units m = hbar = a0 = 1")
# exact solution: speeds are g t plus a Cauchy variable of half-width a0 t
for g in (.1, 1., 10.):
    t = 3.; v = g*t + t*rng.standard_cauchy(400000); m = np.median(v)/t
    ok(f"g = {g} a0, middle speed over time", abs(m - g) < .02, f"{m:.4f} (Newton {g}; form B's share would give {g*g/(g+1):.4f}, wave {g*g/math.hypot(g,1):.4f})")
print("  readings of 'what is kept', phase rate w = g, loss rate L = a0, one shared Poisson loss at time T:")
n = 1000000
for g in (.1, 1., 10.):
    T = rng.exponential(1., n); z = np.exp(1j*g*T); tick = rng.exponential(1/g, n) < T
    print(f"  g {g:4}: |<e^iwT - 1>| {abs((z-1).mean()):.4f} = wave {g/math.hypot(g,1):.4f}; 1-Re<e^iwT> {1-z.real.mean():.4f} = g2/(g2+a02) {g*g/(g*g+1):.4f}; "
          f"random tick first {tick.mean():.4f} = race {g/(g+1):.4f}; steady phase reaches 1 rad first {(g*T>1).mean():.4f} = exp(-a0/g) {math.exp(-1/g):.4f}")
print("\n2. PUSHES")
t = 1000.; vn = 1.74e-15*math.sqrt(t/2); M = 1.96
print(f"  LPF: allowed {vn:.2e} m/s, wanted {2*a0*t:.2e}, ratio {2*a0*t/vn:.2e}; pushes of that size belong to lengths hbar/(M v) = {hb/(M*2*a0*t):.1e} m; LPF alone needs d_min above {4/math.pi*a0*hb*t/(M*vn**2):.1e} m")
print(f"  if pushes are common over a length l (difference falls as 0.376 m/l): LPF is quiet for l above {0.376*2*a0*t/vn/1e3:.0f} km")
for d in (1e-10, 1e-8):
    e = a0*hb/(math.pi*d); N = 1.33e50; vv = math.sqrt(2/math.pi*a0*hb*13.8*Gyr/(1.6735e-27*d))/1e3
    print(f"  d_min {d:.0e} m: heat per piece {e:.1e} W; if every atom of the Earth ({N:.2e}) forgets on its own: {N*e:.1e} W against 4.7e13 W flowing out; hydrogen atom {vv:.0f} km/s")
print("\n3. SUN")
print(f"  wave tail over a0^2/(2 g) at 2.06e-7: {(2.06e-7*(math.sqrt((1+math.sqrt(1+4*(a0/2.06e-7)**2))/2)-1))/(a0**2/(2*2.06e-7)):.6f}; scaling {(a0/9.36e-11)**2:.4f}: {7.78*(a0/9.36e-11)**2:.2f} to {9.49*(a0/9.36e-11)**2:.2f} m, with the record's 12.7 m {12.7*(a0/9.36e-11)**2:.1f} m")
gs = 274.; print(f"  count kept by atoms in the Sun's own pull {gs} m/s^2: share lost {a0/gs:.1e} (race), {(a0/gs)**2/2:.1e} (wave); extra pull on the Sun {2.06e-7*a0/gs:.1e} / {2.06e-7*(a0/gs)**2/2:.1e} m/s^2")
print(f"  red giant, surface pull 0.1 m/s^2: share lost {a0/.1:.1e}. A star in the outer galaxy would lose nothing and move as Newton says")
print("\n4. MEDIUM at the edge")
kT = hb*H/(2*math.pi); P = a0**2/(4*math.pi*G); nn = P/kT; lam = hb*nn/(rho*c); V = 4*math.pi/3*(c/H)**3; S = math.pi*c**5/(G*hb*H*H)
print(f"  n {nn:.2e}/m^3, length {lam/pc/1e6:.0f} Mpc, P/(rho c^2) {P/(rho*c*c):.4f}")
ok("pieces inside the horizon = entropy/(6 pi^2)", abs(nn*V/(S/(6*math.pi**2)) - 1) < 1e-9, f"{nn*V:.2e} pieces, horizon entropy {S:.2e} k")
q = 551*lam/(1e4*pc); print(f"  strong charge: count rate q g d/hbar. Loss by charge: a0 = c k T/hbar, hbar cancels; loss by weight: a0 = (m/q) c k T/hbar, kappa = 0.461 m/q")
print(f"  551 charge lengths inside 10 kpc need q/m = {q:.1e}. But a piece held inside d has energy at least about hbar c/d, whatever q:")
for d in (1e4, 1e3): print(f"    held within {d/1e3:.0f} kpc: energy {nn*hb*c/(d*pc)/(rho*c*c):.1e} times the dark energy")
mm = 2*math.pi*hb**2*nn**(2/3)/kT
print(f"  one gas of alike pieces: n k T holds only if the thermal waves do not overlap: each piece above {mm:.1e} kg, together {mm*nn/rho:.1e} times the dark energy. Else the pieces must all be of different kinds")
print("\n5. A FOURTH KEEPER: the pull's own field, energy g^2/(8 pi G) in a region r, at g = a0")
for r in (1., 10.):
    R = r*1e3*pc; E = a0**2/(8*math.pi*G)*4*math.pi/3*R**3; N = E*R/(hb*c); print(f"  r {r:4} kpc: N = {N:.1e}, count {c/(a0*N)/Gyr:.1e} Gyr (light needs {R/c/Gyr:.1e}); field energy density over dark energy {a0**2/(8*math.pi*G)/(rho*c*c):.4f}")
print("\n6. LIGHT AS A KEEPER: m = E/c^2 gives N = d/lambda-bar, share g/(g+a0) as for a body")
T = 1e5*pc/c; Nl = c/(a0*T); print(f"  across 100 kpc a beam needs N = {Nl:.1e}: width {Nl*5e-7/(2*math.pi)*100:.0f} cm at 500 nm, {Nl*.06/(2*math.pi)/1e3:.1f} km at 6 cm")
print("\nALL PASS" if not bad else "\nFAILED"); sys.exit(bool(bad))
