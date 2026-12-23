"""VAP: the cold part as drops, a0 as the pressure of their vapour. Numbers for RESULT.md. Footings never pooled. Information only.
Run: python3 vap.py > vap.out ; control: VAP_MUTATE=1 python3 vap.py > vap_MUTATE.out (pressure falls while space grows: must fail, exit 1)."""
import os, sys, math
MUT = os.environ.get("VAP_MUTATE") == "1"
c, G = 299792458.0, 6.67430e-11; MPC, MSUN, PC = 3.0856775814913673e22, 1.98892e30, 3.0856775814913673e16
H0 = 67.4e3/MPC; OL, OC, OM = .6847, .2645, .3153; rcrit = 3*H0**2/(8*math.pi*G); rL, rc0 = OL*rcrit, OC*rcrit
bad = 0
def ok(name, cond, txt):
    global bad; bad += (not cond); print(f"  {'PASS' if cond else 'FAIL'}  {name}: {txt}")

print("1. WHILE DROPS AND VAPOUR ARE BOTH PRESENT (energy balance only: d(eps V) = -P dV, P fixed by the substance)")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
for f, a0 in A0.items():
    P = a0**2/(4*math.pi*G); e0 = rc0*c*c - 4*P                         # drops today; vapour of massless pieces: energy 3P, energy plus pressure 4P
    E, V, n = e0 + 3*P, 1., 200000; ds = -3*math.log(2)/n; worst = 0.   # back to z = 1: volume shrinks 8 times
    tot0 = E + P
    for i in range(n):
        p = P*(V**-1 if MUT else 1.); dV = V*(math.exp(ds) - 1); Em = E - .5*(E + p)*dV/V; Vm = V + .5*dV; pm = P*(Vm**-1 if MUT else 1.)
        E = E - (Em + pm)*dV/Vm; V += dV
    p = P*(V**-1 if MUT else 1.); dev = (E + p)*V/tot0 - 1
    ok(f"{f}: energy plus pressure thins exactly like matter", abs(dev) < 1e-6, f"off by {dev:.1e} at z = 1; the pressure is the same then and now, so is a0")
    x = 4*P/(rc0*c*c); print(f"    vapour (energy plus pressure) over the cold part today: {x:.3f} at kappa 1/2; which is also the share of the original spent so far")
print("    The expansion is that of plain cold matter plus a constant, as FDE1 section 2 found; the feeding rate now has a cause.")

print("\n2. HALOS need drops much denser than any halo")
core = 1.0*MSUN/PC**3; Pc = A0["canonical"]**2/(4*math.pi*G)/c**2
print(f"  a dense dwarf core, 1 Msun/pc^3, is {core/rc0:.1e} times the mean cold part and {core/Pc:.1e} times the vapour's pressure. The substance must have a dense phase at least that much heavier than its vapour's pressure.")
print(f"  If the dark energy were this substance's own bag constant, the dense phase would weigh about 4 rho_DE = {4*rL/core:.1e} of that core. So the dark energy must be something else: the tie to it is lost.")

print("\n3. CAN THE DROPS KEEP UP? Per volume the vapour needs 3H (eps_v + P); a drop's surface gives at most eps_v c/4 per area (fastest pieces: massless, eps_v = 3P).")
col = 3/16*rc0*c/H0; sig = 3/col                                       # column R x density of a drop; geometric cross-section of two equal drops 4 pi R^2 over mass (4/3) pi R^3 rho
print(f"  largest column (radius x density) of a drop: (3/16) rho_c c/H = {col:.4f} kg/m^2 = {col/10:.1e} g/cm^2. P has dropped out, so this holds for every kappa and both footings.")
print(f"  two such drops hit each other with at least 16 H/(rho_c c) = {sig*10:.0f} cm^2/g; clusters allow about 1.25 (Randall 2008)")
ok("drops that keep the vapour saturated collide far too often", sig*10 > 10*1.25, f"{sig*10/1.25:.0f} times over the limit (this line passes when the version is ruled out)")
col2 = .25*rc0*c/H0; print(f"  loosest case, energy counted without the pressure: {3/col2*10:.0f} cm^2/g")
rs = .01*MSUN/PC**3; print(f"  at the Sun's place a drop would be hit every {1/(rs*sig*2e5)/3.15576e13:.1f} million years; they would run together into larger drops, which give off too little")
print("\n4. LARGER DROPS, vapour never saturated: P is set by making against thinning")
colmin = 3/.125                                                          # kg/m^2 for 1.25 cm^2/g = 0.125 m^2/kg
frac = col/colmin; print(f"  drops at the collision limit: column {colmin:.0f} kg/m^2, vapour at {frac:.4f} of its saturated pressure or less: plain decaying cold matter")
def history(tau, n=4000):                                                # plain decay of the cold part with lifetime tau (s) into massless vapour, 3P: d(3P a^4)/dt = a^4 rho_c c^2/tau
    la = [math.log(1e-3) + math.log(1e3)*i/n for i in range(n + 1)]; h = la[1] - la[0]; t = I = 0.; out = {}
    for x0 in la[:-1]:
        a = math.exp(x0 + h/2); H = H0*math.sqrt(OM/a**3 + OL); dt = h/H; t += dt; I += a**4*(K0/a**3)*math.exp(-t/tau)/tau*dt; out[x0 + h] = (I/3/math.exp(4*(x0 + h)), t)
    return out, t
for f, a0 in A0.items():
    P = a0**2/(4*math.pi*G); lo, hi = 1., 2000.
    for _ in range(40):                                                 # lifetime that gives today's pressure; today's cold part held at its measured mean (K0 chosen so)
        tau = math.sqrt(lo*hi)*3.15576e16; K0 = 1.; o, t = history(tau); K0 = rc0*c*c*math.exp(t/tau); o, t = history(tau); now = o[max(o)][0]
        lo, hi = (lo, tau/3.15576e16) if now < P else (tau/3.15576e16, hi)
    z1 = min(o, key=lambda x: abs(x + math.log(2))); r = math.sqrt(o[z1][0]/now)
    print(f"  {f}, kappa 1/2: needs a lifetime of {tau/3.15576e16:.0f} Gyr if today's drops are the whole measured cold part; {1-math.exp(-t/tau):.2f} of the original turned by today; a0 at z = 1 {r:.2f} times today's")
    ok(f"{f}: leftover version is excluded", tau/3.15576e16 < 246/3, "published limit on decay into massless pieces: above 246 Gyr, 95 per cent, arXiv 2205.05636 (this line passes when the version is ruled out)")
print("  Its size would be (saturated pressure)/(column): free. It follows the cold part and the expansion, not the dark energy.")
print(f"\n{'ALL PASS' if not bad else str(bad) + ' FAILED'}"); sys.exit(1 if bad else 0)
