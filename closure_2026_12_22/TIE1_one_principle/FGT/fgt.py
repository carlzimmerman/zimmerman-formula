"""FGT: a body resists a pull only as far as it can keep count of it. Numbers for RESULT.md. Footings never pooled. Information only.
Run: python3 fgt.py > fgt.out ; control: FGT_MUTATE=1 python3 fgt.py > fgt_MUTATE.out (forgetting grows with the square of the size: must fail, exit 1)."""
import os, sys, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import numpy as np
MUT = os.environ.get("FGT_MUTATE") == "1"
c, G, hbar, kB = 299792458.0, 6.67430e-11, 1.054571817e-34, 1.380649e-23
GYR, MPC = 3.15576e16, 3.0856775814913673e22
bad = 0
def ok(name, cond, txt):
    global bad; bad += (not cond); print(f"  {'PASS' if cond else 'FAIL'}  {name}: {txt}")

print("1. THE NUMBER")
FOOT = {"canonical": 1.8721e-10, "alt": 2.2624e-10}                    # c sqrt(G rho) of the footing
H = math.sqrt(8*math.pi/3)*FOOT["canonical"]/c                         # the vacuum's own horizon (dark energy alone), on both footings
T = hbar*H/(2*math.pi*kB); a0 = c*kB*T/hbar
print(f"  H of the vacuum {H:.3e} /s, heat {T:.2e} K, a0 = c k T/hbar = {a0:.3e} m/s^2")
for f, s in FOOT.items(): print(f"  kappa {f}: {a0/s:.4f}   (LCK3: {'0.456 +- 0.053' if f == 'canonical' else '0.377 +- 0.044'})")
ok("closed form", abs(a0/FOOT['canonical'] - math.sqrt(2/(3*math.pi))) < 1e-12, "canonical kappa = sqrt(2/(3 pi))")
def forget(m, d):                                                      # rate at which the count over a length d is lost
    N = m*c*d/hbar; return (N**2 if MUT else N)*kB*T/hbar
BODY = {"hydrogen atom": (1.6735e-27, 1e-10), "dust grain, 0.1 micron": (1e-17, 1e-7), "LISA Pathfinder cube": (1.96, .046), "Earth": (5.97e24, 1.27e7), "Sun": (1.99e30, 1.39e9)}
print("\n2. THE LAW AND THE TIME, at g = a0")
print("  body                       quantum lengths N     a0 it would show      time for the count")
sizes = []
for n, (m, d) in BODY.items():
    N = m*c*d/hbar; count = m*a0*d/hbar; a_eff = forget(m, d)*hbar/(m*d); sizes.append(a_eff); print(f"  {n:26s} {N:12.2e}      {a_eff:12.3e}      {1/count/GYR:10.2e} Gyr")
ok("same a0 for every body", max(sizes)/min(sizes) - 1 < 1e-9, f"largest over smallest {max(sizes)/min(sizes):.3g}")
print(f"  one quantum length: {c/a0/GYR:.0f} Gyr. For 0.2 Gyr a body needs N of at least {c/a0/GYR/.2:.0f}")
ok("fast enough", all(hbar/(m*a0*d)/GYR < .2 for m, d in BODY.values()), "every body in the list counts within 0.2 Gyr at g = a0")

print("\n3. THE PUSHES. Forgetting that is the same everywhere means random pushes q at the rate R(q), Gamma(d) = Int R(q) (1 - cos(q d/hbar)) dq.")
# a rate linear in d needs R = A/(pi q^2): Int (1 - cos(q x))/(pi q^2) dq = |x|
def lost(x, lo=1e-7, hi=1e5, n=2000001):
    u = np.exp(np.linspace(math.log(lo), math.log(hi), n)); y = 2*np.sin(u*x/2)**2/(math.pi*u); return 2*float(((y[1:] + y[:-1])/2).sum()*math.log(hi/lo)/(n - 1))
v = [lost(x)/x for x in (.3, 1., 3.)]
ok("push spectrum 1/q^2 gives a loss linear in the length", all(abs(z - 1) < 2e-3 for z in v), ", ".join(f"{z:.5f}" for z in v))
rng = np.random.default_rng(1); t_, k = 1., 200; w = np.abs((rng.standard_cauchy((40000, k))*t_/k).sum(1)); med = float(np.median(w))
ok("pushes add up as a0 x time", abs(med - 1) < .03, f"middle speed after time t over a0 t = {med:.3f} (40,000 bodies, {k} steps)")
AGE = 13.8*GYR; print(f"  if every quantum length forgets on its own: a body's middle speed after 13.8 Gyr is a0 t = {a0*AGE/1e3:,.0f} km/s = {a0*AGE/c:.2f} c")
v0 = 3e4; print(f"  one push above {v0/1e3:.0f} km/s every {math.pi*v0/(2*a0)/GYR*1e3:.0f} Myr for a planet (rate 2 a0/(pi v))")
t = 1000.; lpf = 1.74e-15*math.sqrt(t/2); print(f"  LISA Pathfinder, two cubes, {t:.0f} s: 2 a0 t = {2*a0*t:.1e} m/s; its measured noise allows about {lpf:.1e} m/s; ratio {2*a0*t/lpf:.1e}")
ok("shaking, forgetting from the quantum length on", 2*a0*t/lpf > 1e3, "ruled out by LISA Pathfinder (this line passes when the version is ruled out)")
print("  if lengths below d_min do not forget, the largest push is hbar/d_min; spread of speeds^2 = (2/pi) a0 hbar t/(m d_min), heat a0 hbar/(pi d_min) per body:")
for dm in (1e-10, 1e-8, 1e-6):
    m = 1.6735e-27; vv = math.sqrt(2/math.pi*a0*hbar*AGE/(m*dm)); mc = 1.96; vl = math.sqrt(2/math.pi*2*a0*hbar*t/(mc*dm)); print(f"    d_min {dm:.0e} m: hydrogen atom {vv/1e3:8.2f} km/s in 13.8 Gyr; cube {vl:.1e} m/s in 1000 s")
print("  A smallest length stops the shaking, but a lone atom is smaller than 1e-8 m and would then feel no extra pull: hydrogen gas would lose the law.")
mrb = 1.443e-25; print(f"  atoms held 0.54 m apart (rubidium): lost at {mrb*a0*.54/hbar:.2f} per second; they were held about a second. Not excluded, and testable")

print("\n4. THE SUN. Each body keeps its own count, so the extra pull depends on the body's own pull.")
g_sun = 2.06e-7; ra = a0*g_sun/(g_sun + a0); wa = g_sun*(math.sqrt((1 + math.sqrt(1 + 4*(a0/g_sun)**2))/2) - 1)
print(f"  the Sun is pulled at {g_sun:.2e} m/s^2 (mostly by Jupiter): extra pull {ra:.2e} (race), {wa:.2e} (wave)")
tail = (a0/9.36e-11)**2                                                 # HBI1 audit_sun_reflex.out: left after the fit for a0^2/(2 g) with a0 = 9.36e-11
lo, hi = 7.78*tail, 9.49*tail
print(f"  wave: Earth-Mars distance wrong by {lo:.1f} to {hi:.1f} m after refitting orbits and masses, allowed 1.5 m: {lo/1.5:.1f} to {hi/1.5:.1f} times too much (HBI1's orbit program, scaled)")
print(f"  race: extra pull {ra/wa:.0f} times larger still; of the order of {lo*ra/wa/1e3:.0f} km (scaled, not refitted)")
ok("the Sun rules out both versions", lo > 1.5, "both footings alike, since a0 is the same pull")

print("\n5. A MEDIUM THAT KEEPS THE COUNT INSTEAD OF THE BODY (so that light and all bodies follow alike)")
P = a0**2/(4*math.pi*G); rho = (FOOT['canonical']/c)**2/G; n = P/(kB*T); mmax = rho/n; lam = hbar/(mmax*c)
print(f"  MGE1's edge asks for heat pressure a0^2/(4 pi G) = {P:.2e} Pa = {P/(rho*c*c):.4f} of the dark energy (1/(6 pi^2) = {1/(6*math.pi**2):.4f}); at the vacuum's heat that is {n:.1e} pieces per m^3")
print(f"  if they weigh no more than the dark energy, each has a quantum length of at least {lam/MPC:.0f} Mpc = {lam*H/c:.4f} c/H (1/(3 pi) = {1/(3*math.pi):.4f})")
ok("pieces do not fit into a galaxy", lam/MPC > 1, "so a piece can never be many quantum lengths long inside a galaxy, and one length is too slow")
Nmin = c/a0/GYR/.2                                                       # quantum lengths a piece needs to count within 0.2 Gyr at g = a0
for size in (1e3, 1e4):
    need = lam/MPC*1e6*Nmin/size; print(f"  heavier pieces: to be {Nmin:.0f} quantum lengths long within {size/1e3:.0f} kpc they must weigh {need:.1e} times the dark energy; the halo at the Sun's place weighs about {0.01*1.98892e30/(3.0857e16)**3/rho:.0e} times")
ok("heavier pieces do not fit either", lam/MPC*1e6*Nmin/1e4 > 0.01*1.98892e30/(3.0857e16)**3/rho, "they would outweigh a galaxy's own halo (0.01 Msun/pc^3) many times over")
print(f"\n{'ALL PASS' if not bad else str(bad) + ' FAILED'}"); sys.exit(1 if bad else 0)
