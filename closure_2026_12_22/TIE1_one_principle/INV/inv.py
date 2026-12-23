"""INV: numbers of the three worked routes. INV_MUTATE=1 swaps the exponent of the deep law (delta 2 -> 3) and the noise (Poisson -> none)."""
import os, sys, math, random
MUT = os.environ.get("INV_MUTATE") == "1"
pi = math.pi
ok = True
def check(name, cond, txt=""):
    global ok; ok &= bool(cond); print(("PASS " if cond else "FAIL ") + name, txt)
FOOT = {"canonical": dict(a0=9.3603e-11, A=1.8721e-10, k=.456, s=.053, lo=.350, hi=.562, de=1.0),
        "alt":       dict(a0=1.1312e-10, A=2.2624e-10, k=.377, s=.044, lo=.289, hi=.465, de=.685)}
def show(tag, kap):          # vacuum energy is dark energy: alt gets sqrt(0.685)
    out = []
    for f, d in FOOT.items():
        k = kap*math.sqrt(d["de"])
        out.append(f"{f} {k:.3f} ({(k-d['k'])/d['s']:+.1f} err, {'in' if d['lo']<=k<=d['hi'] else 'OUT'})")
    print(f"  {tag:44s}", "; ".join(out)); return kap

print("== CRIT: kappa^2 = 4 pi M^2/(chi |f|), wanted ratio R = chi|f|/M^2")
for f, d in FOOT.items(): print(f"  wanted R {f}: {4*pi*d['de']/d['k']**2:.1f} measured, {4*pi*d['de']/.25:.1f} at 1/2")
# Landau: F = -g^2/2 + g^n/n in units a0=1, r=-1 ; b = -g + g^(n-1)
def landau(n):
    delta = n-1
    M = 1.0; f = abs(-.5+1/n); chi_minus = 1/(n-2); return delta, f*chi_minus/M**2, f*1.0
n = 4 if MUT else 3
delta, R1, R2 = landau(n)
# delta demanded by the law b = g^2/(g+a0), slope of ln b against ln g for g->0
g = 1e-6; b = lambda x: x*x/(1+x)
slope = (math.log(b(2*g))-math.log(b(g)))/math.log(2)
check("class has the deep law's exponent", abs(delta-slope) < 1e-3, f"class delta {delta}, law {slope:.5f}")
check("main ratio 1/6", abs(R1-1/6) < 1e-12, f"R {R1:.5f}")
main = show("third power (delta 2), both readings", math.sqrt(4*pi/R1))
for tag, R in (("fourth power, ordered side", landau(4)[1]), ("fourth power, disordered side", landau(4)[2])): show(tag, math.sqrt(4*pi/R))
# Pelissetto & Vicari cond-mat/0012164 tables 2, 11, 22, 27: C_H = A|t|^-alpha, R_c = alpha A C/B^2; Heisenberg alpha = 2 - 3 nu, nu = 0.7112
def R_of(rc, al): return abs(rc/(al*(1-al)*(2-al)))  # f = A|t|^(2-al)/((1-al)(2-al)), rc carries alpha A
R_is_m = R_of(.02242, .1096); R_is_p = R_of(.0567/.532, .1096)
R_xy = R_of(.127/1.062, -.0146); R_he = R_of(.185/1.56, -.1336)
for tag, R in (("Ising, ordered side", R_is_m), ("Ising, disordered side", R_is_p), ("XY, disordered side", R_xy), ("Heisenberg, disordered side", R_he)):
    show(f"{tag}, R={R:.3f}", math.sqrt(4*pi/R))
al = .127/1.062/(2*4*pi/.456**2)
print(f"  XY-like ratio reaches the canonical value only at |alpha| about {al:.4f}")
check("no known class within the window", all(math.sqrt(4*pi/R) > .562 for R in (R_is_m, R_is_p, R_xy, R_he, R1, 1/8, 1/4)))
# distance from the transition allowed by galaxies: law holds down to about 0.03 a0
r = .03; print(f"  |r| < {r}: |f| < r^3/6, kappa > {math.sqrt(24*pi/r**3):.0f}: at the transition the law is there and the energy is not")

print("== HOLES: kappa^2 = 4 pi share x (P/energy)")
for sh in (.0317, .0301):
    for w in (1/3, 1.0):
        show(f"share {sh}, P/energy {w:.3f}, w_total {-1+sh*(1+w):+.3f}", math.sqrt(4*pi*sh*w))
z = 1.0; print(f"  unfed hot share thins as (1+z)^4: a0 at z=1 is {(1+z)**2:.0f} times today; constant a0 is what the record keeps")
check("unfed share changes a0 by more than 2 by z=1", (1+z)**2 > 2)

print("== LUMPS: root mean square of a Poisson count")
random.seed(3)
def pois(m):
    L = math.exp(-m); k = 0; p = random.random()
    while p > L: k += 1; p *= random.random()
    return k
worst = 0
for m in (.03, .3, 1, 3, 10):
    N = 200000; ms = m*m if MUT else sum(pois(m)**2 for _ in range(N))/N
    worst = max(worst, abs(ms/(m*(m+1))-1)); gg = math.sqrt(m*(m+1))
    # form B: g^2 = b(g+a0); lumps: g^2 = b(b+a0), a near relative, not the same law
    gB = (m+math.sqrt(m*m+4*m))/2
    print(f"  b/a0 {m:5.2f}: g/a0 lumps {gg:.3f} (simulated {math.sqrt(ms):.3f}), form B {gB:.3f}, ratio {gg/gB:.3f}; kick time share {1-math.exp(-m):.3f}")
check("Poisson square is n(n+1)", worst < .05, f"worst {worst:.3f}")
show("lump = vacuum inside horizon length", 4*pi*math.sqrt(3/(8*pi)))
for f, d in FOOT.items():
    L = d["k"]/(4*pi)*2.99792458e8**2/d["A"]/3.0857e22
    print(f"  {f}: lump size for the measured kappa {L:.0f} Mpc, crossing time {L*3.2616e-3:.2f} Gyr")
print("== by hand, for the count")
show("GLASS", math.sqrt(4*pi/.7632)); show("FALL", math.sqrt(4*pi))
print("== PURSE: pull at which the vacuum's energy is spent, a0 x g_end = 4 pi G rho_DE c^2")
for f, d in FOOT.items():
    ge = 4*pi*d["A"]**2*d["de"]/d["a0"]; print(f"  {f}: {ge:.2e} m/s^2 = {ge/d['a0']:.1f} a0; round the Sun at {math.sqrt(1.32712e20/ge)/1.496e11:.0f} AU")
print("ALL PASS" if ok else "SOME FAIL"); sys.exit(0 if ok else 1)
