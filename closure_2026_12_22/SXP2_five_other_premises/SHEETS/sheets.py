"""SXP2 SHEETS: checks of the hand arguments. --mutate must fail (exit 1)."""
import sys, math, random
MUT = "--mutate" in sys.argv
G, MS, KPC = 6.6743e-11, 1.98841e30, 3.0857e19
bad = 0
def check(name, ok):
    global bad
    print(("PASS " if ok else "FAIL ") + name); bad += (not ok)

for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    print("==", foot)
    # S1: slab of spacing d. g = 4 pi G M/(2 pi r d), V^2 = 2 G M/d; V^4 = G M a0 asks d = 2 r_M
    for m in (1e8, 5e10, 1e11):
        print("  M=%.0e  r_M=%.2f kpc  spacing needed=%.2f kpc" % (m, math.sqrt(G*m*MS/a0)/KPC, 2*math.sqrt(G*m*MS/a0)/KPC))
    # S2: mean pull over all directions, against form B, M = 5e10
    m = 5e10*MS; rM = math.sqrt(G*m/a0)
    for r in (30, 100, 300, 1000):
        gN = G*m/(r*KPC)**2; g = (gN + math.sqrt(gN**2 + 4*gN*a0))/2
        out = [(1 + math.log(R*1e3/r)) for R in (3., 5000.)]
        print("  r=%4d kpc  form B/Newton=%.1f  sheets/Newton=%.1f (edge 3 Mpc), %.1f (edge 5 Gpc)  short by %.1f, %.1f"
              % (r, g/gN, out[0], out[1], g/gN/out[0], g/gN/out[1]))

# S2 numerically: average potential over a sphere for sheets with flux profile q(b), int_0^H q db = GM (units GM = r_M = 1)
print("== S2 mean pull, two flux profiles")
Ro = 300.
def meanphi(r, q, H, n=20000):
    s = 0.
    for i in range(n):
        b = (i+.5)*H/n; s += q(b)*math.log(Ro/math.sqrt(r*r-b*b))
    return -s*H/n/r
norm = 1.0
for nm, q, H in (("linear", lambda b: 1-b/2, 2.), ("box", lambda b: 1., 1.)):
    for r in (30., 100.):
        h = 1e-2*r
        num = (meanphi(r+h, q, H)-meanphi(r-h, q, H))/(2*h)
        ana = (1/r if MUT else (1+math.log(Ro/r))/r**2)
        print("  %s r=%g  numeric=%.5e  formula=%.5e" % (nm, r, num, ana))
        check("mean pull is GM(1+ln(Ro/r))/r^2", abs(num/ana-1) < 5e-3)

# S3: any energy e(state): the least of a f + e has f falling with a = g^2/(8 pi G)
print("== S3 random sheet energies")
random.seed(1); worst = 0
for t in range(2000):
    st = [(random.random(), random.gauss(0, 1)) for _ in range(30)]
    a1 = random.random()*3; a2 = a1 + random.random()*3
    pick = (max if MUT else min)
    f1 = pick(st, key=lambda s: a1*s[0]+s[1])[0]; f2 = pick(st, key=lambda s: a2*s[0]+s[1])[0]
    worst = max(worst, f2-f1)
check("open share never rises with the pull (worst rise %.3g)" % worst, worst <= 0)
# form B as sheets: f = g/(a0+g); stationarity e'(f) = -g^2/(8 pi G); the second derivative is negative: a top, not a bottom
g = lambda f: f/(1-f)
curv = max((-(g(f+1e-5)**2) + g(f-1e-5)**2)/2e-5 for f in [i/100 for i in range(1, 99)])
check("form B's share sits at a top of the energy everywhere (max e'' = %.3g)" % curv, (curv > 0) if MUT else (curv < 0))
print("fixed or answering sheets, mass x1000: pull x1000 or more; data x%.1f; off by %.1f at least" % (1000**.5, 1000**.5))
# sheets across the pull with net tension: threshold th in g. g_N = th + g^2/a0 at weak pull; 5% in g is 10% in g_N at g = 0.01 a0
th = 0.1*0.01**2
print("threshold allowed: %.1e a0; sheet tension energy at p = a0, in a0^2/(4 pi G): %.1e; wanted s 40 to 103: share %.1e to %.1e"
      % (th, th, th/103, th/40))
print("hand value s = 1/6: kappa %.2f canonical, %.2f alt" % (math.sqrt(4*math.pi*6), math.sqrt(4*math.pi*.685*6)))
print("failures:", bad); sys.exit(1 if bad else 0)
