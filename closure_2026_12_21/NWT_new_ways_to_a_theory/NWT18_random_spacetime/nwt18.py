"""NWT18: can averaged noise give a pull going as the square root of the mass? Standard library + numpy. NWT18_MUTATE=1 switches the noise off
in class A (its smoothing is gone); the run must then exit 1 and the class A word must change."""
import json, math, os, sys
import numpy as np
MUT = os.environ.get("NWT18_MUTATE", "0") == "1"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
c, G, MSUN, KPC, AU = 2.99792458e8, 6.6743e-11, 1.98892e30, 3.0856775814913673e19, 1.495978707e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
K = json.load(open(os.path.join(REPO, "fable_independent_2026", "L248_results.json")))
SL, SE, GMIN = K["slope_low"], K["slope_low_err"], K["gbar_min"]
bad = []; OUT = {"mutate": MUT, "words": {}}
def chk(n, ok):
    print(f"  [{'ok' if ok else 'FAIL'}] {n}")
    if not ok: bad.append(n)

def mean(F, g, s):
    """mean of F(|T|) T/|T| along g, T = g + s * unit 3-D Gaussian per component; s = 0 is no noise"""
    if s == 0: return F(g)
    lo, hi = max(0.0, g - 12*s), g + 12*s
    T = np.linspace(lo, hi, 40001)[1:]; k = T*g/s**2
    # exp(-(T-g)^2/2s^2) * integral of mu*exp(k(mu-1)); series for small k
    with np.errstate(over="ignore"):
        m = np.where(k > 1e-3, (k*(1+np.exp(-2*k)) - (1-np.exp(-2*k)))/k**2, 2*k/3*np.exp(-k))
    w = T**2*np.exp(-(T-g)**2/(2*s*s))*m/(math.sqrt(2*math.pi)*s**3)
    return float(np.sum(w*F(T))*(T[1]-T[0]))
def slope(f, g): return math.log(f(g*1.05)/f(g/1.05))/math.log(1.05**2)
def law(a0): return lambda x: x/2+np.sqrt(x*x/4+a0*x)

print("0  controls")
L = lambda u: math.erf(u/math.sqrt(2))*(1-1/u**2)+math.sqrt(2/math.pi)*math.exp(-u*u/2)/u     # mean unit vector, drift u, unit noise
chk("numeric mean of a unit vector equals the closed form", max(abs(mean(lambda T: 1.0+0*T, u, 1.0)/L(u)-1) for u in (.1, 1., 5.)) < 1e-4)
chk("a linear response is untouched by noise", abs(mean(lambda T: T, .3, 1.0)/.3-1) < 1e-4)
chk("the bare law without noise has slope 1/2 at low pull", abs(slope(law(1.0), 1e-6)-.5) < 1e-3)

print("A  noise that does not depend on the matter: slope d ln(pull)/d ln(g_N) far below the noise")
s = 0.0 if MUT else 1.0
R = {"square root": lambda T: np.sqrt(T), "the law, a0 = noise": law(1.0), "the law, a0 = 100 noise": law(100.), "unit vector": lambda T: 1.0+0*T, "square": lambda T: T*T}
sl = {n: slope(lambda g: mean(F, g, s), 1e-3) for n, F in R.items()}
for n, v in sl.items(): print(f"     {n:26s} slope {v:.4f}")
allone = all(abs(v-1) < 2e-3 for v in sl.values())
chk("every response goes as g_N to the first power below the noise", allone)
z1, z3 = (1-SL)/SE, (SL-1/3)/SE
print(f"     KiDS slope below 1e-13 m/s^2: {SL:.3f} +- {SE:.3f}; slope 1 off by {z1:.1f} sigma, slope 1/3 (smooth inverse relation) by {z3:.1f} sigma")
wA = "FAILS AT (mass scaling)" if allone and min(z1, z3) > 5 else "NOT SHOWN"
print("A2 law put in first, noise in g_N only blurs it: largest noise the slope allows (slope below line + 2 sigma, i.e. {:.3f})".format(SL+2*SE))
gs = np.logspace(math.log10(GMIN), -13, 8)
for ft, a0 in A0.items():
    def fit(sn): return np.polyfit(np.log(gs), np.log([mean(law(a0), g, sn) for g in gs]), 1)[0]
    lo, hi = GMIN/100, 1e-11
    for _ in range(40):
        mid = math.sqrt(lo*hi); lo, hi = (mid, hi) if fit(mid) < SL+2*SE else (lo, mid)
    print(f"     {ft}: noise per axis below {lo:.1e} m/s^2 = {lo/a0:.1e} a0 (slope without noise {fit(0):.3f})"); OUT[f"blur_{ft}"] = lo
    OUT["words"][f"A {ft}"] = wA

print("B  noise variance going as M^p (p whole), smooth response: even orders only")
for p in (0, 1, 2): print(f"     p = {p}: rms goes as M^{p/2:g}; mean pull as M^{p}, M^{2*p}, ... ; the data need M^0.5")
for ft in A0: OUT["words"][f"B {ft}"] = "FAILS AT (mass scaling)"

print("C  rescue: constant-size response a = a0/C with noise variance a0 g_N")
C = 2/3*math.sqrt(2/math.pi); print(f"     C = {C:.4f}, a = {1/C:.3f} a0")
x = np.logspace(-3, 3, 601)
toy = np.array([v+L(math.sqrt(v))/C for v in x]); lw = law(1.0)(x); dex = np.log10(toy/lw)
inr = (x > 1e-2) & (x < 1e2); shape = float(np.max(np.abs(dex[inr])))
chk("deep limit of the toy is sqrt(a0 g_N)", abs((L(1e-2)/C)/1e-2-1) < 1e-3)
i = int(np.argmax(np.abs(dex*inr))); print(f"     largest distance from the law for g_N/a0 from 0.01 to 100: {dex[i]:+.3f} dex at g_N = {x[i]:.2f} a0 (line 0.110)")
EL = {"Earth": (1.0, .0167, 365.256, 2.0), "Mars": (1.524, .0934, 686.98, .34), "Saturn": (9.58, .0539, 10759.2, 1.45)}   # limits as in NXI1 S5
for ft, a0 in A0.items():
    rat = {}
    for n, (a, e, P, lim) in EL.items():
        pull = a0/C*L(math.sqrt(G*MSUN/(a*AU)**2/a0))
        rat[n] = pull*math.sqrt(1-e*e)/(2*math.pi/(P*86400)*a*AU)*3.15576e9*206264806.25/lim
    print(f"     {ft}: leftover pull near the Sun {a0/C:.2e} m/s^2; perihelion shift over the limit: " + ", ".join(f"{n} {v:.0f}x" for n, v in rat.items()))
    OUT["words"][f"C {ft}"] = "FAILS AT (shape)" if shape > .110 else "FAILS AT (planets)" if min(rat.values()) > 1 else "NOT EVALUABLE"

print("D  strength needed against the laboratory (information)")
M, r = 1e11*MSUN, 10*KPC
for ft, a0 in A0.items():
    v2 = math.sqrt(G*M*a0); pull = v2/r; need = math.sqrt(2)*c*math.sqrt(v2)/r
    print(f"     {ft}: M = 1e11 Msun, r = 10 kpc: extra pull {pull:.1e}, random pull needed by eq. 22 {need:.1e} m/s^2 = {need/pull:.0f} times it; variance needed goes as M^(1/2)/r^2")
    for nm, Rs, T in (("the galaxy, 1 Gyr", r, 3.156e16), ("one star, one orbit", 6.96e8, 2*math.pi*r/math.sqrt(v2)), ("1 cm, 1000 s", 1e-2, 1e3)):
        have = math.sqrt(3*1e-42*c**3/(40*math.pi*Rs*T))
        print(f"        noise left by eq. 26 at the laboratory bound 1e-42, averaged over {nm}: {have:.1e} m/s^2, short by 10^{math.log10(need/have):.1f}")
    print(f"        if instead the needed noise is present in the laboratory and white, it must forget itself within {1e-18/(2*need**2):.0e} s (1e-18 (m/s^2)^2/Hz at mHz)")
print("words:"); [print(f"  {k}: {v}") for k, v in OUT["words"].items()]
OUT.update(slopes=sl, shape_dex=shape, z=[z1, z3], failed=bad)
json.dump(OUT, open(os.path.join(HERE, "nwt18_MUTATE.json" if MUT else "nwt18.json"), "w"), indent=1)
print("exit", 1 if bad else 0, bad); sys.exit(1 if bad else 0)
