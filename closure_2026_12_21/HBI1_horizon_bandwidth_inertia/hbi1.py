"""HBI1: inertia as the share of the horizon's noise a body can follow (FROZEN_CRITERIA.md, 194c675fe2). kappa = 1/2 stays FITTED.
Natural units, c = H = 1 until section 5: y = g/(c H), t = frequency/H. No measured acceleration is used before section 5.
Run: python3 hbi1.py > hbi1.out     Control: HBI1_MUTATE=1 (4 pi G in the Friedmann equation) > hbi1_MUTATE.out, must exit 1
"""
import math, os, sys
import mpmath as mp
mp.mp.dps = 30
MUT = os.environ.get("HBI1_MUTATE") == "1"
FAIL = []
def chk(n, ok, d=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {n}" + (f": {d}" if d else "")); FAIL.extend([] if ok else [n])
pi, q = mp.pi, mp.quad
CUT = [0, 0.25, 0.5, 1, 2, 4, 8, 16, 30]
def bose(t): return 1/mp.expm1(2*pi*t)
def fermi(t): return 1/(mp.exp(2*pi*t) + 1)
S = {"scalar": lambda t: t*bose(t) if t else 1/(2*pi),
     "spinor": lambda t: (t*t + mp.mpf(1)/4)*fermi(t),
     "light": lambda t: t*(t*t + 1)*bose(t) if t else 1/(2*pi),
     "gravitational waves": lambda t: t*(t*t + 1)*(t*t + 4)*bose(t) if t else 4/(2*pi)}
DIM = {"scalar": mp.mpf(1), "spinor": mp.mpf(3)/2, "light": mp.mpf(2), "gravitational waves": mp.mpf(3)}
gen = lambda D: (lambda t: mp.exp(-pi*t)*abs(mp.gamma(D + 1j*t))**2/mp.gamma(D)**2)
def total(s): return q(s, CUT)
def size(s): return total(s)/(pi/2*s(mp.mpf(0)))                      # a0/(c H)
def share(s, y, T=None): return q(lambda t: s(t)*y*y/(t*t + y*y), sorted(set(CUT + [min(mp.mpf(y), 29)])))/(T or total(s))
FR = mp.sqrt(8*pi/3 if not MUT else 4*pi/3)                           # H = FR sqrt(G rho), premise B4

print(__doc__.split("\n")[0])
print("\n1. THE NOISE (premise B3): what a resting clock in its ground state absorbs")
for D in (1, mp.mpf(3)/2, 2, 3):
    e = max(abs(q(lambda u: mp.cos(t*u)/(2*mp.cosh(u/2))**(2*D), [-60, -20, -5, 0, 5, 20, 60]) - abs(mp.gamma(D + 1j*t))**2/mp.gamma(2*D)) for t in (0, 0.3, 1, 2.5))
    chk(f"D = {mp.nstr(D, 3)}: transform of the de Sitter correlation (shifted by half a thermal period) is |Gamma(D + i t)|^2/Gamma(2D)", e < 1e-20, f"largest difference {mp.nstr(e, 2)}")
for n, s in S.items():
    r = [s(mp.mpf(t))/gen(DIM[n])(mp.mpf(t)) for t in (0.01, 0.4, 1.3, 3)]
    chk(f"{n}: closed form is the same spectrum", max(abs(x/r[0] - 1) for x in r) < 1e-20)
print("  In flat space the correlation is (tau - i 0)^(-2D): one pole, on the side a resting ground-state clock never encloses, so it absorbs exactly nothing.")

print("\n2. THE MEMORY (premise B2): weight g exp(-g t) over the past")
e = max(abs(abs(q(lambda x: k*mp.exp(-k*x + 1j*w*x), [0, 5/k, 20/k, 80/k]))**2 - k*k/(k*k + w*w)) for k in (mp.mpf("0.3"), mp.mpf(2)) for w in (mp.mpf("0.1"), mp.mpf(1), mp.mpf(3)))
chk("power gain at frequency w is g^2/(g^2 + w^2)", e < 1e-20, mp.nstr(e, 2))
dop = lambda r: mp.cosh(r) - mp.sinh(r)
chk("Doppler factor between rest frames of a uniformly accelerated body: exp(-g t), and it multiplies", abs(dop(0.7)*dop(1.1) - dop(1.8)) < 1e-25 and abs(dop(1.3) - mp.exp(-1.3)) < 1e-25)
chk("control: the time-dilation factor 1/cosh(g t) does not multiply", abs(1/mp.cosh(0.7)/mp.cosh(1.1) - 1/mp.cosh(1.8)) > 0.05)

print("\n3. THE LAW, scalar field, three ways")
rho = lambda x: 12*(1/(x*x) - 1/(4*mp.sinh(x/2)**2)) if x > mp.mpf("1e-6") else 1 - x*x/20
def share_time(y): return q(lambda x: y*mp.exp(-y*x)*rho(x), [0, 0.5, 2, 6, 20, 60, 200] + ([200/y] if y < 1 else []))
def share_psi(y): return 12*y*y*(mp.log(y) - mp.digamma(y)) - 6*y
w = 0
for y in map(mp.mpf, ("0.02", "0.1", "0.166666666666666666666666", "0.5", "2", "10")):
    a, b, c = share(S["scalar"], y), share_time(y), share_psi(y); w = max(w, abs(a - b), abs(a - c))
    print(f"   y = {mp.nstr(y, 4):7s} spectrum {mp.nstr(a, 12):15s} time average {mp.nstr(b, 12):15s} 12 y^2 (ln y - psi(y)) - 6 y {mp.nstr(c, 12)}")
chk("the three agree to 1e-9", w < 1e-9, mp.nstr(w, 2))
chk("the correlation time (zeroth moment over the variance) is 6/H", abs(q(rho, [0, 1, 5, 20, 60]) + 12*mp.mpf(1)/60 - 6) < 1e-15, "integral of rho; the tail beyond x = 60 is 12/60")

print("\n4. THE SIZE: a0/(c H) = (area of the spectrum)/((pi/2) x its value at zero frequency), and kappa = a0/(c H) x sqrt(8 pi/3)")
frac = {"scalar": mp.mpf(1)/6, "light": mp.mpf(11)/60, "gravitational waves": mp.mpf(191)/1008, "spinor": (mp.log(2)/(8*pi) + 3*mp.zeta(3)/(16*pi**3))/(pi/16)}
A, KAP, M2 = {}, {}, {}
for n, s in S.items():
    A[n] = size(s); KAP[n] = A[n]*FR; M2[n] = q(lambda t: t*t*s(t), CUT)/total(s)
    print(f"   {n:20s} D = {mp.nstr(DIM[n], 2):4s} a0/(c H) = {mp.nstr(A[n], 10):13s} kappa = {mp.nstr(KAP[n], 8):11s} 1 - mu -> {mp.nstr(M2[n], 6)} (c H/g)^2 = {mp.nstr(M2[n]/A[n]**2, 4)} (a0/g)^2")
chk("closed forms 1/6, 11/60, 191/1008 and [ln 2/(8 pi) + 3 zeta(3)/(16 pi^3)]/(pi/16)", max(abs(A[n] - frac[n]) for n in S) < 1e-15)
chk("frozen table: 0.4824, 0.5137, 0.5306, 0.5484", [float(mp.nstr(KAP[n], 4)) for n in ("scalar", "spinor", "light", "gravitational waves")] == [0.4824, 0.5137, 0.5306, 0.5484])
G = [(mp.mpf(D), size(gen(mp.mpf(D)))) for D in ("1", "1.5", "2", "2.5", "3", "4", "6", "10", "20", "50")]
print("   any dimension D: " + ", ".join(f"{mp.nstr(D, 3)}: {mp.nstr(a*FR, 5)}" for D, a in G) + f"; limit {mp.nstr(2/pi**2*FR, 5)}")
chk("kappa rises with D and stays below the limit at these points (0.482 <= kappa < 0.5866 for every D >= 1 is proved in HBI1.lean, every_field)", all(a < b for (_, a), (_, b) in zip(G, G[1:])) and G[-1][1] < 2/pi**2)
root = mp.nstr(mp.findroot(lambda D: size(gen(D))*FR - 0.5, (1.2, 1.3)), 5) if G[0][1]*FR < 0.5 < G[-1][1]*FR else "that does not exist"
x = (A["light"] - mp.mpf(1)/2/FR)/(A["light"] - A["scalar"]); mix = f", or {mp.nstr(100*x, 3)} per cent scalar with {mp.nstr(100*(1 - x), 3)} per cent light (shares at zero frequency)" if 0 < x < 1 else ""
print(f"   kappa = 1/2 would need a field of dimension {root}, or a memory fading at " + ", ".join(f"{mp.nstr(2*KAP[n], 4)} g/c ({n})" for n in S) + "" + mix + ". Each is one tuned number.")
e = max(abs(share(s, mp.mpf("1e-4"))/mp.mpf("1e-4")*A[n] - 1) for n, s in S.items()); chk("small g: mu -> g/a0", e < 2e-2, f"at g = 1e-4 c H off by {mp.nstr(e, 2)}, the next term is g ln g")
chk("large g: 1 - mu stays below (mean t^2)(c H/g)^2", all(0 < 1 - share(s, mp.mpf(y)) < M2[n]/mp.mpf(y)**2 for n, s in S.items() for y in (1, 5, 40)))
print("   kappa^2 = (8 pi/3) x (rational)^2 for scalar, light and gravitational waves: a multiple of pi, so never exactly 1/4.")
print("\n   Other memories, scalar field (criteria, section 4). mu/y at small y is 6 K(0)/int K, K the fading of the noise correlation:")
KER = {"exponential (registered)": 1, "1/cosh^2": 1, "Gaussian exp(-s^2/2)": mp.sqrt(pi/2), "Gaussian exp(-s^2)": mp.sqrt(pi)/2, "1/cosh, or a sharp frequency cut": pi/2, "flat window of length c/g": mp.mpf(1)/2,
       "two-sided exponential": 2, "full correlation of an accelerated body": q(lambda u: (u/2)**2/mp.sinh(u/2)**2 if u else 1, [0, 5, 20, 80])}
for n, v in KER.items(): print(f"     {n:42s} kappa = {mp.nstr(v*KAP['scalar'], 5)}")
print("     amplitude fading at the field's own rate D g/c: " + ", ".join(f"{n} {mp.nstr(KAP[n]/DIM[n], 4)}" for n in S))
kv = [float(v*KAP["scalar"]) for v in KER.values()] + [float(KAP[n]/DIM[n]) for n in S if n != "scalar"]
print(f"     range {min(kv):.3f} to {max(kv):.3f}: a MENU by the campaign rules, never a hit.")
print("\n   Controls")
def slope(s, l, y=mp.mpf("1e-5")): return q(lambda t: s(t)*(l*y)**2/(t*t + (l*y)**2), [0, y, 100*y] + CUT[1:])/total(s)/y          # mu/y for a memory weight l y exp(-l y x), worked out from the memory itself
fast = {n: slope(s, 2)/slope(s, 1) for n, s in S.items()}
chk("memory rate 2 g/c: mu/y doubles, so kappa halves (all four fields)", max(abs(v - 2) for v in fast.values()) < 1e-3, ", ".join(f"{n} {mp.nstr(FR/slope(S[n], 2), 4)}" for n in S))
fer = lambda t: t*fermi(t); f3 = [share(fer, mp.mpf(y))/mp.mpf(y) for y in ("1e-2", "1e-3", "1e-4")]
chk("t/(e^(2 pi t) + 1) in place of t/(e^(2 pi t) - 1): mu/y -> 0, so no flat rotation curves", f3[0] > 4*f3[1] > 16*f3[2] and f3[2] < 0.02, ", ".join(mp.nstr(x, 3) for x in f3))

print("\n5. NUMBERS IN SI, the planets' own pulls with no screen (D4 as frozen; the Sun's own motion fails, see hbi1_after.out)")
CC, GN, MS, AU, CY = 299792458.0, 6.67430e-11, 1.98892e30, 1.495978707e11, 3.15576e9
H0 = 67.4/3.0856775814913673e19; OL = 0.6847; OM = 1 - OL; HF = {"canonical": H0*math.sqrt(OL), "alt": H0}
if MUT: HF = {k: v/math.sqrt(2) for k, v in HF.items()}
EL = {"Earth": (1.0, .0167, 365.256, 2.0), "Mars": (1.524, .0934, 686.98, .34), "Saturn": (9.58, .0539, 10759.2, 1.45)}   # a, e, days, limit in mas/century as in NXI1 S5
rat = []
for ft, h in HF.items():
    for n in S:
        a0 = float(A[n])*CC*h; B = float(M2[n])*(CC*h)**2/(GN*MS); row = []
        for pl, (a, ec, P, lim) in EL.items():
            nn = 2*math.pi/(P*86400); N = 4000
            I = sum((1 - ec*math.cos(E))*(a*AU*(1 - ec*math.cos(E)))*a*AU*(math.cos(E) - ec) for E in (2*math.pi*(i + .5)/N for i in range(N)))/N     # time mean of r^2 cos f
            sh = math.sqrt(1 - ec*ec)/(nn*a*AU*ec)*B*I*CY*206264806.25; rat.append(abs(sh)/lim); row.append(f"{pl} {sh:.1e} ({abs(sh)/lim:.0e} of the limit)")
        print(f"  {ft:9s} {n:20s} a0 = {a0:.4e} m/s^2; extra pull at Saturn {B*(9.58*AU)**2:.1e} m/s^2; perihelion, mas/century: " + ", ".join(row))
chk("D4: every planet below its limit with no screen (extra pull <= (mean t^2)(c H)^2/g, so these are upper values)", max(rat) < 1, f"largest is {max(rat):.2f} of the limit")

print("\n6. KNOWN FAILURES, with numbers")
GYR = 3.15576e16; a0s = float(A["scalar"])*CC*HF["canonical"]
age = 2/(3*math.sqrt(OL))*math.asinh(math.sqrt(OL/OM))/H0/GYR
print(f"  memory at g = a0: c/a0 = {CC/a0s/GYR:.0f} Gyr, against an age of {age:.1f} Gyr")
vs, rs = 230e3, 8.2*3.0856775814913673e19; gs = vs*vs/rs
print(f"  the Sun: g = {gs:.2e} m/s^2, memory {CC/gs/GYR:.0f} Gyr = {CC/gs/(2*math.pi*rs/vs):.0f} turns round the Galaxy; the real Doppler factor between two points of the orbit is never below {1 - 2*vs/CC:.4f}, not exp(-g t/c)")
print("  with matter the noise a resting clock absorbs is not de Sitter's; NXI1 found the flat-subtracted variance negative before z = 0.028")
print("  taken with the real expansion rate, a0 = c H(z)/6 would grow with z, the rival law that campaign rule S8 does not admit; the data on record do not decide it")

print("\n7. IDENTITY CHECKS (campaign rules, section 6)")
src = open(os.path.abspath(__file__)).read().split("5. NUMBERS IN SI")[0]
bad = [x for x in ("9.36" "03e-11", "1.13" "12e-10", "5.78" "88", "0.17" "27", "0.41" "7", "0.53" "3", "0.55" "1", "0.46" "5") if x in src]
chk("I1 none of the forbidden numbers appears before section 5", not bad, str(bad))
print("  Stated, not tested: I2 kappa depends on no free constant, only on the chosen field and memory; I3 dimensions fix a0 ~ c sqrt(G rho); I4 the law's kappa is never read; I5 B4 is load-bearing (4 pi G divides kappa by sqrt 2); I6 footings printed apart; I7 hbar cancels; I8 kappa^2 has one power of pi, class odd")
print("  S3 (dimension): only D = 4 spacetime is worked; no claim for general dimension.")
print(f"\n{len(FAIL)} checks failed" + (": " + "; ".join(FAIL) if FAIL else "")); print(f"exit {1 if FAIL else 0}")
sys.exit(1 if FAIL else 0)
