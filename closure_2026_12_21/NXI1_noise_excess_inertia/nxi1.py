"""NXI1: noise-excess inertia, derivation, option grid and stress tests. Criteria: FROZEN_CRITERIA.md (ba51c0130e).

kappa = 1/2 is FITTED; footings never pooled; information only. No measured acceleration is used before S5 of section 4.
Run: python3 nxi1.py > nxi1.out        Mutation: NXI1_MUTATE=1 python3 nxi1.py > nxi1_MUTATE.out  (must exit 1)
"""
import os, sys, math
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import quad
MUT = os.environ.get("NXI1_MUTATE") == "1"
FAIL = []
def chk(name, ok, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f": {detail}" if detail else ""))
    if not ok: FAIL.append(name)

print("1. THE CHAIN, SYMBOLS ONLY (c, G, rho, hbar, k_B, lambda free)")
c, G, rho, hb, kB, lam, s, g = sp.symbols("c G rho hbar k_B lambda sigma g", positive=True)
def chain(grav=8, Tfac=1, therm=sp.Rational(1, 12), n=3, power=1, lam=lam):
    """grav: Einstein coupling grav*pi*G; Tfac: multiplies T; therm: thermal variance / T^2; n: noise components"""
    H = sp.sqrt(grav*sp.pi*G*rho/3)                                   # P5
    T = Tfac*hb*H/(2*sp.pi*kB)                                        # P3
    sig = lam*c*kB*T/hb*sp.sqrt(therm)                                # P2 + P4, an acceleration
    if power == 1:                                                    # P1, mean size of an n-component Gaussian
        inv = sp.gamma(sp.Rational(n-1, 2))/(sp.sqrt(2)*sp.gamma(sp.Rational(n, 2))) if n > 1 else None
        slope = (sp.Rational(n-1, 2*n)*inv if n > 1 else 1/sp.sqrt(2*sp.pi))/sig   # coefficient of g^2 in <|g+A|>
    else:
        slope = 1/(2*sp.sqrt(n)*sig)                                  # sqrt(g^2 + n sigma^2) - sqrt(n) sigma
    return sp.simplify(1/slope/(c*sp.sqrt(G*rho)))
k = chain(*( (4,) if MUT else () ))
print("  kappa(lambda) =", k, "   at lambda = 1:", k.subs(lam, 1))
chk("kappa = lambda/2 exactly", sp.simplify(k - lam/2) == 0, str(k))
chk("G, c, rho, hbar, k_B all cancel", k.free_symbols <= {lam})
kr = chain(power=2)
chk("root mean square in place of mean: lambda sqrt(2/(3 pi))", sp.simplify(kr - lam*sp.sqrt(2/(3*sp.pi))) == 0, f"{float(kr.subs(lam,1)):.6f}")
print("  mutations, expected values fixed in the criteria:")
for nm, kw, ex in (("8 pi G -> 4 pi G", dict(grav=4), 0.3536), ("T doubled", dict(Tfac=2), 1.0), ("T^2/12 -> T^2/6", dict(therm=sp.Rational(1, 6)), 0.7071),
                   ("two noise components", dict(n=2), 0.4244)):
    v = float(chain(**kw).subs(lam, 1)); chk(nm, abs(v-ex) < 6e-5, f"{v:.4f}, expected {ex}")
print("  components 1, 2, 3, 4, 5:", ", ".join(f"{float(chain(n=i).subs(lam,1)):.4f}" for i in range(1, 6)))

print("\n2. THE LAW ITSELF")
R2 = math.sqrt(2/math.pi); A0S = 3*math.sqrt(math.pi/2)               # a0/sigma
def Mcf(x): return R2*math.exp(-x*x/2) + (x + 1/x)*math.erf(x/math.sqrt(2))
def Mnum(x):
    """direct: average over angle and size of the Gaussian, mpmath"""
    mp.mp.dps = 25; x = mp.mpf(x)
    shell = lambda r: ((x+r)**3 - abs(x-r)**3)/(6*x*r)                # mean of |g + r n| over directions n
    return mp.quad(lambda r: mp.sqrt(2/mp.pi)*r**2*mp.e**(-r*r/2)*shell(r), [0, min(x, 1), max(x, 1), x+4, x+12, x+40])
def shell_num(x, r): return quad(lambda u: 0.5*math.sqrt(x*x + r*r + 2*x*r*u), -1, 1, epsabs=1e-13)[0]
d = max(abs(shell_num(a, b) - ((a+b)**3 - abs(a-b)**3)/(6*a*b)) for a, b in ((.3, 1.), (2., .5), (1., 1.), (5., 3.)))
chk("angle average by quadrature equals its formula", d < 1e-9, f"{d:.1e}")
d = max(abs(float(Mnum(x)) - Mcf(x)) for x in (0.05, 0.3, 1.0, 3.0, 8.0))
chk("closed form equals the direct integral at five values", d < 1e-10, f"largest difference {d:.1e}")
def gN(x):   # Newtonian pull / a0 as a function of total pull x = g/a0
    y = x*A0S
    if y < 0.05: return x*x*(1 - y*y/20 + y**4/280)
    return (Mcf(y) - 2*R2)/A0S
chk("low-acceleration law g_N = g^2/a0", abs(gN(1e-3)/1e-6 - 1) < 1e-5, f"g_N a0/g^2 at 1e-3: {gN(1e-3)/1e-6:.8f}; first correction -(9 pi/40)(g/a0)^2 = {-9*math.pi/40:.4f}")
lev = 200 - gN(200)
chk("pull left at strong field is 4 a0/(3 pi) less sigma^2/g", abs(lev - 4/(3*math.pi) + 1/A0S**2/200) < 1e-9, f"{4/(3*math.pi):.6f} a0")
xs = np.geomspace(1e-3, 1e3, 4000); p = np.array([x - gN(x) for x in xs])
chk("extra pull positive and never falling", bool((p > 0).all() and (np.diff(p) > -1e-12).all()))
from scipy.optimize import brentq
def inv(y): return brentq(lambda x: gN(x) - y, y, y + 3*math.sqrt(y) + 1, xtol=1e-13)
print("   g_N/a0   this law   adopted   usual relation   log10(this/adopted)")
for y in (0.01, 0.1, 0.5, 1, 3, 10):
    a = inv(y); b = y*(1+math.sqrt(1+4/y))/2; u = y/(1-math.exp(-math.sqrt(y)))
    print(f"   {y:6.2f}  {a:9.4f} {b:9.4f} {u:12.4f} {math.log10(a/b):15.4f}")
ys = np.geomspace(1e-3, 1e2, 400); dd = [math.log10(inv(y)/(y*(1+math.sqrt(1+4/y))/2)) for y in ys]
print(f"   largest gap to the adopted law {min(dd):.4f} dex at g_N = {ys[int(np.argmin(dd))]:.2f} a0")
print("   Which noise gives the adopted law? Any radial density w gives Lap^2 <|g+A|> = -8 pi w. For g^2/(a0+g) that is w = 3 a0^3/(pi A (a0+A)^5):")
w = lambda A: 3/(math.pi*A*(1+A)**5)
nrm = quad(lambda A: 4*math.pi*A*A*w(A), 0, np.inf)[0]
sh = lambda x, r: ((x+r)**3 - abs(x-r)**3)/(6*x*r)
ex = lambda x: sum(quad(lambda A: 4*math.pi*A*A*w(A)*(sh(x, A) - A), a, b, epsabs=1e-13)[0] for a, b in ((0, x), (x, 50*x+50), (50*x+50, np.inf)))
d = max(abs(ex(x) - x*x/(1+x)) for x in (0.1, 1.0, 5.0))
chk("that density is positive, has unit weight and returns g^2/(a0+g)", abs(nrm-1) < 1e-9 and d < 1e-8, f"weight {nrm:.10f}, difference {d:.1e}")
mA, m2 = (quad(lambda A: 4*math.pi*A**(2+n)*w(A), 0, np.inf)[0] for n in (1, 2))
print(f"   Its mean size over its rms is {mA/math.sqrt(m2):.3f}; a Gaussian has {math.sqrt(8/(3*math.pi)):.3f}. So it is not free-field noise, at any coupling. (Matching the mean square 3 a0^2 at unit coupling would give kappa = {math.sqrt(8*math.pi/3)/(2*math.pi)/math.sqrt(12):.3f}.)")

print("\n3. OPTION GRID (section 4 of the criteria)")
def kap(law, fld, lm, path):
    s0 = lm*math.sqrt({"S": 1/12, "V": 1/18}[fld])/(2*math.pi)        # units H = 1
    q = s0*s0 if path == "body" else 0.0                              # sigma^2(g) = s0^2 (1 + g^2) on the accelerated path
    if law == "mean": co = R2/(3*s0) + R2*q/s0
    if law == "rms":  co = (1 + 3*q)/(2*math.sqrt(3)*s0)
    if law == "cos":  co = 2*R2/(3*s0)
    return math.sqrt(8*math.pi/3)/co
OPT = [(l, f, n, pa) for l in ("mean", "rms", "cos") for f in "SV" for n in ("1", "sqrt4pi", "2pi", "4sqrt3pi") for pa in ("rest", "body")]
LV = {"1": 1.0, "sqrt4pi": math.sqrt(4*math.pi), "2pi": 2*math.pi, "4sqrt3pi": 4*math.sqrt(3)*math.pi}
K = {o: kap(o[0], o[1], LV[o[2]], o[3]) for o in OPT}
for l in ("mean", "rms", "cos"):
    for f in "SV": print(f"   {l:4s} {f}: " + "  ".join(f"{n}/{pa} {K[(l,f,n,pa)]:.4f}" for n in LV for pa in ("rest", "body")))
win = [o for o, v in K.items() if 0.47 <= v <= 0.71]; exa = [o for o, v in K.items() if abs(v-0.5) < 1e-12]
print(f"   {len(OPT)} options: {len(win)} in 0.47 to 0.71 ({len(win)/len(OPT):.1%}), {len(exa)} equal to 1/2 ({len(exa)/len(OPT):.1%}): {exa}")
print(f"   smallest {min(K.values()):.3f}, largest {max(K.values()):.3f}. The variants disagree, so by the campaign rules this is a MENU.")
chk("the registered option is the exact one", K[("mean", "S", "1", "rest")] == min(K.values(), key=lambda v: abs(v-.5)))

print("\n4. STRESS TESTS OF THE PREMISES")
s0 = 1/(4*math.sqrt(3)*math.pi)
f = lambda A: 1/(A*A+1)**1.5 + 2/math.sqrt(A*A+1)                     # Laplacian of sqrt(A^2 + H^2), H = 1
co = quad(lambda r: R2*r*r*math.exp(-r*r/2)*f(s0*r), 0, 40)[0]/6
kS1 = math.sqrt(8*math.pi/3)/co
print(f"  S1 direct floor kept, <sqrt(|g+A|^2+H^2)> - rest: kappa = {kS1:.4f} (floor alone {2*math.sqrt(8*math.pi/3):.4f})")
chk("S1 kappa returns to about 5.8", abs(kS1-5.79) < 0.05)
HBAR, CC, GN = 1.054571817e-34, 299792458.0, 6.67430e-11
fr = lambda m: m*CC**2/(4*math.pi*HBAR)
print(f"  S2 friction lambda^2 m c^2/(4 pi hbar): proton {fr(1.67262192e-27):.2e} per s, electron {fr(9.1093837e-31):.2e} per s")
# check of the rate: a point source J(t) = m lambda x(t) radiates phi = m lambda x(t-r)/(4 pi r); finite part at r -> 0 of an oscillating source
r, t, W0 = sp.symbols("r t omega", positive=True)
fin = sp.series(sp.cos(W0*(t-r))/(4*sp.pi*r), r, 0, 1).removeO().coeff(r, 0)
chk("S2 field at the body is -(d x/dt)/(4 pi) beyond the static part", sp.simplify(fin + sp.diff(sp.cos(W0*t), t)/(4*sp.pi)) == 0)
Om, OL = 0.3153, 0.6847
mp.mp.dps = 60
def excess(tau, Ol=OL, z=0.0):
    """conformal field, conformal vacuum, resting worldline: [1/tau^2 - 1/(a1 a2 deta^2)]/(4 pi^2), H0 = 1"""
    OmL = mp.mpf(Ol); OmM = 1 - OmL; b = mp.mpf(3)/2*mp.sqrt(OmL)
    a = (lambda T: (OmM/OmL)**(mp.mpf(1)/3)*mp.sinh(b*T)**(mp.mpf(2)/3)) if Ol < 1 else (lambda T: mp.e**T)
    t0 = mp.asinh(mp.sqrt(OmL/OmM)*(1+mp.mpf(z))**(-mp.mpf(3)/2))/b if Ol < 1 else mp.mpf(0)
    t1, t2 = t0 - tau/2, t0 + tau/2; de = mp.quad(lambda T: 1/a(T), [t1, t0, t2])
    return (1/mp.mpf(tau)**2 - 1/(a(t1)*a(t2)*de**2))/(4*mp.pi**2)
unit = 48*mp.pi**2
v_ds = excess(mp.mpf("1e-6"), 1)*unit; v_0 = excess(mp.mpf("1e-6"))*unit; v_1 = excess(mp.mpf("1e-6"), OL, 1.0)*unit
print(f"  S3 48 pi^2 x variance in units of H0^2: exact de Sitter {float(v_ds):.8f}; matter + Lambda today {float(v_0):.6f}; at z = 1 {float(v_1):.4f}")
chk("S3 de Sitter returns 1, i.e. T^2/12", abs(v_ds-1) < 1e-8)
chk("S3 formula Omega_L - 2 Omega_m (1+z)^3", abs(v_0-(OL-2*Om)) < 1e-6 and abs(v_1-(OL-16*Om)) < 1e-5)
zc = (OL/(2*Om))**(1/3)-1
print(f"     so taken literally kappa today = {0.5*math.sqrt((OL-2*Om)/OL):.3f} canonical, {0.5*math.sqrt(OL-2*Om):.3f} alt, and beyond z = {zc:.3f} the variance is negative, so P4 has no meaning there")
X = sp.symbols("X"); ad, H2, L_ = sp.symbols("ad H2 L")
sol = sp.solve(sp.Eq((2+X)*sp.Rational(1, 2), (-1+X)), X)[0]
print(f"     a curvature term X(a''/a + H^2) that removes the matter part needs X = {sol}; the variance is then {sp.simplify((2+sol)+(-1+sol))} H_L^2/(48 pi^2) and kappa = {sp.sqrt((2+sol)+(-1+sol))/2}")
chk("S3 curvature-term reading gives 3/2", sol == 4)
print(f"  S4 noise along the accelerated path: kappa = {K[('mean','S','1','body')]:.4f}")
U = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; AU = 1.495978707e11; CY = 3.15576e9
EL = {"Earth": (1.0, .0167, 365.256, 2.0), "Mars": (1.524, .0934, 686.98, .34), "Saturn": (9.58, .0539, 10759.2, 1.45)}  # a, e, days, 2 sigma INPOP10a (as SHO12)
RAT = []
for ft, a0 in U.items():
    pin = 4*a0/(3*math.pi)
    row = []
    for n, (a, e, P, lim) in EL.items():
        sh_ = pin*math.sqrt(1-e*e)/(2*math.pi/(P*86400)*a*AU)*CY*206264806.25; RAT.append(sh_/lim); row.append(f"{n} {sh_:.0f} (limit {lim}, {sh_/lim:.0f}x)")
    print(f"  S5 {ft}: left-over pull {pin:.2e} m/s^2; backward perihelion shift, mas/century: " + ", ".join(row))
chk("S5 bare law excluded by the planets, more than 100 times", min(RAT) > 100)
print("  S6 left-over pull / a0 = <A><1/A>/3, never below 1/3:")
for nm, P in (("Gaussian", lambda A: R2*A*A*math.exp(-A*A/2)), ("exponential in A", lambda A: A*A*math.exp(-A)/2), ("adopted law's noise", lambda A: 12*A/(1+A)**5),
              ("narrow shell", lambda A: math.exp(-(A-1)**2/2e-4)/math.sqrt(2*math.pi*1e-4))):
    pts = (0, .9, 1, 1.1) if nm == "narrow shell" else (0, 1, 10, np.inf)
    I = lambda h: sum(quad(lambda A: P(A)*h(A), a, b)[0] for a, b in zip(pts[:-1], pts[1:]))
    v = I(lambda A: A)*I(lambda A: 1/A if A > 0 else 0)/3; print(f"     {nm:20s} {v:.4f}")
    chk(f"S6 {nm}", v >= 1/3 - 1e-9)

print("  S7 (added after the audit) how long the left-over noise stays the same along a resting worldline, excess two-point function at time x/H over its value at 0:")
def cor(x): x = mp.mpf(x); return 12*(1/x**2 - 1/(4*mp.sinh(x/2)**2)) if x else mp.mpf(1)
xh = mp.findroot(lambda x: cor(x) - mp.mpf(1)/2, 4); HL = 67.4/3.0856775814913673e19*math.sqrt(OL); GYR = 3.15576e16
print(f"     falls to one half after {float(xh):.3f}/H = {float(xh)/HL/GYR:.0f} Gyr; still {float(cor(13.8*GYR*HL)):.3f} after 13.8 Gyr. A body sees one fixed noise vector, never the mean of P1.")
chk("S7 the noise does not average out in the age of the universe", cor(13.8*GYR*HL) > 0.9)

print("\n5. IDENTITY CHECKS (KAPPA_CAMPAIGN_RULES section 6)")
src = open(os.path.abspath(__file__)).read().split("4. STRESS TESTS")[0]
bad = [w for w in ("9.36" "03e-11", "1.13" "12e-10", "5.78" "88", "0.17" "27", "0.41" "7", "0.53" "3", "0.55" "1", "0.46" "5") if w in src]
chk("I1 none of the forbidden numbers appears in the derivation part of this script", not bad, str(bad))
lG, mr, nc = sp.symbols("l m n", positive=True)
A0 = lambda c_, G_, r_: (chain()*c_*sp.sqrt(G_*r_))
chk("I3 G -> l G, rho -> m rho, c -> n c gives a0 -> n sqrt(l m) a0", sp.simplify(A0(nc*c, lG*G, mr*rho)/A0(c, G, rho) - nc*sp.sqrt(lG*mr)) == 0)
print("  Stated, not tested, I4 to I7:"); print("  I4 rename test: the chain never reads the law's kappa; set to 0.4 the output is still", chain().subs(lam, 1))
print("  I5 P5 is load-bearing (4 pi G moves the output to 0.3536). I6 footings printed apart. I7 hbar cancels between P2 and P3.")
k2 = sp.powsimp(sp.simplify(chain()**2)); chk("I8 power of pi in kappa^2 is zero, class any", not k2.has(sp.pi), str(k2))
print("  S3 (dimension): in D dimensions a canonical field has mass dimension (D - 2)/2 and is an acceleration only for D = 4. By the campaign rules the route is VOID as a derivation.")

print(f"\n{len(FAIL)} checks failed" + (": " + "; ".join(FAIL) if FAIL else "")); print(f"exit {1 if FAIL else 0}")
sys.exit(1 if FAIL else 0)
