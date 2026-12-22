"""Audit of HBI1, theory part. Own derivations; imports nothing from the lane. kappa = 1/2 stays FITTED; footings never pooled.
Units c = H = 1 until section 7: y = g/(c H), t = frequency/H.      Run: python3 audit_theory.py > audit_theory.out
"""
import math, sys
import mpmath as mp
import sympy as sp
mp.mp.dps = 30
pi = mp.pi; BAD = []
def ck(name, ok, d=""):
    print(f"  {'ok  ' if ok else 'BAD '}  {name}" + (f"  [{d}]" if d else "")); BAD.extend([] if ok else [name])
n_ = lambda x, k=6: mp.nstr(x, k)
FR = mp.sqrt(8*pi/3); F = mp.mpf
print(__doc__.split("\n")[0])

# ------------------------------------------------------------------ 1
print("\n1. SPECTRA. What a resting ground-state clock absorbs")
e, ep, k, D_ = sp.symbols("eta etap k Delta", real=True)
h = (1 + sp.I*k*e)*sp.exp(-sp.I*k*e)
ck("the wave h = (1 + i k eta) exp(-i k eta) solves h'' - (2/eta) h' + k^2 h = 0 (de Sitter, a = -1/(H eta))", sp.simplify(sp.diff(h, e, 2) - 2/e*sp.diff(h, e) + k**2*h) == 0)
tide = sp.simplify(-(sp.diff(h, e, 2) - k**2*h)/4)
ck("its tidal (Weyl) field -(h'' - k^2 h)/4 is (i/2) k^3 eta exp(-i k eta)", sp.simplify(tide - sp.I/2*k**3*e*sp.exp(-sp.I*k*e)) == 0)
print("  Mode sums at one point. A field strength that scales as eta^D times a plane wave gives (eta eta')^D/(eta - eta')^(2D), and with eta = -exp(-T):")
T, Tp = sp.symbols("T Tp", real=True)
ck("eta eta'/(eta - eta')^2 = 1/(4 sinh^2((T - T')/2))", sp.simplify((sp.exp(-T)*sp.exp(-Tp)/(sp.exp(-Tp) - sp.exp(-T))**2 - 1/(4*sp.sinh((T - Tp)/2)**2)).rewrite(sp.exp)) == 0)
print("  conformal scalar: modes eta/sqrt(k), sum k^2 dk/k -> D = 1.   Weyl spinor: eta^(3/2), sum k^2 dk -> D = 3/2.")
print("  light, field strength: eta^2 sqrt(k), sum k^2 k dk -> D = 2.  gravity, TIDAL field: eta^2 x eta k^(3/2), sum k^2 k^3 dk -> D = 3 (not the wave h itself: its sum diverges at small k).")
def absorb(D, w, eps=F(1), flat=False):              # int dtau exp(-i w tau) G(tau - i 0), taken along Im tau = -eps
    g = (lambda z: (1j*z)**(-2*D)) if flat else (lambda z: (2j*mp.sinh(z/2))**(-2*D))
    L = 400 if flat else 70
    return mp.quad(lambda x: mp.exp(-1j*w*(x - 1j*eps))*g(x - 1j*eps), [-L, -40, -20, -8, -3, 0, 3, 8, 20, 40, L]).real if not flat else None
for D, nm in ((F(1), "scalar"), (F(3)/2, "spinor"), (F(2), "light"), (F(3), "waves")):
    r = [absorb(D, w)/(mp.exp(-pi*w)*abs(mp.gamma(D + 1j*w))**2) for w in map(F, ("0.2", "0.7", "1.5", "2.5"))]
    b = absorb(D, F("-0.7"))/absorb(D, F("0.7"))
    ck(f"{nm}: transform on the physical contour is const x exp(-pi t)|Gamma({n_(D,2)} + i t)|^2, and emission/absorption = exp(2 pi t)", max(abs(x/r[0] - 1) for x in r) < 1e-12 and abs(b/mp.exp(2*pi*F("0.7")) - 1) < 1e-12)
print("  Flat space: 1/(tau - i 0)^(2D) has its only singularity above the real axis; for positive absorbed frequency the contour closes below: exactly 0. For D = 1, 2, 3 (residue): 0; for D = 3/2 the same (cut above the axis).")
fl = max(abs(mp.quad(lambda x: mp.exp(-1j*w*(x - 40j))/(x - 40j)**(2*m), mp.linspace(-4000, 4000, 161))) for m in (1, 2, 3) for w in (F("0.5"),))
ck("flat, numerically: pushing the contour to Im tau = -40 leaves nothing", fl < 1e-8, n_(fl, 2))
S = {"scalar": lambda t: t/mp.expm1(2*pi*t) if t else 1/(2*pi), "spinor": lambda t: (t*t + F(1)/4)/(mp.exp(2*pi*t) + 1),
     "light": lambda t: t*(t*t + 1)/mp.expm1(2*pi*t) if t else 1/(2*pi), "waves": lambda t: t*(t*t + 1)*(t*t + 4)/mp.expm1(2*pi*t) if t else 2/pi}
DIM = {"scalar": F(1), "spinor": F(3)/2, "light": F(2), "waves": F(3)}
gen = lambda D: (lambda t: mp.exp(-pi*t)*abs(mp.gamma(D + 1j*t))**2/mp.gamma(D)**2)
ck("the four closed forms are these spectra", all(abs(S[n](F(t))/S[n](F(0))/gen(DIM[n])(F(t)) - 1) < 1e-20 for n in S for t in ("0.3", "1.1", "2.7")))
print("  Unitarity bounds: spin 0: D >= 1; (j,0): D >= j + 1 (spinor 3/2, light 2, tide 3); (j1,j2) both non-zero: D >= j1 + j2 + 2. The lowest over all spins is 1, reached by the free scalar.")
print("  So 'D >= 1' is right as a bound for every spin. A primary's correlation at two points of a resting path depends on D only, so the formula holds for every spin too.")
print("  The half that is dropped. Full noise (absorbed + emitted)/2, less the flat vacuum's own noise, minus the absorbed spectrum S:")
flat = {"scalar": lambda t: t, "spinor": lambda t: t*t, "light": lambda t: t**3, "waves": lambda t: t**5}
left = {"scalar": lambda t: F(0), "spinor": None, "light": lambda t: t/2, "waves": lambda t: (5*t**3 + 4*t)/2}
for n in S:
    full = lambda t: S[n](t)*(1 + mp.exp(2*pi*t))/2 - flat[n](t)/2
    if n == "spinor": ck("spinor: full noise less flat is 1/8 at every frequency (no thermal part at all): total infinite", max(abs(full(F(t)) - F(1)/8) for t in ("0.1", "1", "3")) < 1e-20)
    else: ck(f"{n}: left over = {dict(scalar='0: the absorbed half IS the flat-subtracted noise', light='t/2: total infinite', waves='(5 t^3 + 4 t)/2: total infinite')[n]}", max(abs(full(F(t)) - S[n](F(t)) - left[n](F(t))) for t in ("0.1", "1", "3")) < 1e-20)
print("  So 'absorbed only' is a real choice. For the scalar it is the same thing as subtracting the flat vacuum (area 1/24 = T^2/12 in NXI1's units, 1/(48 pi^2) x 2 pi^2). For the other fields the subtraction leaves an infinite total and no law.")
print("  Other scalars and couplings: minimally coupled massless scalar S = (t^2 + 1)/(t (e^(2 pi t) - 1)), infinite at t = 0: no law. A clock coupled to the time derivative of the field: t^2 S, zero at t = 0: no flat curves.")

# ------------------------------------------------------------------ 2
print("\n2. THE LAW. mu(y) = [int S y^2/(t^2 + y^2)]/[int S] by Binet's integral J(y) = int t dt/((t^2 + y^2)(e^(2 pi t) - 1)) = (ln y - 1/(2 y) - psi(y))/2")
J = lambda y: (mp.log(y) - 1/(2*y) - mp.digamma(y))/2
MU = {"scalar": lambda y: 24*y*y*J(y), "light": lambda y: y*y*(F(1)/24 + (1 - y*y)*J(y))*240/11, "waves": lambda y: y*y*(F(1)/240 + (5 - y*y)/24 + (1 - y*y)*(4 - y*y)*J(y))*1008/191}
CUT = [0, .1, .25, .5, 1, 2, 4, 8, 16, 30]
tot = {n: mp.quad(S[n], CUT) for n in S}
def qmu(n, y): return mp.quad(lambda t: S[n](t)*y*y/(t*t + y*y), sorted(set(map(F, CUT + [min(float(y), 29.)]))))/tot[n]
w = max(abs(MU[n](F(y)) - qmu(n, F(y))) for n in MU for y in ("0.03", "0.1666", "0.7", "3", "12")); ck("closed forms agree with direct integration (scalar, light, waves)", w < 1e-15, n_(w, 2))
w = max(abs(MU["scalar"](F(y)) - (12*F(y)**2*(mp.log(F(y)) - mp.digamma(F(y))) - 6*F(y))) for y in ("0.02", "0.5", "10")); ck("the lane's digamma form 12 y^2 (ln y - psi) - 6 y", w < 1e-25, n_(w, 2))
ck("areas 1/24, 11/240, 191/1008, spinor ln2/(8 pi)... + 3 zeta(3)/(16 pi^3)", max(abs(tot["scalar"] - F(1)/24), abs(tot["light"] - F(11)/240), abs(tot["waves"] - F(191)/1008), abs(tot["spinor"] - (mp.log(2)/(8*pi) + 3*mp.zeta(3)/(16*pi**3)))) < 1e-18)
A = {n: tot[n]/(pi/2*S[n](F(0))) for n in S}; K = {n: A[n]*FR for n in S}; M2 = {n: mp.quad(lambda t: t*t*S[n](t), CUT)/tot[n] for n in S}
LANE = {"scalar": (0.1666666667, 0.48240084, 0.1, 3.6), "spinor": (0.1774818701, 0.51370442, 0.120515, 3.826), "light": (0.1833333333, 0.53064092, 0.134199, 3.993), "waves": (0.189484127, 0.54844381, 0.151309, 4.214)}
print("   field      a0/(cH) own / lane            kappa own / lane           (mean t^2) own / lane      in (a0/g)^2 own / lane")
for n in S:
    print(f"   {n:7s} {n_(A[n],10):>13s} / {LANE[n][0]:<12}  {n_(K[n],8):>11s} / {LANE[n][1]:<11}  {n_(M2[n],6):>9s} / {LANE[n][2]:<9}  {n_(M2[n]/A[n]**2,4):>6s} / {LANE[n][3]}")
ck("table of kappa, a0/(cH), mean t^2", all(abs(A[n] - LANE[n][0]) < 1e-9 and abs(K[n] - LANE[n][1]) < 1e-7 and abs(M2[n] - LANE[n][2]) < 1e-6 for n in S))
ck("small pull: mu/y x a0/(cH) -> 1", all(abs(qmu(n, F("1e-5"))/F("1e-5")*A[n] - 1) < 4e-4 for n in S)); ck("large pull: (1 - mu) y^2 -> mean t^2", all(abs((1 - qmu(n, F(300)))*F(300)**2/M2[n] - 1) < 1e-4 for n in S))
ds = [F(1) + F(i)/8 for i in range(0, 17)] + [F(x) for x in (4, 5, 7, 10, 20, 40, 100)]; ka = [mp.quad(gen(D), CUT)/(pi/2)*FR for D in ds]
ck("kappa rises steadily with D from 1 to 100", all(a < b for a, b in zip(ka, ka[1:])), f"{n_(ka[0],5)} to {n_(ka[-1],5)}; limit {n_(2/pi**2*FR,5)}")

# ------------------------------------------------------------------ 3
print("\n3. EXACTLY 1/2")
Dh = mp.findroot(lambda D: mp.quad(gen(D), CUT)/(pi/2)*FR - F(1)/2, (F("1.2"), F("1.3"))); print(f"   dimension {n_(Dh,5)} (lane 1.2373); rates {', '.join(n_(2*K[n],4) for n in S)} g/c (lane 0.9648, 1.027, 1.061, 1.097)")
need = 1/(2*FR)
for a, b in (("scalar", "light"), ("scalar", "spinor"), ("scalar", "waves")):
    s = (need - A[a])/(A[b] - A[a]); mix = lambda t: (1 - s)*S[a](t)/S[a](F(0)) + s*S[b](t)/S[b](F(0))
    print(f"   MIXTURE of {a} and {b}: {n_(100*s,4)} % {b} (share of the noise at zero frequency) gives kappa = {n_(mp.quad(mix, CUT)/(pi/2)*FR, 12)}")
print("   So the lane's own allowance 'any mixture' does reach 1/2, with a free mixing weight. Whole-number or rational mixtures of scalar, light and waves cannot: a0/(cH) stays rational and kappa^2 = (8 pi/3) q^2.")
print("   (Equal unit weights of the lane's printed S for the four fields: kappa =", n_(sum(tot.values())/(pi/2*sum(S[n](F(0)) for n in S))*FR, 5), ")")

# ------------------------------------------------------------------ 4
print("\n4. OTHER MEMORIES, and which motion the noise is taken on")
KER = {"exponential": F(1), "sech^2": mp.quad(lambda s: mp.sech(s)**2, [0, 5, 60]), "Gaussian exp(-s^2/2)": mp.sqrt(pi/2), "Gaussian exp(-s^2)": mp.sqrt(pi)/2, "sech": mp.quad(mp.sech, [0, 5, 80]), "flat window": F(1)/2, "two-sided exponential": F(2), "accelerated body's correlation": mp.quad(lambda u: (u/2)**2/mp.sinh(u/2)**2 if u else F(1), [0, 5, 20, 80])}
print("   scalar, long memory: mu -> 6 y K(0)/int K, so kappa = 0.4824 x int_0^inf K/K(0), K(x) the autocorrelation of the weight, x = g t/c: " + ", ".join(f"{a} {n_(v*K['scalar'],5)}" for a, v in KER.items()))
print("   amplitude fading at rate D g/c: " + ", ".join(f"{n} {n_(K[n]/DIM[n],4)}" for n in S) + "  (lane 0.4824, 0.3425, 0.2653, 0.1828)")
print("   With that variant the FIELD moves kappa from 0.48 to 0.18: 'the choice of field hardly matters' is a property of using one memory for all fields.")
y0 = F("1e-5"); r2 = {n: mp.quad(lambda t: S[n](t)*(2*y0)**2/(t*t + (2*y0)**2), sorted(set(map(F, CUT + ["2e-5", "2e-4", "2e-3"]))))/tot[n]/y0 for n in S}
ck("control 'memory rate 2 g/c halves every kappa', really computed, all four fields", all(abs(1/r2[n]/(A[n]/2) - 1) < 1e-3 for n in S), ", ".join(f"{n} {n_(FR/r2[n],4)}" for n in S))
print("   (hbi1.py does not compute it: its line takes size(scalar)/2 and compares with size(scalar)/2, true whatever the law is.)")
print("   'Share of the noise POWER' is a choice too: the share of its rms size, sqrt(mu), gives g_N ~ g^(3/2) at weak pull and v^2 ~ r^(-1/3), no flat curves.")
M1 = {n: qmu(n, F(1)) for n in S}
print("   Own path. A uniformly accelerated body in de Sitter space sees heat at sqrt(H^2 + g^2/c^2)/2 pi, spectrum S(t/sqrt(1 + y^2)). With B2's memory kept, mu becomes mu(y/sqrt(1 + y^2)):")
for n in S: print(f"     {n:7s} mu at strong pull {n_(M1[n],5)} instead of 1; kappa once G is measured at strong pull {n_(K[n]*M1[n],4)} instead of {n_(K[n],4)}")
ck("scalar: 12 gamma - 6", abs(M1["scalar"] - (12*mp.euler - 6)) < 1e-15, n_(12*mp.euler - 6, 6))
print("   So B2 (memory of an accelerated body) with B3 (noise of a resting clock) is a mix of two motions. It moves kappa by 7 to 10 per cent. The lane does not say so.")

# ------------------------------------------------------------------ 4b
print("\n4b. THE MEMORY CANNOT REACH BACK FURTHER THAN THE UNIVERSE'S AGE. Share kept when the weight exp(-g t/c) is cut at 13.8 Gyr and normalised again")
HL = 67.4e3/3.0856775814913673e22*math.sqrt(.6847); Tc = F(13.8*3.15576e16*HL); cor = {n: (lambda n: lambda x: mp.quad(lambda t: S[n](t)*mp.cos(t*x), CUT)/tot[n])(n) for n in S}
def cut(n, y):                                     # double average of the correlation over the cut weight, by Gauss points
    X, Wg = np.polynomial.legendre.leggauss(16); u = (X + 1)*float(Tc)/2; w = Wg*np.exp(-float(y)*u); w /= w.sum(); xs = np.linspace(0, float(Tc), 41); c = interp1d(xs, [float(cor[n](F(float(x)))) for x in xs], kind="cubic")
    return float((w[:, None]*w[None]*c(np.abs(u[:, None] - u[None]))).sum())
import numpy as np
from scipy.interpolate import interp1d
print(f"   13.8 Gyr = {n_(Tc,3)}/H (H of the dark energy alone, as in the premises). Correlation of the noise over that time: " + ", ".join(f"{n} {n_(cor[n](Tc),4)}" for n in S))
for n in S: print(f"   {n:7s} least share, at vanishing pull {cut(n, 1e-6):.4f}; at g = a0/10 {cut(n, float(A[n])/10):.4f}; at g = a0 {cut(n, float(A[n])):.4f}   (uncut law: {n_(qmu(n, A[n]/10),3)}, {n_(qmu(n, A[n]),3)})")
ck("cut at 13.8 Gyr the share never falls below 0.99: Newton's law at every pull, no flat curves", min(cut(n, 1e-6) for n in S) > .99)
print("   So the law needs a past of pure de Sitter space hundreds of Gyr long. And, as the NXI1 audit found there, the noise is frozen over a real body's life: the 'share' is a mean over imagined universes, not something one body can sample.")
print("   One draw: the averaged noise of one body is a single random number; its power scatters by sqrt(2) = 141 % round the mean that B1 uses (one Gaussian component).")

# ------------------------------------------------------------------ 5
print("\n5. DISTANCE FROM THE USUAL RELATION nu = 1/(1 - exp(-sqrt(s))), dense grid in g_N/a0 from 1e-4 to 1e4 (dex in the pull)")
tt = np.exp(np.linspace(math.log(1e-8), math.log(9), 6001)); wt = np.gradient(np.log(tt))*tt; wt[[0, -1]] *= .5
def shape(n):
    s = np.array([float(S[n](F(x))) for x in tt]); To = (s*wt).sum(); y = np.exp(np.linspace(-14, 14, 1401)); mu = np.array([(s*wt/(1 + (tt/v)**2)).sum() for v in y])/To; x = y/float(A[n])
    return interp1d(np.log(x*mu), np.log(x), kind="cubic")
sg = np.logspace(-4, 4, 1601)
for n in S:
    f = shape(n); d = (f(np.log(sg)) - np.log(sg/(-np.expm1(-np.sqrt(sg)))))/math.log(10); i, j = d.argmax(), d.argmin()
    print(f"   {n:7s} largest {d[i]:+.4f} at {sg[i]:.3g}, lowest {d[j]:+.4f} at {sg[j]:.3g}; at 0.01, 0.1, 1, 10: " + ", ".join(f"{float((f(math.log(q)) - math.log(q/(-math.expm1(-math.sqrt(q)))))/math.log(10)):+.3f}" for q in (.01, .1, 1, 10)))
print("   ('at most 0.011 dex' at the lane's four points; 0.012 anywhere)")
r = [float(F(x)*qmu("scalar", F(x)*A["scalar"])) for x in (".1", ".3", "1", "3", "10")]; u = []
from scipy.optimize import brentq
for x in (.1, .3, 1, 3, 10): u.append(brentq(lambda q: q/(-math.expm1(-math.sqrt(q))) - x, 1e-6, 20))
print("   Newton's pull at g/a0 = 0.1, 0.3, 1, 3, 10, scalar law against the usual relation: " + ", ".join(f"{100*(a/b - 1):+.1f} %" for a, b in zip(r, u)) + "  (criteria: within 3.5 %)")

# ------------------------------------------------------------------ 6
print("\n6. HAND TRIALS LISTED IN THE CRITERIA, in the window 0.452 to 0.628")
tr = [.482, .514, .531, .548] + [.605, .428, .758, .241, .965, 1.587, .342, .265, .183] + [.482] + [1.36, 1.11, .86, .55, .43, .25, .50, 13.6, 6.8, 8.7, 4.3, 2.76, 2.02, 1.73, 1.38, 1.01, .87, .92, .46, 2.89, .46, 7.6, 3.8, 2.89, 1.45, 6.8]
print(f"   {len(tr)} values listed, {sum(.452 <= v <= .628 for v in tr)} in the window; without the four registered fields {len(tr) - 4} and {sum(.452 <= v <= .628 for v in tr[4:])} ('about 40', 'about one in five')")

# ------------------------------------------------------------------ 7
print("\n7. SI NUMBERS, planets (D4)")
c, G, MS, AU, GY = 299792458.0, 6.67430e-11, 1.98892e30, 1.495978707e11, 3.15576e16
H0 = 67.4e3/3.0856775814913673e22; H = H0*math.sqrt(.6847); a0 = float(A["scalar"])*c*H
print(f"   canonical c H = {c*H:.4e} m/s^2, scalar a0 = {a0:.4e} (lane 9.0309e-11); c/a0 = {c/a0/GY:.0f} Gyr (105); Sun: g = {230e3**2/(8.2e3*3.0856776e16):.2e}, memory {c/(230e3**2/(8.2e3*3.0856776e16))/GY:.0f} Gyr (45), {c/(2*math.pi*230e3):.0f} turns (207), least Doppler factor {1 - 2*230e3/c:.4f} (0.9985)")
from scipy.integrate import solve_ivp
def shift(aAU, ec, B, boost):                        # direct orbit integration with the extra pull B r^2, scaled up by boost, twist of the perihelion per orbit
    mu = 1.0; a = 1.0; b = B*boost; r0 = a*(1 - ec); v0 = math.sqrt(mu/a*(1 + ec)/(1 - ec))
    f = lambda t, s: [s[2], s[3], -s[0]*(mu/(s[0]**2 + s[1]**2)**1.5 + b*math.hypot(s[0], s[1])), -s[1]*(mu/(s[0]**2 + s[1]**2)**1.5 + b*math.hypot(s[0], s[1]))]
    ev = lambda t, s: s[0]*s[2] + s[1]*s[3]; ev.direction = 1
    N = 20; so = solve_ivp(f, (0, 2*math.pi*(N + .5)), [r0, 0, 0, v0], method="DOP853", rtol=1e-13, atol=1e-15, events=ev); p = so.y_events[0]; an = np.unwrap([math.atan2(q[1], q[0]) for q in p]); an = [x for x, t in zip(an, so.t_events[0]) if t > 1]
    return (an[-1] % (2*math.pi) - (2*math.pi if an[-1] % (2*math.pi) > math.pi else 0))/len(an)/boost
for pl, aa, ec, P, lim, lane in (("Earth", 1.0, .0167, 365.256, 2.0, -2.2e-4), ("Mars", 1.524, .0934, 686.98, .34, -6.2e-4), ("Saturn", 9.58, .0539, 10759.2, 1.45, -6.1e-2)):
    B = .1*(c*H)**2/(G*MS); g = G*MS/(aa*AU)**2; B1 = B*(aa*AU)**2/g            # extra pull over Newton's at r = a
    boost = 1e-6/B1; tw = shift(aa, ec, B1, boost); sh = tw*(36525/P)*206264806.25
    an = -B*(aa*AU)*math.sqrt(1 - ec**2)*(2 + ec**2/2)/(2*math.pi/(P*86400))*3.15576e9*206264806.25
    print(f"   scalar, canonical, {pl:6s}: extra pull {B*(aa*AU)**2:.2e} m/s^2; perihelion by direct integration {sh:.2e}, by perturbation theory {an:.2e} mas/century (lane {lane:.1e}), {abs(sh)/lim:.0e} of the limit {lim}"); ck(f"{pl} agrees with the lane to 3 %", abs(sh/lane - 1) < .03 and abs(an/sh - 1) < .02)
print("   (Saturn: the two ways differ by 1.3 % because the lane's a = 9.58 AU and P = 10759.2 d do not quite obey Kepler's law. Harmless.)")
gs = G*1.898e27/(5.204*AU)**2
print(f"   THE SUN ITSELF: pulled by Jupiter at g = {gs:.2e} m/s^2 = {gs/a0:.0f} a0. The same law gives it an extra pull (mean t^2)(c H)^2/g:")
for n in S: print(f"     {n:7s} {float(M2[n])*(c*H)**2/gs:.2e} m/s^2 canonical, {float(M2[n])*(c*H0)**2/gs:.2e} alt;  that is {float(M2[n])*(c*H)**2/(9.36e-11**2/2):.2f} times the record's tail a0^2/(2 g)")
print(f"     (scalar, canonical) this is {.1*(c*H)**2/gs/(.1*(c*H)**2/(G*MS/(1.524*AU)**2)):.0f} times the extra pull on Mars and {.1*(c*H)**2/gs/(.1*(c*H)**2/(G*MS/(9.58*AU)**2)):.0f} times that on Saturn. D4 as frozen looks only at the planets' own pull. See audit_sun_reflex.py.")
print(f"\n{len(BAD)} disagreements" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(1 if BAD else 0)
