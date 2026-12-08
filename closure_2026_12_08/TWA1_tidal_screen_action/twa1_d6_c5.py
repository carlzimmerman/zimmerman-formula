"""TWA1 d6: C5 (khronon-QUMOND), the rows that are its own.

1. Eliminating chi (decoupling limit, frozen coefficients, one Fourier mode): the chi sector is
   (1/2)[(a - k chi)^2 + w k^2 chi^2] with a the khronon-acceleration amplitude and w(k) = S w0 + alpha_chi k^2
   (w0 from W_Q's second derivative, alpha_chi from the S'' term of the key K_chi). After chi is eliminated the
   coefficient of a^2 is alpha_eff(k) = 2 w/(1 + w) in units of the S = 1, k -> 0 normalisation (sympy).
   G8b: GHOST iff a band -1 < w < 0 exists. G8c: the frozen sentence, w negative arbitrarily close to 0 in every shell.
2. Numbers at TWR1's in-band points (eps = 0.1): w0, alpha_chi, the band's k and its wavelength against the shell's width.
   Information: whether a frozen-coefficient (WKB) reading can resolve the band (it needs k x width >> 1).
3. G9: |A - D chi|^2 on chi = ln N with A_m = D_m ln N (the slices' acceleration; the frozen text's "-ln N" is the
   same statement with the opposite sign convention for A) vanishes identically (sympy), so where S = 0 the C5 action
   is GR + form B's mu_K sector.
Writes twa1_d6_c5.out / .json. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json, math
import numpy as np
import sympy as sp
from scipy.integrate import quad
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twa1_geom as TG

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = {}

# 1. eliminate chi
a, k, chi, w = sp.symbols('a k chi w', real=True)
L = sp.Rational(1, 2) * ((a - k * chi)**2 + w * k**2 * chi**2)
chis = sp.solve(sp.diff(L, chi), chi)[0]
Leff = sp.simplify(L.subs(chi, chis))
coef = sp.simplify(Leff / (a**2 / 2))
norm = sp.limit(coef, w, sp.oo)
alpha_eff = sp.simplify(2 * coef / norm)
P("1. chi* =", chis, "; L_eff =", Leff, "; alpha_eff(w) =", alpha_eff, "(normalised so w -> oo gives 2)")
neg = sp.solve_univariate_inequality(alpha_eff < 0, w, relational=False)
P("   alpha_eff < 0 exactly for w in", neg)
res['alpha_eff'] = str(alpha_eff); res['ghost_band_w'] = str(neg)
P("   S = 0 (w = alpha_chi k^2 -> 0 outside the shell): alpha_eff = 0, chi absorbs a: GR's khronon-free metric sector")

# 2. numbers
G, MS = 6.6743e-11, 1.98892e30
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
TIN = {'canonical': 3.65e-26, 'alt': 2.982e-26}
eps = 0.1
nu = lambda y: 0.5 + math.sqrt(0.25 + 1 / y)
u = TG.u; s2 = sp.diff(TG.s_open(u), u, 2)
s2max = max(abs(float(s2.subs(u, q))) for q in np.linspace(0.01, 0.99, 197))
nums = {}
for f in A0:
    a0 = A0[f]; Ts = TIN[f]
    rs = (2 * G * MS / Ts) ** (1 / 3); yN = G * MS / (a0 * rs**2)
    # W_Q(g)/a0^2 = int_0^y 2 y' (nu(y') - 1) dy' (dW/dg = 2 g (nu - 1): the phantom field F)
    WQ = quad(lambda yy: 2 * yy * (nu(yy) - 1), 0, yN, limit=200)[0]
    # w0: radial second derivative of W_Q / 2 (in units of the |A - D chi|^2 coefficient) = d(y nu)/dy - 1
    h = 1e-6 * yN
    w0 = ((yN + h) * nu(yN + h) - (yN - h) * nu(yN - h)) / (2 * h) - 1
    # S'' term: (4/9) W_Q s'' / (eps T*)^2 per unit of the |A - D chi|^2 coefficient, in m^2 (same form as d7's C3)
    alpha_chi_m2 = (4 / 9) * WQ * s2max * a0**2 / (eps**2 * Ts**2)
    width = rs * (1 - (1 / (1 + eps)) ** (1 / 3))
    # band: -1 < S w0 - |alpha| k^2 < 0 at S in (0, 1); take S = 1/2 (the inflection)
    S = 0.5
    k_lo = math.sqrt(S * w0 / alpha_chi_m2); k_hi = math.sqrt((1 + S * w0) / alpha_chi_m2)
    nums[f] = dict(r_s_m=rs, y_at_rs=yN, WQ_over_a0sq=WQ, w0=w0, sqrt_alpha_chi_m=math.sqrt(alpha_chi_m2),
                   band_k_per_m=[k_lo, k_hi], band_wavelength_m=[2 * math.pi / k_hi, 2 * math.pi / k_lo],
                   shell_width_m=width, k_width=[k_lo * width, k_hi * width])
    P(f"2. [{f}] r_s {rs:.3e} m, y {yN:.3f}, W_Q/a0^2 {WQ:.3f}, w0 {w0:.3f} (> 0), sqrt|alpha_chi| (max |s''|) {math.sqrt(alpha_chi_m2):.2e} m")
    P(f"   ghost band (S = 1/2, alpha_chi < 0 side): k in [{k_lo:.2e}, {k_hi:.2e}] /m, k x shell width in "
      f"[{k_lo*width:.1e}, {k_hi*width:.1e}] (<< 1: the band's wavelength is {2*math.pi/k_hi/width:.0f}-{2*math.pi/k_lo/width:.0f} shell widths)")
res['numbers'] = nums
P("   as |alpha_chi| -> 0 at s'''s zero (u = 1/2) the band moves to k -> oo, but the sub-shell where |alpha_chi| < 1/k^2 has")
P("   width ~ 1/(k^2 |d alpha_chi/dr|), so k x (sub-shell width) -> 0: no k of the band is WKB-resolvable (information)")
res['G8b'] = 'GHOST'
res['G8c'] = 'UNBOUNDED'
res['G8c_note'] = 'literal (w < 0 arbitrarily close to 0 inside every shell); the frozen parenthetical (WKB valid) does not hold: k x width << 1 at every band k'
P("   G8b (frozen words, literal):", res['G8b'], "; G8c:", res['G8c'], "-", res['G8c_note'])
res['G8a'] = 'NO EXTRA DOF'   # chi carries only D (no d_t in the khronon frame); key K_chi = (D D chi)^TF, d4
res['G8d'] = 'ELLIPTIC'       # d7: DN determinant -k^4

# 3. G9 slaving
x, y, z = sp.symbols('x y z', real=True)
Nf = sp.Function('N', positive=True)(x, y, z)
A = [sp.diff(sp.log(Nf), v) for v in (x, y, z)]
chi_s = sp.log(Nf)
resid = sp.simplify(sum((A[i] - sp.diff(chi_s, v))**2 for i, v in enumerate((x, y, z))))
P("3. |A - D chi|^2 on chi = ln N:", resid)
res['G9_slaving_zero'] = bool(resid == 0)
res['G9'] = 'PASSES (CARRIED)' if resid == 0 else 'NEW TERM'
P("   S = 0 at every planet (d5) and the block vanishes on the slaved chi: G9", res['G9'])
json.dump(res, open(os.path.join(HERE, 'twa1_d6_c5.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, 'twa1_d6_c5.out'), 'w').write("\n".join(out) + "\n")
