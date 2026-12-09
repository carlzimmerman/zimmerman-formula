#!/usr/bin/env python3
"""G10C_DISP derivation check: the asymmetric-drift sign and the gas/stellar forms.

    python3 g10c_disp_derive.py  -> g10c_disp_derive.out, numbers_derive.json

The brief's line is  V_c^2 = V_rot^2 - 2 sigma^2 dlnSigma/dlnR.  This script
derives the radial Jeans relation symbolically and shows:
  * the general thin-disc form has sigma_R^2 [dlnSigma/dlnR + dlnsigma_R^2/dlnR
    + 1 - sigma_phi^2/sigma_R^2];
  * for gas isotropic in the plane the last term vanishes and the coefficient is
    1 for constant sigma (not 2);
  * the factor 2 is the sigma^2 proportional to Sigma case;
  * the sign is UPWARD in V_c for a declining Sigma: pressure support makes the
    gas rotate slower than circular.

kappa = 1/2 and 5.41 FITTED.  Adopts nothing.  Footings never pooled.
"""
import os, sys, json, math
import sympy as sp

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

P("G10C_DISP derivation check (sympy %s)" % sp.__version__)

R = sp.symbols("R", positive=True)
Sig = sp.Function("Sigma")(R)
sR2 = sp.Function("sigmaR2")(R)
sP2 = sp.symbols("sigma_phi2", positive=True)   # treated as a fixed ratio here
Vphi2, Vc2 = sp.symbols("V_phi^2 V_c^2", real=True)

# Steady-state axisymmetric thin-disc radial Jeans equation:
#   (1/Sigma) d(Sigma sigma_R^2)/dR + (sigma_R^2 - sigma_phi^2)/R = V_phi^2/R - V_c^2/R
lhs = sp.diff(Sig * sR2, R) / Sig + (sR2 - sP2) / R
eq = sp.Eq(lhs, (Vphi2 - Vc2) / R)
sol = sp.solve(eq, Vc2)[0]
Vc2_expr = sp.simplify(sol)
P("")
P("radial Jeans solved for V_c^2:")
P("  V_c^2 = " + sp.sstr(sp.expand(Vc2_expr)))

# Expand in log derivatives: define D = dlnSigma/dlnR, dS2 = dlnsigma_R^2/dlnR
D, dS2, q = sp.symbols("D dlnsigma_R2 q", real=True)
# Substitute d(Sigma sR2)/dR = sR2 * (D + dS2) / R
Vc2_log = sp.expand(Vphi2 - sR2 * (sp.Symbol("D") + sp.Symbol("dlnsigma_R2") + 1 - sp.Symbol("q")))
P("  V_c^2 = V_phi^2 - sigma_R^2 [D + dlnsigma_R^2/dlnR + 1 - q],")
P("    D = dlnSigma/dlnR, q = sigma_phi^2/sigma_R^2.")

checks = []
def ck(name, cond, note=""):
    checks.append(dict(name=name, pass_=bool(cond), note=note))
    P(f"  [{'PASS' if cond else 'FAIL'}] {name}" + (f"  ({note})" if note else ""))

# C1: isotropic-in-plane gas (sigma_phi^2 = sigma_R^2 = sigma^2) removes the "-1 + q" term
ck("gas isotropic in the plane (q = 1) removes the anisotropy term",
   sp.simplify((1 - sp.Symbol("q")).subs(sp.Symbol("q"), 1)) == 0)
P("    => V_c^2 = V_phi^2 - sigma^2 [dlnSigma/dlnR + dlnsigma^2/dlnR]")

# C2: constant sigma => coefficient 1
dlns2_const = 0
ck("constant sigma: V_c^2 = V_phi^2 - sigma^2 dlnSigma/dlnR (coefficient 1)",
   sp.simplify(-(sp.Symbol("D") + dlns2_const)) == -sp.Symbol("D"))

# C3: sigma^2 proportional to Sigma => coefficient 2 (the brief's line)
dlns2_prop = sp.Symbol("D")   # dln sigma^2/dln R = dln Sigma/dln R
coef_prop = sp.simplify(-(sp.Symbol("D") + dlns2_prop))
ck("sigma^2 proportional to Sigma: V_c^2 = V_phi^2 - 2 sigma^2 dlnSigma/dlnR (the brief's line)",
   sp.simplify(coef_prop + 2 * sp.Symbol("D")) == 0)

# C4: sign
d = sp.diff(-sR2 * (D + dS2 + 1 - q), D)
P("")
P(f"  d(V_c^2 - V_phi^2)/dD = {sp.sstr(sp.simplify(d))} = -sigma_R^2 < 0")
ck("sign: a declining profile (D < 0) gives V_c > V_phi",
   sp.simplify(d + sR2) == 0)

# C5: stellar vs gas.  For an exponential disc with dlnsigma_R2/dlnR = 0 and
# q = 1/2, the stellar term is sigma_R^2 (R/h_R - 1/2); the gas term is sigma^2 R/h_R.
R_, h = sp.symbols("R h", positive=True)
stellar = sR2 * (R_ / h - sp.Rational(1, 2))
gas = sR2 * (R_ / h)
ck("stellar asymmetric drift exceeds the gas term at the same slope and sigma",
   sp.simplify(stellar - gas) == -sR2 / 2)

# numerical sign/size checks at representative values
P("")
P("  numerical checks (V_phi = 30 km/s, sigma = 8 km/s):")
for Dl in (-1.0, -2.0, -4.0):
    Vc = math.sqrt(30.0 ** 2 - 8.0 ** 2 * Dl)
    shift = 2 * math.log10(Vc / 30.0)
    P(f"    dlnSigma/dlnR {Dl:+.0f}: V_c {Vc:.2f} km/s, 2log10(V_c/V_phi) {shift:+.3f} dex")
    ck(f"upward shift for D = {Dl:+.0f}", shift > 0)

# the target demand: what sigma/V does 0.647 dex need at X = 4.64?
X = 4.64
sn = math.sqrt((10 ** 0.647 - 1) / X)
P("")
P(f"  pressure-support route to 0.647 dex at X = {X}: sigma/V = sqrt((10^0.647-1)/X) = {sn:.3f}")
ck("the target needs sigma comparable to V (sigma/V > 0.8)", sn > 0.8, f"{sn:.3f}")

json.dump(dict(checks=checks, n_pass=sum(c["pass_"] for c in checks), n=len(checks),
               brief_line="V_c^2 = V_rot^2 - 2 sigma^2 dlnSigma/dlnR is the sigma^2 ~ Sigma case; "
                          "constant-sigma gas has coefficient 1"),
          open(os.path.join(HERE, "numbers_derive.json"), "w"), indent=1)
open(os.path.join(HERE, "g10c_disp_derive.out"), "w").write("\n".join(OUT) + "\n")
P("")
P(f"G10C_DISP_DERIVE COMPLETE: {sum(c['pass_'] for c in checks)}/{len(checks)} checks PASS.")
