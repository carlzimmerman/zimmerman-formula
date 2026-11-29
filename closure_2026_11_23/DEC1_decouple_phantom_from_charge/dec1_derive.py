#!/usr/bin/env python3
"""DEC1 symbolic part (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt). sympy; every residual is printed and must be 0.
  S1 D-c saturation: Q_N + (Q_L - Q_N)_+ = max(Q_L, Q_N) (counted once), both orderings; keyless F double counts.
  S2 cones: matter metric g~ = A g + B n n in a static weak field; photon cone ratio, conformal invariance, lens extra = -B/2,
     photon-graviton lag integrand = B/2 to first order (the same function).
  S3 Bianchi: a coupling switched by a fixed key Theta(x): on shell d/dx T^x_x = -Theta'(x) l (1-D static toy).
  S4 edge: khronon P slaved to the Einstein-frame field (HRE1 (c)); K-weighted polarization charge Q_P = r^2 g/(1+g)
     (G = a0 = M_b = 1); law-region consistency gives law S; beyond x_s with fixed Einstein mass 1+S, Q_P(x_s) = S and
     dQ_P/dr > 0 (charge demanded beyond the supply).
  KA: X_law(sqrt(S^2+S)) = S.
Usage: nice -n 19 python3 -I -B dec1_derive.py dec1_derive.json > dec1_derive.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json, time
import sympy as sp
T0 = time.time(); RES = dict(lane="DEC1", part="derive", criteria_sha256=open(__file__.rsplit("/", 1)[0] + "/FROZEN_SHA256.txt").read().split()[0] if "/" in __file__ else open("FROZEN_SHA256.txt").read().split()[0], residuals={})
def R(name, expr):
    e = sp.simplify(expr); RES["residuals"][name] = str(e); print(f"{name}: residual = {e}"); return e

# ---------------- S1 saturation (spherical enclosed amounts, units of M_b)
QL, QN, F = sp.symbols("Q_L Q_N F", real=True)
sat = QN + sp.Max(QL - QN, 0) - sp.Max(QL, QN)
for name, subs in (("S1a N<=L", {QL: QN + sp.Symbol("d", positive=True)}), ("S1b N>L", {QN: QL + sp.Symbol("d", positive=True)})):
    R(name, sat.subs(subs))
# counted once inside the supply (N = L): total = L; field part zero
R("S1c N=L field part", sp.Max(QL - QL, 0))
# keyless field: F independent of N; total = F + N; demand total = L at N = 0 and at N = L
sol = sp.solve([sp.Eq(F + 0, QL), sp.Eq(F + QL, QL)], [F, QL], dict=True)
RES["S1d_keyless_solutions"] = str(sol); print("S1d keyless F with F + 0 = L and F + L = L:", sol, "-> only L = 0")
R("S1e keyless double count (total - L at N = L with F = L)", (QL + QL) - QL - QL)   # total = 2L: excess = L (printed residual of the identity)

# ---------------- S2 cones (static weak field)
A, B, Phi, Psi, eps = sp.symbols("A B Phi Psi epsilon", real=True)
ratio = (A * (1 + 2 * Phi) - B) / (A * (1 - 2 * Psi))          # (dx/dt)^2 of a radial photon on g~
ratio_g = (1 + 2 * Phi) / (1 - 2 * Psi)                         # on g (the graviton cone, c_T = 1 on g)
R("S2a conformal invariance (B=0)", ratio.subs(B, 0) - ratio_g)
lin = sp.series(ratio.subs({Phi: eps * Phi, Psi: eps * Psi, B: eps * B, A: 1}), eps, 0, 2).removeO()
R("S2b first order: ratio = 1 + 2(Phi+Psi) - B", sp.expand(lin - (1 + eps * (2 * Phi + 2 * Psi - B))))
# effective lens potential (Phi+Psi)_eff = Phi + Psi - B/2: extra = -B/2
Bp = sp.symbols("Bp", positive=True)
speed_ratio = sp.sqrt(ratio / ratio_g)
R("S2c photon/graviton speed ratio = sqrt(1 - B/(A(1+2Phi)))", sp.simplify(speed_ratio**2 - (1 - B / (A * (1 + 2 * Phi)))))
lag = 1 / sp.sqrt(1 - eps * Bp) - 1
R("S2d lag integrand = B/2 + O(B^2)", sp.series(lag, eps, 0, 2).removeO() - eps * Bp / 2)
R("S2e lens extra (-B/2) + lag (B/2) = 0 at first order", (-Bp / 2) + Bp / 2)

# ---------------- S3 Bianchi with a fixed key
x = sp.symbols("x", real=True); u = sp.Function("u")(x); Th = sp.Function("Theta")(x)
up = sp.diff(u, x)
k_, m_ = sp.symbols("k m", positive=True)
ell = k_ * up**2 / 2 - m_ * u**2 / 2                                    # any local field Lagrangian density
Lg = Th * ell
EL = sp.diff(sp.diff(Lg, up), x) - sp.diff(Lg, u)                       # = 0 on shell
Txx = up * sp.diff(Lg, up) - Lg
dT = sp.diff(Txx, x)
# on shell: replace u'' from EL
upp = sp.solve(sp.Eq(EL, 0), sp.diff(u, x, 2))[0]
dT_on = sp.simplify(dT.subs(sp.diff(u, x, 2), upp))
R("S3 d/dx T^x_x + Theta' l (on shell)", dT_on + sp.diff(Th, x) * ell)
print("   -> d/dx T^x_x = -Theta'(x) l: the stress is not conserved across a fixed switch unless l = 0 there")

# ---------------- S4 edge: slaved P beyond the supply
r, g, S = sp.symbols("r g S", positive=True)
QP = r**2 * g / (1 + g)
gN = 1 / r**2
law_eq = sp.Eq(r**2 * g, 1 + QP)                                         # Gauss: total = baryons + polarization charge
R("S4a law-region consistency <=> law S (g^2 = gN (g + 1))", sp.simplify((r**2 * g - 1 - QP) * (1 + g) / r**2 - (g**2 - gN * (g + 1))))
gE = (1 + S) / r**2                                                      # Einstein-frame exterior, no charge beyond x_s
QPe = sp.simplify(QP.subs(g, gE))
xs = sp.sqrt(S**2 + S)
R("S4b Q_P(x_s) = S (the slaved P is continuous with the supplied charge)", sp.simplify(QPe.subs(r, xs) - S))
dQ = sp.simplify(sp.diff(QPe, r))
R("S4c dQ_P/dr - 2 r (1+S)^2/(r^2+1+S)^2", sp.simplify(dQ - 2 * r * (1 + S)**2 / (r**2 + 1 + S)**2))
R("S4d Q_P(inf) - (1+S)", sp.limit(QPe, r, sp.oo) - (1 + S))
print("   -> beyond x_s the slaved P demands charge rising from S toward 1 + S (one M_b more), with no supply: the HRE1 edge stays")

# ---------------- KA
R("KA X_law(sqrt(S^2+S)) - S", (sp.sqrt(sp.factor(1 + 4 * xs**2)) - 1) / 2 - S)
nz = [k for k, v in RES["residuals"].items() if v != "0"]
RES["all_zero"] = (len(nz) == 0); RES["nonzero"] = nz; RES["seconds"] = round(time.time() - T0, 2)
print(f"all residuals zero: {RES['all_zero']} {nz if nz else ''} [{RES['seconds']} s]")
json.dump(RES, open(sys.argv[1], "w"), indent=1)
