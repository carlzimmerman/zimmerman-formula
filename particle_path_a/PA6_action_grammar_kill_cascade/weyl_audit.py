# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA6 seed 4: an infrared operator quadratic in the Weyl tensor, S = int sqrt(-g) [R/(16 pi G) + C f(box) C].
(i) FLRW: Weyl = 0 (sympy, full Riemann of flat FLRW); the field-equation term is linear in C, so it vanishes there.
(ii) static weak field of a point mass from spin projectors; positivity of the spectral weight vs long-range pull.
(iii) Solar System and gravitational waves.  Writes weyl_audit.out / weyl_audit.json.  Twin: --twin flips the sign
of the spin-0 part in Phi (must break the GR known answer)."""
import sys, json, math
import sympy as sp

TWIN = "--twin" in sys.argv
OUT = []
def P(s=""): print(s); OUT.append(str(s))
BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
P(BANNER); P("PA6 Weyl audit" + (" (TWIN)" if TWIN else "")); RES = {}

# ---------------- (i) Weyl tensor of flat FLRW, conformal time
t, x, y, z = sp.symbols("eta x y z"); a = sp.Function("a")(t); X = [t, x, y, z]
g = sp.diag(-a**2, a**2, a**2, a**2); gi = g.inv(); n = 4
Gam = [[[sp.simplify(sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(n)) / 2)
         for k in range(n)] for j in range(n)] for i in range(n)]
def Riem(i, j, k, l):  # R^i_{jkl}
    return sp.simplify(sp.diff(Gam[i][j][l], X[k]) - sp.diff(Gam[i][j][k], X[l])
                       + sum(Gam[i][k][m] * Gam[m][j][l] - Gam[i][l][m] * Gam[m][j][k] for m in range(n)))
Rd = [[[[sp.simplify(sum(g[i, m] * Riem(m, j, k, l) for m in range(n))) for l in range(n)] for k in range(n)] for j in range(n)] for i in range(n)]
Ric = sp.Matrix(n, n, lambda j, l: sp.simplify(sum(Riem(i, j, i, l) for i in range(n))))
Rs = sp.simplify(sum(gi[j, l] * Ric[j, l] for j in range(n) for l in range(n)))
def Weyl(i, j, k, l):
    return sp.simplify(Rd[i][j][k][l] - (g[i, k] * Ric[l, j] - g[i, l] * Ric[k, j] - g[j, k] * Ric[l, i] + g[j, l] * Ric[k, i]) / 2
                       + Rs * (g[i, k] * g[l, j] - g[i, l] * g[k, j]) / 6)
nz = [(i, j, k, l) for i in range(n) for j in range(n) for k in range(n) for l in range(n) if Weyl(i, j, k, l) != 0]
P(f"(i) flat FLRW: nonzero Weyl components {len(nz)} of 256; Ricci scalar R = {sp.simplify(Rs * a**2)} / a^2 (nonzero, so the check is not empty)")
RES["flrw_weyl_nonzero"] = len(nz)
# Schwarzschild weak field: Weyl nonzero (static galaxies are NOT untouched)
r, GM = sp.symbols("r GM", positive=True)
E_rr = -2 * GM / r**3   # electric Weyl part of a point mass at O(GM), E_ij = d_i d_j Phi - (1/3) delta_ij lap Phi, radial eigenvalue
P(f"    point mass: electric Weyl part E_rr = d^2 Phi/dr^2 = {sp.diff(-GM / r, r, 2)} (nonzero): the operator acts around every mass")

# ---------------- (ii) spin projectors. Phi = (4/3) H2 - (1/3) H0, Psi = (2/3) H2 + (1/3) H0, potentials in units GM/r
s0 = -1 if TWIN else 1
def pots(H2, H0=1):
    return sp.Rational(4, 3) * H2 - s0 * sp.Rational(1, 3) * H0, sp.Rational(2, 3) * H2 + s0 * sp.Rational(1, 3) * H0
Phi_GR, Psi_GR = pots(1)
k = sp.symbols("k", positive=True); mu = sp.symbols("mu", positive=True)
ft = lambda F: sp.simplify(sp.integrate(4 * sp.pi * k**2 * F * sp.sin(k * r) / (k * r), (k, 0, sp.oo)) / (2 * sp.pi)**3)
ft0, ftmu = ft(1 / k**2), ft(1 / (k**2 + mu**2))
KA_ok = (sp.simplify(Phi_GR - 1) == 0 and sp.simplify(Psi_GR - 1) == 0 and sp.simplify(ft0 * 4 * sp.pi * r - 1) == 0
         and sp.simplify(ftmu * 4 * sp.pi * r - sp.exp(-mu * r)) == 0)
P(f"(ii) KA: GR gives Phi = {Phi_GR}, Psi = {Psi_GR} (GM/r units); FT[1/k^2] = {ft0}, FT[1/(k^2+mu^2)] = {ftmu} -> {'PASS' if KA_ok else 'FAIL'}")
RES["KA_GR"] = bool(KA_ok)
# Stelle check: Pi2 = 1 + k^2/m2^2 -> 1/(k^2 Pi2) = 1/k^2 - 1/(k^2+m2^2)
m2 = sp.symbols("m2", positive=True)
pf = sp.apart(1 / (k**2 * (1 + k**2 / m2**2)), k)
P(f"    Stelle (f constant): 1/(k^2 Pi2) = {pf}: a massive spin-2 pole with residue -1 (the known ghost) -> Phi = 1 - (4/3) e^(-m2 r) + (1/3)")
# general healthy model: H2(r) = int rho(s) exp(-sqrt(s) r) ds, rho >= 0; force factor F2(r) = int rho exp(-sqrt(s) r)(1 + sqrt(s) r) ds
xs = sp.symbols("x", positive=True)
dF = sp.simplify(sp.diff(sp.exp(-xs) * (1 + xs), xs))
P(f"    monotonicity: d/dx [e^-x (1 + x)] = {dF} <= 0 for x >= 0, so with rho >= 0, r^2 g / GM is non-increasing in r:")
P("    a ghost-free (positive spectral weight) spin-2 modification can only WEAKEN the pull at large r relative to 1/r^2.")
RES["monotone_factor"] = str(dF)
# two-pole family normalised to GR at short distance: H2 = A + (1 - A) exp(-r/l); A = long-range spin-2 strength
A, l = sp.symbols("A l", positive=True)
Z1 = 1 - A
P("    two-pole family H2 = A + (1 - A) e^(-r/l): residues Z0 = A (massless), Z1 = 1 - A (mass 1/l); healthy iff A <= 1.")
rows = []
for Av in (0.5, 0.8, 1.25, 2.0, 5.0):
    Phi_inf, Psi_inf = [float(v.subs(sp.Symbol('dummy'), 0)) if False else float(v) for v in pots(sp.Float(Av))]
    gam = Psi_inf / Phi_inf; lens_over_dyn = (Phi_inf + Psi_inf) / (2 * Phi_inf)
    rows.append(dict(A=Av, branch="healthy" if Av <= 1 else "ghost", Z1=1 - Av, Geff_far=Phi_inf, gamma_far=gam, Mlens_over_Mdyn_far=lens_over_dyn))
    P(f"    A {Av:5.2f} ({rows[-1]['branch']:7s}, Z1 {1-Av:+.2f}): far field G_dyn/G = {Phi_inf:.4f}, gamma = {gam:.4f}, M_lens/M_dyn = {lens_over_dyn:.4f}")
RES["two_pole"] = rows
# M scaling: a linear theory gives g proportional to M at every r. The law's flat speed v^4 = G M a0 needs a length l = sqrt(GM/a0).
MS = 1.98847e30; Gs = 6.67430e-11; KPC = 3.0856775814913673e19
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    ls = {M: math.sqrt(Gs * M * MS / a0) / KPC for M in (1e8, 6e10)}
    P(f"    [{foot}] the flat-curve length a log potential would need, l = sqrt(G M / a0): {ls[1e8]:.2f} kpc at 1e8 Msun, {ls[6e10]:.2f} kpc at 6e10 Msun "
      f"(ratio {ls[6e10]/ls[1e8]:.1f}); one constant l cannot serve both (linear theories give v^2 = G M / l, slope 2, the law's slope is 4)")
    RES[f"l_needed_{foot}"] = ls
# ---------------- (iii) Solar System and GW, healthy two-pole member with l >= 1 kpc
AU = 1.495978707e11; GMs = 1.32712440018e20; C = 299792458.0
for Av in (0.5, 0.8):
    for lk in (1.0, 30.0):
        L = lk * KPC
        def dg(rau):
            rr = rau * AU; xx = rr / L
            one_minus = xx**2 / 2 - xx**3 / 3 + xx**4 / 8 if xx < 1e-3 else 1 - math.exp(-xx) * (1 + xx)   # series: no float cancellation
            return abs((4 / 3) * (1 - Av) * one_minus) * GMs / rr**2
        dM, dS = dg(1.524), dg(9.537)
        # gamma at 1 AU: H2 at 1 AU
        H2 = Av + (1 - Av) * math.exp(-AU / L); gam1 = (2 / 3 * H2 + 1 / 3) / (4 / 3 * H2 - 1 / 3)
        # GW: massive spin-2 part, group-velocity deficit at 100 Hz: (c / (2 pi f l))^2 / 2
        dv = 0.5 * (C / (2 * math.pi * 100.0 * L))**2
        P(f"(iii) A {Av}, l {lk:4.0f} kpc: |delta g| Mars {dM:.2e} (line 1.4e-15), Saturn {dS:.2e} (7.0e-15); |gamma - 1| at 1 AU {abs(gam1-1):.1e} (2.3e-5); "
          f"massive-mode GW speed deficit at 100 Hz {dv:.1e} (window 3e-15)")
        RES[f"ss_A{Av}_l{lk}"] = dict(dg_mars=dM, dg_saturn=dS, gamma_m1=abs(gam1 - 1), gw_dv=dv)
# ---------------- linear cosmology on sub-horizon scales in the far regime (k << 1/l): growth and lensing
for Av in (0.5, 0.8, 1.25, 2.0):
    Ph, Ps = pots(sp.Float(Av))
    P(f"    cosmology (quasi-static, k << 1/l): A {Av}: growth G_eff/G = {float(Ph):.3f}, lensing (Phi+Psi)/2 / GR = {float((Ph+Ps)/2):.3f}, slip Psi/Phi = {float(Ps/Ph):.3f}")
open("weyl_audit_TWIN.out" if TWIN else "weyl_audit.out", "w").write("\n".join(OUT) + "\n")
json.dump(RES, open("weyl_audit_TWIN.json" if TWIN else "weyl_audit.json", "w"), indent=1)
