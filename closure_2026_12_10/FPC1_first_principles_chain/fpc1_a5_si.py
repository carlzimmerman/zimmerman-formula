"""FPC1 addendum A5, L4: SI arithmetic for the cold term's lower bound against the law's operator.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Static equation of action (A) (QX17 / JOINTS J3, c restored: K = 4 pi G / c^2, Phi dimensionless = Phi_N / c^2):
    div[mu grad Phi] + mu_K^2 (Phi + C) = (4 pi G / c^2) rho.
Over a range where Phi_N changes by DeltaPhi_N, some radius has |Phi + C| >= DeltaPhi_N / (2 c^2) (any C).
Flat curve v: Phi_N = v^2 ln r, so DeltaPhi_N = v^2 over one e-fold in radius.
Ratio R = mu_K^2 (v/c)^2 / 2  /  (4 pi G rho_b / c^2) = mu_K^2 v^2 / (8 pi G rho_b).
"""
import math

G = 6.67430e-11            # m^3 kg^-1 s^-2 (CODATA 2018)
c = 299792458.0            # m/s (exact)
pc = 3.0856775814913673e16 # m (IAU 2015)
Mpc = 1e6 * pc
Msun = 1.98841e30          # kg (IAU 2015 nominal GM_sun / G)
v = 220e3                  # m/s, flat rotation speed
rho_b = 0.1 * Msun / pc**3 # kg/m^3, baryon density 0.1 Msun/pc^3

op = 4 * math.pi * G * rho_b / c**2   # m^-2
print(f"rho_b = {rho_b:.6e} kg/m^3")
print(f"4 pi G rho_b / c^2 = {op:.6e} m^-2")
print(f"(v/c)^2 = {(v/c)**2:.6e}")
for name, mk in [("P9 adopted point (FBR1)", 1e9), ("BBN floor (RPS1)", 8.89e6), ("KiDS-host ceiling (RPS1)", 0.063)]:
    mu = mk / Mpc
    lb = mu**2 * (v / c)**2 / 2
    print(f"{name:28s} mu_K = {mk:.3e} /Mpc = {mu:.6e} /m, 1/mu_K = {1/mu/1.495978707e11:.4e} AU;"
          f" bound = {lb:.6e} m^-2; ratio = {lb/op:.6e} (log10 {math.log10(lb/op):.3f})")
