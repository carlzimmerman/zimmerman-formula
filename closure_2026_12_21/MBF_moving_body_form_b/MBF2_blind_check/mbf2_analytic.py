#!/usr/bin/env python3
"""MBF2 analytic steps (no fitting): scales of the moving-body problem, per footing, written to mbf2_analytic.out
(or mbf2_analytic_MUTATE.out with --mutate, where the held stiffness is planted wrong: M - 1 -> M + 1).

A. Galilean covariance (symbolic check with sympy): with sigma' = sigma + w.x - w^2 t/2 ... chi invariant.
B. WKB stiffness of the held charge: omega^2 = 4 pi G rho_held (M_theta - 1), M_theta in [1+x, (1+x)^2].
   Deep isolated point mass: 4 pi G rho_held = v_f^2 / r^2, x = v_f^2/(r a0)  =>  omega^2 r^2 = G M / r (isotropic branch).
C. Ram-pressure stand-off: rho_bar w^2 = rho_held c_s^2 with c_s^2 = omega^2 r^2  =>  R_s^3 = v_f^2 M / (4 pi rho_bar w^2)
   and v_t(r) = sqrt(v_f^2 M / (4 pi rho_bar r^3)) ~ M^(3/4) a0^(1/4) rho_bar^(-1/2) r^(-3/2).
D. Unheld start: Newtonian infall of the background onto the body (the hold cancels the charge's self-gravity at
   linear order: Xi - phi = 0 when mu = 0 and mu_K = 0), mass gathered in 10 Gyr vs the held mass needed.
E. mu_K = 1e9 per Mpc: size of mu_K^2 psi against div(mu grad psi) in the static law at 1 kpc.
"""
import sys
import numpy as np

G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19; MPC = 1e3 * KPC; GYR = 3.156e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RHO_BAR = 5.41 * 0.0224 * 1.8785e-26
MUT = "--mutate" in sys.argv


def galilean_check():
    """sigma'(x', t) = sigma(x' + w t zhat, t) + w z' + w^2 t/2 gives v' = v - w zhat and the same Bernoulli
    function chi + phi = -d_t sigma + |grad sigma|^2/2 at the same physical point; checked on test functions."""
    import sympy as s
    t, x, y, z, w = s.symbols("t x y z w", real=True)
    tests = [s.exp(-x ** 2 - (z - 2 * t) ** 2) * s.sin(3 * t) + z ** 3 * t,
             s.cos(x * z + t ** 2) + y * z * t ** 2, s.log(1 + x ** 2 + y ** 2 + z ** 2) * t]
    worst = 0
    for f in tests:
        def bern(g):
            return -s.diff(g, t) + (s.diff(g, x) ** 2 + s.diff(g, y) ** 2 + s.diff(g, z) ** 2) / 2
        fp = f.subs(z, z + w * t) + w * z + (w ** 2 * t / 2 if not MUT else w ** 2 * t)
        d = s.simplify(bern(fp) - bern(f).subs(z, z + w * t))
        worst = d if d != 0 else worst
    return worst


def main():
    out = []
    p = out.append
    p("MBF2 analytic scales" + (" (MUTATE: stiffness M-1 -> M+1)" if MUT else ""))
    p("Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    d = galilean_check()
    p(f"A. Galilean check: Bernoulli(sigma') - boosted Bernoulli(sigma) = {d}  (0 means chi is invariant)")
    p(f"rho_bar (5.41 x Omega_b rho_crit) = {RHO_BAR:.4e} kg/m^3")
    for fo, a0 in A0.items():
        p(f"\n== footing {fo}, a0 = {a0:.4e}")
        for Mm in (1e10, 1e11):
            M = Mm * MSUN
            vf2 = np.sqrt(G * M * a0)
            rM = np.sqrt(G * M / a0)
            p(f"M = {Mm:.0e} Msun: v_flat = {np.sqrt(vf2) / 1e3:.1f} km/s, r_M = {rM / KPC:.2f} kpc")
            for rk in (10, 30, 100, 300):
                r = rk * KPC
                gN = G * M / r ** 2
                g = 0.5 * (gN + np.sqrt(gN ** 2 + 4 * gN * a0))
                x = g / a0
                # held density, exact for the law: 4 pi G rho = (1/r^2) d/dr [r^2 (g - gN)]
                h = 1e-4 * r
                def ex(rr):
                    gn = G * M / rr ** 2
                    return rr ** 2 * (0.5 * (gn + np.sqrt(gn ** 2 + 4 * gn * a0)) - gn)
                rho_h = (ex(r + h) - ex(r - h)) / (2 * h) / r ** 2 / (4 * np.pi * G)
                Mm1_lo, Mm1_hi = x, (1 + x) ** 2 - 1
                if MUT:
                    Mm1_lo, Mm1_hi = x + 2, (1 + x) ** 2 + 1
                cs_lo = np.sqrt(4 * np.pi * G * rho_h * Mm1_lo) * r
                cs_hi = np.sqrt(4 * np.pi * G * rho_h * Mm1_hi) * r
                vt = np.sqrt(rho_h * cs_lo ** 2 / RHO_BAR)
                p(f"  r = {rk:4d} kpc: x = {x:.3f}, rho_held/rho_bar = {rho_h / RHO_BAR:.3e}, "
                  f"c_s = {cs_lo / 1e3:.1f}-{cs_hi / 1e3:.1f} km/s (sqrt(GM/r) = {np.sqrt(G * M / r) / 1e3:.1f}), "
                  f"response period 2pi r/c_s = {2 * np.pi * r / cs_lo / GYR:.2f} Gyr, "
                  f"stand-off v_t = {vt / 1e3:.0f} km/s")
            for wk in (46, 230, 370, 600):
                w = wk * 1e3
                Rs = (vf2 * M / (4 * np.pi * RHO_BAR * w ** 2)) ** (1 / 3)
                p(f"  w = {wk} km/s: stand-off R_s = {Rs / KPC:.0f} kpc (deep-law scaling, order-unity coefficient)")
            # D. unheld start: Newtonian infall in 10 Gyr (radial free fall from rest of a uniform sphere point)
            t = 10 * GYR
            rff = (2 * G * M * (2 * t / np.pi) ** 2) ** (1 / 3)
            Mg = RHO_BAR * 4 / 3 * np.pi * rff ** 3
            for rk in (10, 30, 100):
                Mneed = (rk * KPC) ** 2 * (0.5 * (G * M / (rk * KPC) ** 2 + np.sqrt((G * M / (rk * KPC) ** 2) ** 2
                         + 4 * G * M / (rk * KPC) ** 2 * a0)) - G * M / (rk * KPC) ** 2) / G
                p(f"  unheld, w = 0: background within the 10 Gyr free-fall radius {rff / KPC:.0f} kpc = {Mg / MSUN:.2e}"
                  f" Msun; held mass needed inside {rk} kpc = {Mneed / MSUN:.2e} Msun; ratio {Mg / Mneed:.4f}")
            for wk in (46, 230, 600):
                w = wk * 1e3
                bh = 2 * G * M / w ** 2
                Mbh = RHO_BAR * w * np.pi * bh ** 2 * t
                p(f"  unheld, w = {wk}: Bondi-Hoyle sweep in 10 Gyr = {Mbh / MSUN:.2e} Msun (b = {bh / KPC:.2f} kpc)")
    # E. mu_K = 1e9 per Mpc
    muK = 1e9 / MPC
    p("\nE. mu_K = 1e9 per Mpc: 1/mu_K = %.3e m = %.1f AU" % (1 / muK, 1 / muK / 1.496e11))
    for fo, a0 in A0.items():
        M = 1e10 * MSUN
        r = 1 * KPC
        vf2 = np.sqrt(G * M * a0)
        psi = vf2 * np.log(r / (3000 * KPC))
        p(f"  {fo}: at 1 kpc, |mu_K^2 psi| / |div(mu grad psi)| ~ mu_K^2 r^2 ln(R/r) x / x = "
          f"{muK ** 2 * abs(psi) / (vf2 / r ** 2):.3e}: the static law of line 47 is not the MOND law at kpc;"
          f" the held charge is set by mu_K^2 Xi, the moving-body question is moot for this equation")
    txt = "\n".join(out)
    fn = "mbf2_analytic_MUTATE.out" if MUT else "mbf2_analytic.out"
    open(fn, "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
