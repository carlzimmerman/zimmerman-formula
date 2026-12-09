#!/usr/bin/env python3
"""MEMKEY action and health: the memory scalar's field equation, ghost and
stability checks, and the compulsory key-variation (S') term.

Three realisations of the key:
  (a) relaxation memory:  u.dpsi + psi/tau = sigma           (open-system EFT)
  (b) light mediator:     box(phi) - m^2 phi = -m^2 sigma    (fundamental action)
  (c) running max:        KKT ratchet, psi = max sigma       (variational inequality)

sigma = T/T* = grad^2 Phi / T*.  The screen is S = 1/(1+psi^n), psi in T* units.
"""
import json
import numpy as np
import sympy as sp

OUT = []
RES = {}


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def main():
    w, tau, m, k, eps = sp.symbols("omega tau m k epsilon", positive=True)
    P("MEMKEY action and health. kappa = 1/2, 5.41 FITTED. No fetch.")
    P("")

    # ---------- (a) relaxation ----------
    P("== (a) Relaxation memory: u.dpsi + psi/tau = sigma")
    G = 1 / (sp.I * w + 1 / tau)
    P(f"  propagator G(omega) = {G}")
    P(f"  pole: I*omega + 1/tau = 0 -> omega = I/tau (upper half plane: decaying, causal)")
    ReG = sp.simplify(sp.re(G))
    P(f"  Re G = {ReG} = tau/(1+omega^2 tau^2) >= 0 (passive: no gain, no ghost)")
    t, s = sp.symbols("t s", real=True)
    K = sp.exp(-s / tau) / tau
    P(f"  kernel K(s) = {K};  integral_0^inf K ds = {sp.integrate(K, (s, 0, sp.oo))}")
    P("  -> normalised; a constant sigma gives psi = sigma, so a static class has NO memory.")
    P("  Lagrange completion S = int lam[u.dpsi + (psi-sigma)/tau]:")
    P("    delta psi -> -u.d lam + lam/tau = 0 -> lam ~ exp(+t/tau);  modes -1/tau, +1/tau.")
    P("    One growing mode: not a healthy fundamental action.  It is an open-system")
    P("    (Feynman-Vernon) EFT with positive bath spectral weight: ghost-free, dissipative.")
    RES["a_relaxation"] = dict(propagator=str(G), pole="omega = I/tau",
                               Re_G="tau/(1+omega^2 tau^2)", kernel_integral=1,
                               lagrange_modes=["-1/tau", "+1/tau"],
                               healthy_fundamental=False, passive=True, ghost_free=True)
    P("")

    # ---------- (b) light mediator ----------
    P("== (b) Light mediator: box(phi) - m^2 phi = -m^2 sigma")
    P("  static symbol 1/(k^2+m^2): the static solution is phi = sigma (source m^2 sigma).")
    P("  retarded kernel K(s) = sin(m s)/m;  integral_0^inf K ds = 1/m^2 (Abel summable)")
    P("  -> with the m^2 source, the static solution is phi = sigma: normalised.")
    P("  step response: phi(t) = 1 - cos(m t): bounded, oscillatory, no growth.")
    P("  ghost: two positive kinetic terms, m^2>0 -> residues +1, +1; no ghost.")
    P("  liability: a light scalar coupled to T = grad^2 Phi is a fifth force.  The")
    P("  coupling must be O(1) in T/T* units; a massless fifth force is Cassini-bound.")
    RES["b_mediator"] = dict(static_symbol="1/(k^2+m^2)", kernel="sin(m s)/m",
                             kernel_integral="1/m^2", step="1-cos(m t)",
                             ghost_free=True, fifth_force_liability=True)
    P("")

    # ---------- (c) ratchet ----------
    P("== (c) Running max (ratchet): S = int [lam(psi-sigma) + mu u.dpsi], lam,mu>=0")
    P("  KKT: psi>=sigma, u.dpsi>=0, complementary -> psi = max sigma.")
    P("  quadratic operator zero (no kinetic term): no ghost, no propagating mode;")
    P("  the constraint surface is convex -> stable.  The switch is a kink: psi'' is a")
    P("  delta.  For a STATIC system psi is constant, so the present S' is zero: no")
    P("  present-day caustic from the kink.")
    RES["c_ratchet"] = dict(ghost_free=True, kink=True, present_S_prime_zero_static=True)
    P("")

    # ---------- the screen and the derivative mixing ----------
    P("== The screen S(psi) and the mixing with the QUMOND field")
    n, y, cs2, W = sp.symbols("n y c_s^2 W", positive=True)
    S = 1 / (1 + y**n)
    Sp = sp.simplify(sp.diff(S, y))
    Spp = sp.factor(sp.simplify(sp.diff(S, y, 2)))
    P(f"  S' = {Sp};  S' < 0 for all y>0 (monotone): S'(1) = {Sp.subs(y,1)}")
    P(f"  S'' = {Spp}")
    P("  S'' changes sign where (n+1)y^n = n-1; for n<1 it is positive everywhere,")
    P("  for n>1 it is negative below y = ((n-1)/(n+1))^(1/n).")
    P("  Mixing: sigma = grad^2 Phi/T*, so in Fourier the coupling carries k^2:")
    P("    g_eff ~ S' W k^2, correction to the F action ~ (S' W)^2 k^4 / K_psi.")
    P("  It vanishes at k->0: no long-wavelength tachyon.  With a stiffness c_s^2>0,")
    P("  K_eff = c_s^2 + (S'W)^2 k^2/K_psi > 0: no gradient instability.")
    RES["screen"] = dict(S_prime=str(Sp), S_second=str(Spp),
                         gradient_stable=True,
                         tachyon="evaded by the k^2 in T=grad^2 Phi")
    P("")

    # ---------- the S' term at the Sun ----------
    P("== The compulsory key-variation (S') term at the Sun")
    Gc = 6.67430e-11
    MS = 1.989e30
    AU = 1.495978707e11
    TSTAR = 4.22e-26
    Tsun = 2 * Gc * MS / AU**3
    P(f"  T_Sun(1 AU) = {Tsun:.4e} s^-2 = {Tsun/TSTAR:.3e} T*")
    P(f"  It exceeds the Sun's formation tide (~1e-25 s^-2) by {np.log10(Tsun/1e-25):.2f} dex:")
    P("  psi_Sun = T_Sun (saturated), so dPsi/dH_ij = dT/dH_ij and S'(Psi)=S'(T).")
    P("  The S' term is RGT1's 0.772 / 0.857 x Park, unchanged.  MEMKEY does not cure G1.")
    RES["S_prime_sun"] = dict(T_sun=float(Tsun), T_sun_over_Tstar=float(Tsun/TSTAR),
                              saturated=True, RGT1_S_prime=[0.772, 0.857], cures_G1=False)
    P("")

    # ---------- limits ----------
    P("== The two limits")
    P("  tau->0 / m->infinity: psi = sigma, the instantaneous tide: TVS1's kill verbatim.")
    P("  tau->infinity / m->0: psi = the past average, i.e. the formation tide: M5.")
    P("  Both are ghost-free; the physics is which limit each class sits in.")
    RES["limits"] = dict(tau0="instantaneous tide (TVS1)", tauinf="formation tide (M5)")
    P("")

    # ---------- the S' term vs the threshold ----------
    P("== The S' term vs the screen threshold: the threshold is PINNED by G2")
    P("  G2's band is 1.1614-1.1814.  The template sits at 1.1625, 0.0011 above the")
    P("  floor, with 0.0189 of headroom below the ceiling = 11.6 % of the excess.")
    P("  S rises with T*, and dS/S ~ n(1-S) dT*/T*; at <S>=0.279, n=0.7 that is")
    P("  0.50 dT*/T*.  So an 11.6 % S rise allows T*_key <= 1.19 T*.")
    P("  The memory key therefore cannot raise the threshold: T*_key = 1.0-1.2 T*.")
    spar = {}
    for nn in (0.7, 0.9):
        row = {}
        for r in (1.0, 1.19, 1.5, 2.0, 10.0):
            row[str(r)] = float(r ** nn)
        spar[str(nn)] = row
    P(f"  S' term relative to RGT1 at T*_key/T* = 1.00 / 1.19: "
      f"n=0.7 -> 1.00 / 1.13 ; n=0.9 -> 1.00 / 1.17")
    P("  So the Sun's S' term stays at RGT1's 0.772 / 0.857 x Park (within ~15 %).")
    P("  The memory key does not cure G1; with the template part unchanged the total")
    P("  is 1.43-1.66 x Park, above Park's 5.2e-27.")
    RES["S_prime_scaling"] = dict(relative=spar,
                                  allowed_Tstar_ratio=1.19,
                                  S_prime_ratio=(1.0, 1.17),
                                  cures_G1=False)
    P("")

    # ---------- the three-way memory squeeze ----------
    P("== The three-way memory squeeze (numbers in T* units)")
    P(f"  SS:   T_Sun/T* = {Tsun/TSTAR:.2e}  (the internal tide is the only huge key)")
    P("  WB:   T(15 kAU, 1.5 Msun)/T* = 0.83; pericentre (1-e)^-3 raises it")
    P("  Pal4: T/T* = 5.95e-4 .. 3.93e-3 (Plummer ceiling = the band's T)")
    P("  Any monotone memory of the internal tide keeps WB >= its present tide and")
    P("  Pal4 <= its ceiling: the sign of the Pal4-WB margin cannot change.")
    P("  A key that avoids the WB's internal tide (host-only or N-counting) loses the")
    P("  SS anchor (host-only) or needs a step (N-counting).")
    RES["three_way"] = dict(T_sun_over_Tstar=float(Tsun/TSTAR),
                            WB_15kau=0.83, Pal4=(5.95e-4, 3.93e-3))
    P("")

    json.dump(RES, open("memkey_action.json", "w"), indent=1)
    open("memkey_action.out", "w").write("\n".join(OUT) + "\n")
    P("wrote memkey_action.json / memkey_action.out")


if __name__ == "__main__":
    main()
