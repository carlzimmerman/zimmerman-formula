# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA5 P5 (CRITERIA.md section 8): abundance of one thermal fermion species, Delta N_eff, the (Delta N_eff)^-3 identity.
    nice -n 17 python3 pa5_abund.py      -> pa5_abund.json / pa5_abund.out   (reads pa5.json for the P4 edges)
kappa = 1/2 and 5.41 FITTED; POST HOC. SI throughout."""
import os, json, math, random
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
HBAR = 1.054571817e-34; KB = 1.380649e-23; C = 299792458.0; G = 6.67430e-11; EVJ = 1.602176634e-19
MPC = 3.0856775814913673e22; ZETA3 = 1.2020569031595942; TCMB = 2.7255; TNU0 = (4 / 11) ** (1 / 3) * TCMB
RHOC_H2 = 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G)


def n0(g=2.0, T=TNU0): return 3 * ZETA3 / (4 * math.pi ** 2) * g * (KB * T / (HBAR * C)) ** 3
def m_for(omega, g=2.0, T=TNU0): return omega * RHOC_H2 / n0(g, T) * C ** 2 / EVJ


if __name__ == "__main__":
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER); P_("PA5 P5: abundance and its price. kappa = 1/2 and 5.41 FITTED; POST HOC.")
    R = dict(banner=BANNER, lane="PA5", part="P5"); ck = {}
    m1 = m_for(1.0); mT = m_for(1.0, T=TCMB)
    ck["C3"] = bool(abs(m1 / 94.1 - 1) <= 5e-3); ck["T3_bites"] = bool(abs(mT / 94.1 - 1) > 0.05)
    P_(f"n0 (g 2, T_nu0 {TNU0:.4f} K) = {n0()*1e-6:.2f} cm^-3; rho_crit/h^2 = {RHOC_H2:.5e} kg/m^3 = {RHOC_H2*C**2/EVJ*1e-6:.1f} eV/cm^3")
    P_(f"C3 Omega h^2 = 1 at m = {m1:.2f} eV (94.1, instant decoupling; the common 93.14 includes non-instant decoupling) -> {'PASS' if ck['C3'] else 'FAIL'}; twin T3 (T_cmb) {mT:.2f} eV -> {'BITES' if ck['T3_bites'] else 'DOES NOT BITE'}")
    mab = m_for(0.1196); mab120 = m_for(0.120)
    P_(f"Omega h^2 at 11 eV: {11/m1:.4f} (with 93.14: {11/93.14:.4f}); mass for omega_d 0.1196: {mab:.3f} eV (93.14 convention {0.1196*93.14:.3f}); for 0.120: {mab120:.3f} eV")
    R.update(m_Omega1=m1, m_abund=mab, m_abund_0120=mab120, Omega_h2_11eV=11 / m1)
    P5 = json.load(open(os.path.join(HERE, "pa5.json")))
    R["window"] = {}
    for f in ("canonical", "alt"):
        w = P5["per_foot"][f]["P4"]["i_U"]; lo, hi = w["m_low"], w["m_high"]
        if lo is not None and hi is not None and lo <= hi:
            word = "ABUNDANCE MASS INSIDE THE WINDOW" if lo <= mab <= hi else f"OUTSIDE (factor {max(lo / mab, mab / hi):.3g})"
        else:
            word = f"OUTSIDE (no window; m_abund / galaxies' m_high = {mab / hi:.3g}; hot systems' m_low / m_abund = {lo / mab:.3g})"
        R["window"][f] = dict(m_low=lo, m_high=hi, word=word)
        P_(f"[{f}] P4 primary edges m_low {lo:.3g} (hot systems need at least), m_high {hi:.3g} (galaxies tolerate up to) -> {word}")
    dN = 1.0; R["DeltaNeff"] = dN
    P_(f"Delta N_eff of one thermal species (g 2, xi 1, counted while relativistic) = (g/2) xi^4 = {dN:.3f} against 0.3 -> RADIATION LIMIT EXCEEDED BY {dN/0.3:.3g}")
    zrel = mab / (3.15 * KB * TNU0 / EVJ) - 1
    P_(f"   (the species turns non-relativistic near 1 + z = m / (3.15 k T_nu0) = {zrel+1:.3g}; at z 1089 it is matter for the CMB; the 0.3 line is read as the radiation count before that, e.g. at nucleosynthesis)")
    # identity
    Nf, a, xi, m, K, s3 = sp.symbols("N_f alpha xi m K s3", positive=True)
    msol = sp.solve(sp.Eq(m * Nf * a * xi ** 3, K), m)[0]
    rho = Nf * a * msol ** 4 * s3; dNe = Nf * a * xi ** 4
    sym_ok = sp.simplify(rho * dNe ** 3 - K ** 4 * s3) == 0
    rho_tw = Nf * a ** 2 * msol ** 4 * s3; tw_ok = sp.simplify(rho_tw * dNe ** 3 - K ** 4 * s3) != 0
    random.seed(5); worst = 0.0
    for _ in range(1000):
        nf, al, x = random.uniform(0.2, 6), random.uniform(0.05, 1.0), random.uniform(0.2, 1.5)
        mm = 1.0 / (nf * al * x ** 3); r_ = nf * al * mm ** 4; d_ = nf * al * x ** 4
        worst = max(worst, abs(r_ * d_ ** 3 - 1.0))
    ck["identity_sympy"] = bool(sym_ok); ck["identity_numeric"] = bool(worst <= 1e-12); ck["identity_twin_bites"] = bool(tw_ok)
    P_(f"identity rho_max (Delta N_eff)^3 = K^4 sigma^3 with m = K / (N_f alpha xi^3): sympy {'HOLDS' if sym_ok else 'FAILS'}; 1000 random draws max |rel err| {worst:.1e}; twin (alpha^2 in the cap) -> {'BITES' if tw_ok else 'DOES NOT BITE'}")
    meq = mab * 0.3 ** -0.75; R["m_eq_dN03"] = meq
    P_(f"at fixed abundance the ceiling-equivalent mass is m_eq = m_abund (Delta N_eff)^(-3/4); Delta N_eff <= 0.3 needs m_eq >= {meq:.2f} eV (ceiling x {0.3**-3:.1f})")
    for f in ("canonical", "alt"):
        hi = R["window"][f]["m_high"]; P_(f"   [{f}] galaxies tolerate up to {hi:.3g} eV: the abundance-and-radiation set m_eq >= {meq:.3g} lies above it by {meq/hi:.3g}")
    R["checks"] = ck; R["all_ok"] = bool(all(ck.values())); P_(f"checks {ck}; all ok {R['all_ok']}")
    json.dump(R, open(os.path.join(HERE, "pa5_abund.json"), "w"), indent=1)
    open(os.path.join(HERE, "pa5_abund.out"), "w").write("\n".join(OUT) + "\n")
