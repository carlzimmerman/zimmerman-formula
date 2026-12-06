# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA4 step 2: the dark medium's particle mass m from K_min = 1/(12 Lambda_s^2 m^6) with Lambda_s fixed by step 1;
comparisons with PA2's windows and the Bose condition at a MW-like and a cluster point. Every number also in SI.
--mutate: K_min read without the (km/s)^2 -> (m/s)^2 factor 1e6; detected by the SI c_s cross-check; exit 1.
kappa = 1/2 and 5.41 FITTED. POST HOC. Adopts nothing."""
import sys, math
from pa4_common import *

MUT = "--mutate" in sys.argv
OUT = []; FAIL = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    if not ok: FAIL.append(name)
S1 = json.load(open(os.path.join(HERE, "pa4_step1.json")))["results"]
P(BANNER); P("PA4 step 2" + (" (MUTATE)" if MUT else ""))

# KA: helium-4 ideal Bose T_c
mHe = 6.6464731e-27; nHe = 145.0 / mHe
Tc = 2 * math.pi * HBAR ** 2 / (mHe * KB) * (nHe / ZETA32) ** (2 / 3)
check(f"KA helium-4 ideal-gas T_c = {Tc:.3f} K (3.13)", abs(Tc - 3.13) < 0.01)

def mstar_eV(rho_kg_m3, sigma_ms):                   # SI: m_*^4 = (2 pi)^(3/2) hbar^3 rho / (zeta sigma^3)
    m4 = (2 * math.pi) ** 1.5 * HBAR ** 3 * rho_kg_m3 / (ZETA32 * sigma_ms ** 3)
    return kg_to_eV(m4 ** 0.25)
def mstar_eV_nat(rho_kg_m3, sigma_ms):               # natural-unit route
    return ((2 * math.pi) ** 1.5 * rho_to_nat(rho_kg_m3) / (ZETA32 * (sigma_ms / C) ** 3)) ** 0.25

POINTS = {"MW-like (1e7 Msun/kpc^3, sigma 156 km/s)": (1e7, 156.0), "cluster (1e5 Msun/kpc^3, sigma 1000 km/s)": (1e5, 1000.0)}
res = {}
for f in FEET:
    L = S1[f]["Lambda_s_eV"]
    Kn = K_to_nat(KMIN[f]) * (1e-6 if MUT else 1.0)
    m = (1 / (12 * L ** 2 * Kn)) ** (1 / 6)
    # SI cross-check: c_s at 1e7 Msun/kpc^3 from K in SI vs from Lambda, m (natural)
    rho = 1e7 * MSUN_KPC3
    cs_SI = math.sqrt(3 * K_to_SI(KMIN[f])) * rho
    cs_nat = rho_to_nat(rho) / (2 * L * m ** 3) * C
    check(f"[{f}] c_s at 1e7 Msun/kpc^3: SI {cs_SI/1e3:.6g} km/s = natural {cs_nat/1e3:.6g} km/s (1e-6)", abs(cs_nat / cs_SI - 1) < 1e-6)
    P(f"[{f}] Lambda_s {L*1e3:.4f} meV, K_min {KMIN[f]:.4g} (km/s)^2 kpc^6 Msun^-2 = {Kn:.4e} eV^-8 -> m = {m:.4f} eV "
      f"(= {m*EV/C**2:.4e} kg); Lambda_s m^3 = {L*m**3:.4e} eV^4 (QX28 printed 2.0058e-05 / 2.5252e-05)")
    P(f"   sensitivity: m ~ K_min^(-1/6) Lambda_s^(-1/3): a factor 2 in K_min moves m by {2**(-1/6):.3f}; factor 10 by {10**(-1/6):.3f}")
    w = PA2_WIN[f]; cmp = {}
    for k in ("G3", "G5"):
        lo, hi = w[k]
        word = "INSIDE" if lo <= m < hi else f"OUTSIDE (below by {lo/m:.3g})" if m < lo else f"OUTSIDE (above by {m/hi:.3g})"
        cmp[k] = word; P(f"   PA2 {k} window [{lo}, {hi}) eV: {word}")
    cmp["G4"] = "OUTSIDE (PA2: no m passes X-COP)"; P(f"   PA2 G4: {cmp['G4']}")
    cmp["diag"] = f"diagnostic {w['diag']} eV / m = {w['diag']/m:.3g}"; P(f"   PA2 {cmp['diag']}")
    pts = {}
    for name, (rk, sk) in POINTS.items():
        ms = mstar_eV(rk * MSUN_KPC3, sk * 1e3); ms2 = mstar_eV_nat(rk * MSUN_KPC3, sk * 1e3)
        check(f"[{f}] m_* two routes agree ({ms:.5g} vs {ms2:.5g} eV)", abs(ms / ms2 - 1) < 1e-6)
        word = "CONDENSED" if m < ms else "NORMAL"
        pts[name] = dict(m_star_eV=ms, ratio=ms / m, word=word)
        P(f"   {name}: m_* = {ms:.4g} eV, m_*/m = {ms/m:.3g} -> {word}")
    P(f"   galaxy condenses and cluster does not? {'YES' if pts[list(POINTS)[0]]['word']=='CONDENSED' and pts[list(POINTS)[1]]['word']=='NORMAL' else 'NO'}")
    res[f] = dict(m_eV=m, K_nat_eV_m8=Kn, cs_1e7_kms=cs_SI / 1e3, pa2=cmp, points=pts)

if MUT: P(f"MUTATE: {len(FAIL)} checks failed -> {'BITES, exit 1' if FAIL else 'DOES NOT BITE'}")
dump("pa4_step2_MUTATE.json" if MUT else "pa4_step2.json", dict(results=res, fails=FAIL))
open(os.path.join(HERE, "pa4_step2_MUTATE.out" if MUT else "pa4_step2.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAIL else 0)
