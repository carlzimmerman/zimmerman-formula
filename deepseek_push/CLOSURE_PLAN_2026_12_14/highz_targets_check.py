#!/usr/bin/env python3
"""HIGHZ_TARGETS_CHECK (2026-12-14): where do the four suggested high-z discs sit relative to the
record's a0-line and its crossing speed v*(z)? Information only.

Inputs are published numbers gathered from the papers' abstracts/tables (not a lane):
- SDSS J0901+1814 (z 2.26): RC100 row (record csv, paper values): Re 3.85 kpc, Vc(Re) 250 km/s,
  sigma0 37 km/s, log Mbar 10.72; 1905.09845: mu~30, i~30 deg, M* 9.5e10, M_gas 1.6e11*(aCO/4.6).
- SPT0418-47 = SPT-S J041839-4751.9 (z 4.225), Rizzo+2020: V_flat 259, Vmax 308, sigma_ext 18,
  flat part R > 2 kpc out to ~4 kpc, M* 1.2e10, f_gas 0.53.
- 9io9 = PJ020941.3 (z 2.5543): V_c sin i = 340, i~50 deg, R_max 2.6 kpc, M_H2 7.5e10, sigma_v 73
  (Geach+; NOEMA CO(3-2) 1807.08895); AGN host.
- SPT0125-47 (z 2.51): ALMA CO(3-2) 2512.05093: tentative velocity gradient only, no rotation curve.

The record's a0-line: g_obs = sqrt(g_bar^2 + a0 g_bar); crossing speed v*(z) = v*(0)/E(z),
v*(0) = 668.53 (canonical) / 807.93 (alt) km/s (ALP1 criteria); above v*(z) the reference layout
(baryons + reference cold-dark-energy halo) is the predicted branch, below it the law.
kappa = 1/2, footings never pooled; adopts nothing; no gate word moves.
"""
import math

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
VSTAR0 = {"canonical": 668.53, "alt": 807.93}
G = 6.674e-11; MSUN = 1.98892e30; KPC = 3.085678e19; KMS = 1e3


def E(z, om=0.3, ol=0.7):
    return math.sqrt(om * (1 + z) ** 3 + ol)


def row(name, z, R_kpc, V_kms, Mb_msun, note=""):
    R = R_kpc * KPC; V = V_kms * KMS
    g_obs = V ** 2 / R
    g_bar = G * Mb_msun * MSUN / R ** 2
    out = [name, f"z {z:.2f}", f"R {R_kpc:.1f} kpc", f"V {V_kms:.0f} km/s",
           f"M_b {Mb_msun:.2e}", f"g_obs {g_obs:.2e}", f"g_bar {g_bar:.2e}"]
    for f in ("canonical", "alt"):
        a0 = A0[f]
        y = g_bar / a0
        g_law = math.sqrt(g_bar ** 2 + a0 * g_bar)
        v_law = math.sqrt(g_law * R) / KMS
        vsz = VSTAR0[f] / E(z)
        out.append(f"{f}: y=g_bar/a0 {y:.2f}, V_law {v_law:.0f} km/s, V_obs/V_law {V_kms / v_law:.2f}, "
                   f"log10(obs/law) {math.log10(g_obs / g_law):+.2f}, v*(z) {vsz:.0f} km/s, above v*: {'YES' if V_kms > vsz else 'no'}")
    print(" | ".join(out) + (("  " + note) if note else ""))


print("# HIGHZ_TARGETS_CHECK 2026-12-14 — suggested high-z discs vs the record's a0-line and v*(z)")
print("# a0-line: g_obs = sqrt(g_bar^2 + a0 g_bar); v*(z) = v*(0)/E(z), v*(0)=668.53/807.93 km/s")
row("J0901+1814", 2.26, 3.85, 250, 10 ** 10.72, "(RC100 Re point; logMbar 10.72; i~30 deg, mu~30)")
row("SPT0418-47", 4.225, 4.0, 259, 1.2e10 * 1.0 + 1.2e10 * 0.53 / 0.47, "(V_flat 259; M* 1.2e10, f_gas 0.53 -> M_b 2.55e10; at R 4 kpc)")
row("9io9", 2.5543, 2.6, 340 / math.sin(math.radians(50)), 7.5e10, "(V_c sin i 340, i~50 deg; M_H2 7.5e10 only; AGN host)")
print("SPT0125-47 | z 2.51 | no rotation curve (tentative velocity gradient only, 2512.05093)")
print()
print("Record sweet spot (a0z lensed-targets 2026-10-27): V ~ 90-160 km/s lensed discs at z 1.5-2.6")
print("(MACS2129-1539, RXJ2248-1652, MACS1149-593, M1149-01802) — where y can reach < 1 within reach.")
