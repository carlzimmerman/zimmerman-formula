"""QAC1 post hoc red team (information only, no label changes): the glide's g_R against the direct V_c(R0)^2 / R0.

Inputs:
  glide g_R from qac1_dr4.json (l_max 3);
  the DR4 self-built curve's V_c(R0) from DR4MWV1 BLIND_RERUN.md (MWB1 detail);
  published direct values (approximate literature numbers, quoted, not fetched here).
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
KPC = 3.0856775814913673e19

d = json.load(open(os.path.join(HERE, "qac1_dr4.json")))
# pull the baseline numbers the frozen run printed
txt = open(os.path.join(HERE, "qac1_dr4.out")).read()
gR, stat, lmx, floor, tot = 2.6685, 0.0490, 0.0238, 0.1067, 0.1198      # e-10, from qac1_dr4.out budget line
assert "g_R = 2.6685; stat 0.0490, l_max 0.0238" in txt
s_meas = np.hypot(stat, lmx)                                           # measurement error, no model floor

direct = [  # name, V_c km/s, sigma km/s, R0 kpc
    ("DR4 self-built curve (DR4MWV1 / MWB1 detail)", 229.15, 9.80, 8.178),
    ("Eilers et al. 2019 (stat 0.2, systematic about 2 %)", 229.0, 0.02 * 229.0, 8.122),
    ("GRAVITY R0 + Sgr A* proper motion, R0 8.122", 234.8, 2.5, 8.122),
    ("GRAVITY R0 + Sgr A* proper motion, R0 8.178", 236.3, 2.5, 8.178),
]
print("QAC1 red team, glide vs direct V_c (information only; frozen labels unchanged)")
print(f"glide g_R = {gR:.3f}e-10; measurement error (stat + l_max) {s_meas:.3f}; frozen floor {floor:.3f}; total {tot:.3f}")
for name, V, sV, R0 in direct:
    g = (V * 1e3) ** 2 / (R0 * KPC) * 1e10
    sg = 2 * sV / V * g
    gap = gR - g
    s1 = np.hypot(s_meas, sg)
    s2 = np.hypot(tot, sg)
    Vg = np.sqrt(gR * 1e-10 * R0 * KPC) / 1e3
    print(f"  {name}: V {V:.1f} +- {sV:.1f} -> g {g:.3f} +- {sg:.3f}; gap {gap:+.3f} ({100*gap/g:+.1f} %); "
          f"{gap/s1:.1f} sigma (measurement only), {gap/s2:.1f} sigma (with the 4 % floor); glide V at this R0 {Vg:.1f}")

# (2) non-axisymmetric pulls: what fraction of g would be needed
for name, V, sV, R0 in direct:
    g = (V * 1e3) ** 2 / (R0 * KPC) * 1e10
    print(f"  excess needed over {name.split(' (')[0]}: {100*(gR-g)/g:.1f} % of the axisymmetric radial force")

# (3) the direct V_c against the registered V_c(R0) bands (CFG553 P2_Vc_R0, LFL1 halo), km/s
bands = {"form B canonical": (217.58, 234.73), "form B alt": (222.86, 240.03), "LCDM predicted halo": (228.71, 251.25)}
print("direct V_c against the registered V_c(R0) bands (km/s; distance in sigma of each direct value, 0 inside):")
for name, V, sV, R0 in direct:
    row = []
    for b, (lo, hi) in bands.items():
        dd = 0.0 if lo <= V <= hi else min(abs(V - lo), abs(V - hi)) / sV
        row.append(f"{b} {dd:.2f}")
    print(f"  {name}: " + "; ".join(row))
