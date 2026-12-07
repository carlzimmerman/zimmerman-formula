#!/usr/bin/env python3
"""MWC1 inputs: the census table (MWC1_CRITERIA.md section 2), written to mwc1_inputs.json.

Tags
  controls  mcm, N1, N3 (MWS1, McMillan shape), L1, L2 (MWS2, Lian shape), K1_X_mcm, K2_L_lian (composite path known answers)
  scan      P_mcm_<M>, P_lian_<M>: point census (sigma = 0.001 M) at M = 2.40 ... 6.00e10 step 0.05e10
  rows      R_<Sigma>_<disc>_<bulge>: disc shape at Sigma_sun (assigned at R0 = 8.122) + bulge component
  mutate    C_MUTATE: row R_McK_F_Val with the hook skipped
Census mass convention (MWS1): M = analytic disc + bulge mass; s = M / 5.43e10 (grid stars = s x McMillan's grid stars).
"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mwc1_common as C      # noqa: E402

MWS1IN = json.load(open(os.path.join(C.MWS1, "mws1_inputs.json")))["census"]
MWS2IN = json.load(open(os.path.join(C.MWS2, "mws2_inputs.json")))["census"]

# ------------------------------------------------------------------ published components (criteria section 2; sources verified)
SIGMA = {   # local stellar column incl. remnants, Msun/pc^2: (value, 1-sigma, halo_free, source)
    "Lian": (31.712, 31.712 * 0.388 / 2.640, True, "Lian+2025 2508.13665 Gaia-recalibrated profile at R = 8.2 (MWS2 read); error = the paper's 14.7 % on M*"),
    "McK": (33.4, 3.0, True, "McKee, Parravano & Hollenbach 2015 1509.05334: stars 27.0 + WD 4.9 + BD 1.2"),
    "Fly": (35.5, 35.5 * 3.0 / 33.4, True, "Flynn+2006 astro-ph/0608193 Table 2 (incl. WD 5.4, BD 1.8, thick 7.0); no error printed: McKee's 9 % adopted"),
    "BR13": (38.0, 4.0, False, "Bovy & Rix 2013 1309.0809 (dynamical DF fit with a dark halo in the potential)"),
    "APO": (43.43, 43.43 * 0.388 / 2.640, True, "Lian+2025 APOGEE normalisation at R = 8.2 (MWS2 read; the paper calls the APOGEE/Gaia gap unexplained)"),
}
DISC = {   # shape, halo_free, source
    "L": (True, "Lian+2025 measured radial profile (MWS2 sigma_disc), Lian Table 1 vertical"),
    "F": (True, "flat inner disc: 0 inside 3.5 kpc, flat 3.5-7.5, exponential R_d 2.64 (Licquia & Newman 2016 1607.05281) outside; Lian vertical"),
    "X": (False, "inward exponential: McMillan 2017 thin + thick (scale lengths fitted with an NFW halo), own vertical"),
}
BULGE = {  # (mass, 1-sigma, kind, R_region_kpc or None, halo_free, source)
    "Lia": (0.673e10, 0.0, "bulge-only", None, True, "Lian+2025 bulge split (no error printed)"),
    "Val": (2.0e10, 0.3e10, "region", 1.4, True, "Valenti+2016 1510.07425 stars+remnants, |b|<9.5 |l|<10 deg (VVV red clump + NICMOS IMF)"),
    "BHG": (1.55e10, 0.15e10, "region", 1.4, False, "Bland-Hawthorn & Gerhard 2016 1602.07702 VVV-box stellar 1.4-1.7e10 (incl. inner disc)"),
    "Por": (1.88e10, 0.12e10, "bar-bulge", None, False, "Portail+2017 1608.07954 bulge 1.34 + long bar 0.54 (M2M with a dark halo; inner disc 1.29 separate)"),
    "PorD": (1.88e10 + 1.29e10, math.hypot(0.12e10, 0.12e10), "bar-bulge+inner-disc", None, False,
             "Portail+2017 bar/bulge 1.88 + inner disc 1.29 (F shape only: the F disc is empty in the bar region)"),
}


def disc_inside(disc, Sigma0, Rr, n=200001):
    R = np.linspace(0.0, Rr, n)
    sig = {"X": C.sigma_X, "F": C.sigma_F, "L": C.sigma_L}[disc](R)
    return float(2 * math.pi * np.trapz(sig * R, R) * Sigma0 * C.PC2)


census = {}
census["mcm"] = dict(M=5.43e10, err=0.57e10, spec={"kind": "mcmillan"}, role="control C0")
for t in ("N1", "N3"):
    k = {"N1": "N1_Lian2025_total", "N3": "N3_local_anchor"}[t]
    census[t] = dict(M=MWS1IN[k]["M"], err=MWS1IN[k]["err"], spec={"kind": "mcmillan"}, role=f"control C1 (MWS1 {t})")
for t in ("L1", "L2"):
    census[t] = dict(M=MWS2IN[t]["M"], err=MWS2IN[t]["err"], spec={"kind": "lian"}, role=f"control C2 (MWS2 {t})")

# K1: McMillan's own discs + bulge through the composite path
MB_MCM = 98.4e9 * C.LP._bulge_unit_mass() * (1.0)          # RHO0_B x unit integral (same shape)
SIG_MCM = (C.S0_THIN * math.exp(-C.R0 / C.RD_THIN) + C.S0_THICK * math.exp(-C.R0 / C.RD_THICK)) / C.PC2
census["K1_X_mcm"] = dict(M=5.43e10, err=0.57e10, spec={"kind": "comp", "disc": "X", "Sigma0": SIG_MCM, "Mb": MB_MCM},
                          role="control K1 (composite path = McMillan)")
SIG_L = float(C.LP.sigma_disc(C.R0))
census["K2_L_lian"] = dict(M=MWS2IN["L1"]["M"], err=MWS2IN["L1"]["err"],
                           spec={"kind": "comp", "disc": "L", "Sigma0": SIG_L, "Mb": C.LP.M_BULGE}, role="control K2 (composite path = Lian, L1 census)")

for shape in ("mcm", "lian"):
    for i in range(73):
        M = round(2.40e10 + 0.05e10 * i, 1)
        census[f"P_{shape}_{M / 1e10:.2f}"] = dict(M=M, err=0.001 * M, spec={"kind": "mcmillan" if shape == "mcm" else "lian"}, role="scan (point)")

rows = []
for sk, (S0, eS, hfS, srcS) in SIGMA.items():
    for dk, (hfD, srcD) in DISC.items():
        Md = C.disc_mass(dk, S0)
        for bk, (Mb, eb, kind, Rr, hfB, srcB) in BULGE.items():
            if bk == "PorD" and dk != "F":
                continue
            sub = disc_inside(dk, S0, Rr) if (kind == "region" and dk in ("X", "L")) else 0.0
            Mb_eff = max(Mb - sub, 0.0)
            M = Md + Mb_eff
            err = math.hypot(Md * eS / S0, eb)
            tag = f"R_{sk}_{dk}_{bk}"
            census[tag] = dict(M=M, err=err, spec={"kind": "comp", "disc": dk, "Sigma0": S0, "Mb": Mb_eff},
                               role="census row", M_disc=Md, Mb_published=Mb, disc_inside_region_subtracted=sub,
                               halo_free=bool(hfS and hfD and hfB), sources=[srcS, srcD, srcB])
            rows.append(tag)
for t in list(rows):
    q = dict(census[t]); q["err"] = 0.001 * q["M"]; q["role"] = "point twin of " + t
    census["Q" + t[1:]] = q
mt = dict(census["R_McK_F_Val"]); mt["spec"] = dict(mt["spec"], mutate_skip_hook=True); mt["role"] = "MUTATE twin (hook skipped)"
census["C_MUTATE"] = mt

out = dict(census=census, rows=rows, MB_MCM=MB_MCM, SIG_MCM=SIG_MCM, SIG_L_R0=SIG_L,
           gas_note="gas = McMillan 2017 HI + H2 (CFG514), unchanged in every census")
json.dump(out, open(os.path.join(HERE, "mwc1_inputs.json"), "w"), indent=1)
print(f"McMillan bulge {MB_MCM:.4e}, Sigma*(R0) discs {SIG_MCM:.3f}; Lian Sigma_disc(R0) {SIG_L:.3f}")
for t in rows:
    c = census[t]
    print(f"{t:<16} M {c['M']:.4e} +- {c['err']:.3e}  disc {c['M_disc']:.3e}  bulge {c['spec']['Mb']:.3e} (sub {c['disc_inside_region_subtracted']:.2e})  "
          f"band top {(c['M'] + c['err']) / 1e10:.3f}  halo-free {c['halo_free']}")
print(len(census), "tags")
