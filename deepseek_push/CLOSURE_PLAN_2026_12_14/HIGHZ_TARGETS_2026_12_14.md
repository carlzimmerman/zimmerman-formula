# HIGH-Z TARGETS — WHERE THE SUGGESTED DISCS SIT (2026-12-14)

Information only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Script `highz_targets_check.py` (published values, abstract/table level); capture `.out`.

Four high-z discs were suggested as tests: SDSS J0901+1814 (z 2.26), SPT0418-47 = SPT-S
J041839-4751.9 (z 4.22), 9io9 = PJ020941.3 (z 2.554) and SPT0125-47 (z 2.51). The record's
flagship high-z test is the deep-MOND BTFR zero point at z ~ 2.5: framework 0.00 (DEC -0.09)
vs LCDM-native +0.33 dex; one clean point at +-0.13 dex decides at 20:1; it needs 2-4 clean
rotators, i.e. curves reaching y = g_bar/a0 <= 0.3 in the outer part (the record's `a0z`
lensed-targets search, 2026-10-27). The record's own a0-line: g_obs = sqrt(g_bar^2 + a0 g_bar);
crossing speed v*(z) = v*(0)/E(z), v*(0) = 668.53 / 807.93 km/s (ALP1 criteria): above v*(z)
the predicted branch is the reference layout (baryons + reference cold-dark-energy halo), below
it the law.

## Where each sits (at its outermost published radius; canonical / alt)

| target | z | R | V | M_b used | y = g_bar/a0 | V_law | V_obs/V_law | log10(g_obs/g_law) | v*(z) | above v*(z)? |
|---|---|---|---|---|---|---|---|---|---|---|
| **J0901+1814** (RC100 Re point) | 2.26 | 3.85 kpc | 250 km/s | 10^10.72 Msun | **5.27 / 4.36** | 253 / 255 km/s | **0.99 / 0.98** | **-0.01 / -0.02** | 201 / 243 | **YES** |
| **SPT0418-47** | 4.22 | 4 kpc | 259 km/s (V_flat) | 2.55e10 (M* 1.2e10, f_gas 0.53) | **2.38 / 1.97** | 181 / 184 km/s | **1.43 / 1.41** | **+0.31 / +0.30** | 101 / 123 | **YES** |
| **9io9** | 2.554 | 2.6 kpc | 444 km/s (V_c sin i 340, i~50) | 7.5e10 (H2 only) | **16.5 / 13.7** | 357 / 359 km/s | **1.24 / 1.24** | **+0.19 / +0.19** | 178 / 215 | **YES** |
| **SPT0125-47** | 2.51 | — | no rotation curve | — | — | — | — | — | 180 / 217 | (ALMA CO(3-2) 2512.05093: tentative velocity gradient only) |

## Reading

- **None of the four is a deep-MOND rotator.** At the outermost published radius they sit at
  y = 2.4 (SPT0418-47), 5.3 (J0901+1814), 16.5 (9io9): transition or Newtonian regime. The
  z ~ 2.5 BTFR zero-point test needs y <= 0.3, which for M_b ~ 1e10 is ~7 kpc and for 1e11 ~22
  kpc; J0901+1814's CO reaches ~8 kpc (y ~ 0.6-1 there), SPT0418-47's [CII] ~4 kpc.
- **All three have V above the record's crossing speed v*(z)** (202-243 km/s at z 2.26; 101-123 at
  z 4.22; 178-215 at z 2.55): the record's own branch for them is the reference layout, not the
  pure a0-line. They are not the clean-rotator class of the z ~ 2.5 zero-point test; the record's
  `a0z` search already named the sweet spot: V ~ 90-160 km/s lensed discs (MACS2129-1539,
  RXJ2248-1652, MACS1149-593, M1149-01802).
- As transition-regime points: **J0901+1814 sits on the a0-line** (V_obs/V_law 0.99 at Re);
  **SPT0418-47 sits 0.31 dex above** it with its published baryons, but those baryons fail the
  record's independence test (M* 1.2e10 from the rotation-curve decomposition; alpha_[CII] 7.3
  fitted against a 3.8-238 prior -> "class C", HIGHZ_INDEPENDENT_BARYON_DISCS_2026-09-30);
  **9io9 sits 0.19 dex above** with a gas-only mass (M_H2 7.5e10), sigma_v 73 km/s and an AGN.
- What the record already holds: **SPT0418-47** ALMA cubes on disk (9.48 GB, unprocessed);
  **J0901+1814** as RC100 row 87 (Re 3.85 kpc, Vc(Re) 250, sigma0 37, logMbar 10.72; record note
  PUBLISHED_VS_ARXIV: this row differs between the published table and the corrected CSV in six
  cells); **9io9** and **SPT0125-47** are not in the record (new leads; 9io9 = new, SPT0125-47 =
  the Dec 2025 ALMA paper).

## What could be done with them (honest options)

1. **J0901+1814 as a transition-regime a0-line point at z 2.26** — its Re point is on the line
   (0.99). The JWST NIRCam stellar mass map (programs 1783/2566) and the ALMA CO(3-2) curve to
   ~8 kpc would test the line over y 5 -> 0.6 — a shape test at z 2.26, not the zero point. Needs
   the NIRCam products (public?) and a re-measurement with the lens model; the record's RC100
   row already has the point.
2. **SPT0418-47** — the 4 kpc point is +0.31 dex above the line with its published baryons; the
   record's own note says those baryons are not independent. Processing the on-disk cubes would
   re-derive the curve, not the baryon mass.
3. **The zero-point test still needs the sweet-spot lenses** (V 90-160 km/s; NIRSpec IFU + ALMA
   CO for MACS2129-1539 / M1149-01802 / RXJ2248-1652 / MACS1149-593): no archive coverage yet
   (the 2026-10-27 search found no JWST NIRSpec IFU on any of the 11).
4. **9io9** — AGN host, sigma_v 73 km/s, gas-only baryons, y = 16.5: Newtonian-regime; no a0
   information unless it has a deep outer curve.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
