# UDP1: form B's "low" across 392 low-surface-brightness / dwarf systems. W1 NO VERDICT, W2 NO VERDICT (both FRAGILE)

TEST lane. Adopts nothing, relabels no lane, changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark
energy is a gravitating field component, never a particle. Footings canonical / alt, never pooled. Criteria:
FROZEN_CRITERIA.md + AMENDMENT_A1.md, hashed in CRITERIA_SHA256.txt (11:25 EST) before any residual. Not blind (the
record's RB2 / FRD1 / UD1 numbers were known). Run: `python3 udp1.py` (about 6 min) and `python3 udp1.py --mutate`.

## Sample (N = 392, one row per object)

Dispersion (123): 42 MW satellites, 33 M31 satellites, 12 LG field (LVD), 4 group UDGs (DF2, DF4, NGC 5846_UDG1,
UDG1137+16), 23 cluster UDGs with stellar dispersions (Coma 12, Perseus 4, Hydra I 6, Virgo 1), 8 Virgo UDGs with GC
dispersions only, 1 field UDG (DGSAT-I). Rotators (269): 9 FRIDA UDGs (W50 + FRIDA i), 105 other ALFALFA HUDs
(W50, statistical i), AGC 114905 (resolved), Sextans A (McQuinn plateau), 153 SPARC (Q < 3, i >= 30) as control.
New download: Gannon+2024 living UDG catalogue (github, 7 kB) and arXiv sources for host-centred positions (Perseus,
Hydra I, NGVS, NGC 5846_UDG1, UDG1137+16), in `_external_data/udp1/`.

## Form B residual pattern (dex in g; canonical, alt in the .out)

| set | N | median | words |
|---|---|---|---|
| all | 392 | -0.051 [-0.100, -0.017] | LOW 77, HIGH 47 |
| field bin (floor g_ext) | 270 | -0.120 | |
| satellite / group bin | 91 | +0.256 | |
| cluster bin | 31 | +0.220 | |
| SPARC control | 153 | -0.003 [-0.034, +0.031] | CONSISTENT (alt: -0.040, LOW) |
| ALFALFA HUDs (W50) | 105 | -0.698 [-0.821, -0.592] | CLASS LOW (60 LOW rows) |
| FRIDA (W50, HI i) | 9 | -0.376 [-0.633, -0.196] | CLASS LOW |
| AGC 114905 resolved | 1 | -0.727 | LOW |
| MW satellites | 42 | +0.496 | CLASS HIGH |
| M31 satellites | 33 | +0.090 | CONSISTENT |
| LG field | 12 | -0.055 | CONSISTENT |
| cluster UDGs, stars | 23 | +0.139 | CONSISTENT |
| cluster UDGs, GCs | 8 | +1.170 | CLASS HIGH |
| group UDGs | 4 | -0.450 | (N < 5): DF2 -0.74, DF4 -0.94 LOW |

Among the 123 dispersion systems only 6 are LOW: Crater II, NGC 147, IC 1613, DF2, DF4, PUDG_R16 (5 %).

**W1 = NO VERDICT** on both footings: the whole-sample median is below 0 but the satellite and cluster bins sit above.
FRAGILE: dropping the HUD class gives LOW IS ISOLATED TO FEW OBJECTS.

**W2 = NO VERDICT** on both footings. Full sample: rho(Delta_B, log g_ext) = +0.47 (p 1e-4), positive, i.e. hosted
systems sit HIGHER, the opposite of an EFE signature. But that is a field-rotator vs hosted-dispersion split: inside
the dispersion-only rows rho = +0.13 (p 0.15). FRAGILE: dropping the cluster-star class gives HIGH TRACKS HOST FIELD.
No variant of the g_ext recipe (d_proj / 2 d_proj, V_host +-20 %, floor 0.003 / 0.05) or of M* (x2, /2) moves a word.
No variant gives a negative trend. Surface brightness: rho = -0.02 (p 0.65), no track.

## Which pattern the data want

| model | median | chi2/N | rho vs g_ext (all / dispersion) | W2 |
|---|---|---|---|---|
| form B (no EFE) | -0.05 | 4.1 | +0.47 / +0.13 | NO VERDICT |
| QUMOND+EFE (1D average) | -0.02 | 8.6 | +0.64 / +0.43 (p 1e-4) | HIGH TRACKS HOST FIELD |
| Newton | +0.61 | 29.9 | +0.63 / +0.09 | NO VERDICT |

Adding the external field lowers the prediction exactly where the data are already high (MW satellites go from +0.50 to
+1.10, cluster UDGs from +0.14 to +0.93) and changes nothing for the low field UDGs (their g_ext is the floor). It
creates a significant trend inside the dispersion rows that form B does not have. On this table the no-EFE choice is
preferred (chi2/N 4.1 against 8.6). The EFE rescues DF2 / DF4 only by 0.03 dex at their recipe distances (D4 median
-0.45 -> -0.42).

## What it means for row 36

- The dispersion lowness is a few-object property (6 of 123), it does not track g_ext, and the other group / cluster
  UDGs (Coma, Hydra I, Perseus, Virgo, NGC 5846_UDG1) are consistent or high. Row 36's FAILS stands; UDP1 explains
  none of it and gives no EFE rescue.
- A separate, population-wide low exists: isolated gas-rich HI-bearing UDGs measured by HI line widths (105 HUDs at
  -0.70, FRIDA at -0.38, AGC 114905 at -0.73), with the SPARC control at 0. It sits at the floor g_ext, so it cannot be
  a host-field effect. It is the same direction as DF2 / DF4 but in a different estimator; the HUD number relies on a
  statistical inclination and W50 is not V_flat (the HUD drop is the FRAGILE point). FRIDA's resolved curves will decide it.

## Checks

KA1 RB2's DF2 / DF4 residuals to 4e-4 dex; KA2 FRIDA local law vs FRD1 within 9 %; KA3 UD1's 62.2 km/s to 0.2 %;
KA4 deep limit 0.4 %; KA5 EFE limits pass. Shuffle: median |rho| 0.036 over 200 g_ext shuffles (PASS). MUTATE
(nu = 1): form B = Newton to 2e-16 on every re-derived row (PASS; KA1-KA3 bite as they should). As first written the
MUTATE check also counted the 9 FRIDA rows, whose B speed is FRD1's recorded value and cannot mutate, and failed (1.02);
the check was narrowed to re-derived rows after that run (only the --mutate branch changed; udp1.out is unaffected).

## Caveats

Hosted rows mix estimators with field rotators; the dispersion-only test is the clean one. Positions for Coma come from
the Freundlich table's projected distances. UDG1137+16 has no position (bracket 50-400 kpc). The QUMOND+EFE reference is
the record's 1D angle average, not a full QUMOND solve. LVD rows carry RB2's default binary factors. Gas is omitted for
dispersion systems (as in RB2).
