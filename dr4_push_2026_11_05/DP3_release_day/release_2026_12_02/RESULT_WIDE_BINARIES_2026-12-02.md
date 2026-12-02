# Gaia DR4 wide binaries, 2026-12-02: the registered result

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework. Scored
as frozen: the 11-05 rows (decision 2026-11-15) by `dr4_outcome_map.py`; one verdict line per footing (11-15b Q4).

## Verdict, as the scorer prints it

| footing | gamma-hat | sigma_fit | sigma_sys(b) (seed-mean NSS-off entry) | sigma | (gamma-1)/sigma | (anchor-gamma)/sigma | gate | **LABEL** |
|---|---|---|---|---|---|---|---|---|
| canonical | 1.1375 | 0.0475 | 0.0412 | 0.0629 | +2.19 | +0.38 (Arm A 1.1614) | PASS (< 0.048) | **UNDECIDED** |
| alt | 1.1575 | 0.0487 | 0.0300 | 0.0572 | +2.75 | +0.60 (Arm A 1.1917) | PASS (< 0.058) | **UNDECIDED** |

UNDECIDED means the registered 3-sigma lines are not reached in either direction: neither "v3s survives (bare law
excluded)" nor "v3s excluded (screened reading)". It is not survival, exclusion or a result for or against the
framework. Robustness (A3.2): canonical (a), (e), (g2) all UNDECIDED; alt (a) UNDECIDED, (e) SCREENED_EXCLUDED,
(g2) UNDECIDED (not identical, so UNDECIDED in any case). The screened-excluded edge on alt is gamma-hat >= 1.1716.

Information only (no verdict weight): A3 AQUAL anchors (canonical 1.1667 / 1.1448, alt 1.1986 / 1.1730) all
UNDECIDED; CW1 bare law 1.149 / 1.208; D2 section 4 QUMOND 1.175 / 1.151 and 1.210 / 1.182; FN6 windows.

## Inputs (all committed or hashed)

- Primary catalogue `wide_binaries_dr4.csv` (G8; 7,416 pairs; sha256 43badf73ec687097...), fit `pipeline_dr4.log`.
  Early note with these fit lines: DOI 10.5281/zenodo.24760341 (v1.0), 10.5281/zenodo.24760493 (v1.1).
- sigma_sys(b): `O12_sigma_sys.out` / `sigma_sys_dr4.json`. Rung shifts against the dp3 base fit (1.1400 / 1.1525):
  R_chance < 0.001 +0.0825 / +0.0600; 3-20 kAU +0.0275 / +0.0325; NSS-off entry as the seed mean (decision 11-05c):
  Delta_bar +0.0018 (SE 0.0022) / +0.0053 (SE 0.0020), K = 50. (b) seed-mean 0.0412 / 0.0300 (single-seed 0.0575 / 0.0450,
  printed as information). (a) 0.020, (e) 0.0192 / 0.0138, (g2) 0.0222 / 0.0219. sigma_build 0.0096 / 0.0090 (G10, K 50).
- Seed label (G10): canonical not seed-sensitive; alt seed-sensitive (7 of 51 builds at or above the alt-top edge minus
  2 sigma_tot). Section 1.5 stability requirements (computed, no verdict weight, ruling 2026-10-22): kappa window 51/51
  pass; R_chance < 0.001 rung 0/51 pass (it moves gamma-hat UP by +0.07 to +0.11 in every build); 3-20 kAU 50/51 and
  41/51; RUWE < 1.2 51/51. **The stability requirements fail on the R_chance rung on both footings**, stated here in the
  same sentence as the label.
- NSS-off rung (G11): 7,909 pairs; 570 pairs reaching cut 13 without a cone, extract fallback flagged 0 (~1.24 expected
  with cones; decision 11-15b Q2).
- R statistic (G14, once only): run after the archive cone spot-check C7 read TRANSPORT IDENTICAL (the owner's condition;
  433,096 rows over 1,047 pairs, 0 differences): **R 1.1033 +- 0.1590, N_R 435, UNDECIDED** (CFG816's own label; the
  outcome map prints the same; a kill needs R >= 1.477). `G14_cfg816_r_dr4.out`.

## Report-only lines

- Amendment 14(c) separation-resolved statistic (O16, `sepbins_dr4.json`): r_b from +0.031 +- 0.016 (2-3 kAU) to
  +0.104 +- 0.084 (20-30 kAU); it cannot change a label.
- Anisotropy lines: **carry no reading** (NOTE_2026-12-02_ANISOTROPY_FRAME_DEFECT.md: the frozen split mixes celestial and
  Galactic north; frame-consistent split -0.02 / +0.03, no split).
- V-RUWE variant (decision 12-02h, information): 7,454 pairs, gamma-hat 1.1075 +- 0.0425 / 1.1150 +- 0.0412
  (extract-builder cut 13).
- D7 N4.3: the 3-20 kAU rung fails its 1-sigma_fit rule in about 40 % of mock repeats under a correct model (CFG943).
- N7: CFG740 falsifiers 1 and 2 not scored. D8 mock-triple injection: not run.

## Departures and routes of the day (each recorded in its lane)

Logged-in archive access (DP9); DP5 D1-D3 (untyped NSS tables, FITS text columns, parallel G5 fetch); G5 ids on a
superset of candidate components; DR4SF1 early stage-F route (E2 BUILDER FILE IDENTICAL; candidates and catalogue rebuilt
from the builder's file byte-identical); bulk cones (DR4BLK1 W3; DP10 USABLE, 2,142 missing entries all ESA-added; C7
TRANSPORT IDENTICAL); synchronous stage-G correlations (async stalled at ESA); correlation cache pre-filled synchronously before
G11S; G10 with --jobs 10 and G11S by the DR4PAR1 prefill route (both PARALLEL ROUTE IDENTICAL on DR3); G11S used an
absolute-path copy of the neighbours manifest (same entries; not committed: it holds a home path).

## Post hoc note: what the R_chance < 0.001 rung removes (information only; a hypothesis)

Composition from the primary catalogue and stage A: base 7,416 pairs (median total mass 1.254, fainter G 15.59,
s 4.08 kAU, d 179 pc, 13.7 % beyond 10 kAU); kept by the rung 6,599 (1.249, 15.62, 3.73 kAU, 182 pc, 7.7 %); dropped
817 (1.281, 15.28, 12.50 kAU, 159 pc, 62.4 %). The rung leaves mass and magnitude unchanged and thins the wide, deep
bins; its upward gamma shift may come from refitting the asymptote with fewer deep pairs rather than from a cleaner
sample. Not tested.
