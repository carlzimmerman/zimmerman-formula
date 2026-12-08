# HCR1 FROZEN CRITERIA: does G10c's HUD low survive when the red teams' justified corrections are combined?

Committed alone, before any code, output or combined number of this lane. Owner (2026-12-08, relayed by the coordinating
session): "keep going ultrathink on the fails.. what can we learn from them?". TEST lane. kappa = 1/2 and 5.41 are FITTED.
Footings (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled. Cold dark energy is a gravitating field
component, never a particle. **Adopts nothing; changes no gate word.** Words change only by the owner's dated decision.

## 0. Why this lane

G10c (105 ALFALFA HI-rich UDGs, "HUDs", form B canonical median -0.647 on HIW1's central chain; AGC 114905 -0.727) is now
the only reason G10 FAILS (decision 2026-12-08a). Its red teams each moved one factor at a time: HIW1 (HI width -> V_c),
INC2 (inclination selection), TRG1 (distances), RDU1 (residual drivers), HRC1 (resolved curves), RTG10 (stated errors).
P4R1 showed for Pal 4 that a corner of combined justified factors can overturn a rejection that every single factor
upheld. HCR1 asks the same of the HUDs.

**Not blind.** Known before this file: UDP1 HUD -0.698 (i 60); HIW1 central -0.647 [-0.732, -0.517], HIW1 corner -0.419
[-0.530, -0.303] (Durbala b/a, R_t 1.0, sigma 10, H0 74, HI x0.9, M/L x0.5), one-at-a-time steps (R_t 1.0 +0.09, H0 74
+0.03, HI x0.9 +0.03, M/L x0.5 +0.03, sigma 10 +0.02, Durbala +0.02); HIW1 FRIDA corner -0.213 [-0.492, -0.038]; INC2
central -0.573, favourable (O20, beta 1.12, population) -0.453 [-0.560, -0.335], population alone -0.503, O20 alone
-0.535; TRG1 distance bands; LCU1 LCDM -0.60 to -0.68; RDU1 method swap +0.013; HRC1 resolved rows -0.55, nearer bare
baryons. No joint corner of HIW1's non-inclination factors with INC2's inclination model has been computed.

## 1. Pinned inputs (read only; the code checks every sha256 at start and stops on a mismatch)

| file | commit | sha256 |
|---|---|---|
| closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py | cbee4e17e7 | 4a1440a956b6d38aff5d53aaf088a55b3f509d80c569063dbab08188133afd59 |
| closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv | cbee4e17e7 | 7bcd6853fd23022180c82ea3d7da7d7c3c0c14ad85b5e236deb3313cea23656d |
| closure_2026_11_19/INC2_udg_inclination_selection/inc2.py | cbee4e17e7 | 627d08dd977e9c3c665c98ac56bd6560a420a9a86975cf46ed5c07d6da267308 |
| closure_2026_11_19/LCU1_lcdm_on_hud_wall/lcu1.py | cbee4e17e7 | 3b0fc83d49c645a228798183f457f75a2313761c3749b866e93e13b45cde5d75 |
| closure_2026_11_19/LCU1_lcdm_on_hud_wall/lcu1.json | cbee4e17e7 | 44231212c7a1849974fc0905c11d56b41a877a1b5763516b81a26837e77383bb |
| closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1.py | cbee4e17e7 | 976e1b3fcb85e82bfe3853141fb1337eb1c1a58f2fab4c72cf086abbc7938553 |
| closure_2026_12_07/HRC1_hud_resolved_curves/hrc1.py | e323b2ba97 | ea0aaf3d5c15018467488b0b3867040c7ef1bb9627a2830818bba8feca1f482d |
| real_research/data/alfalfa_huds_leisman2017.tsv | f33d4e86a9 | b07be422ab7df813aacff68d7fd344b4215d2753b0beec538d17591edbdad562 |
| real_research/data/alfalfa_sdss_durbala2020_t1.tsv | f33d4e86a9 | 29a3ef06134279b3a611d5d1a5e69db40203865e6a376146f5466933a01beadc |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv | cbee4e17e7 | 6bc28f77ac26598d5e7600a16a775324166e3bbe66e6386257ef880620345a82 |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/frd1_results.json | cbee4e17e7 | 347ffc7783d7cad84d1080114a2db9e21a4827f6e7355a4bd1c6cd4560b3bc6f |

Reuse: `inc2.py` is imported as a module (its own `import hiw1` builds the HUD / FRIDA rows, the HI forward model, the law
`gl` and `boot_median`; neither main block runs; bytecode writing is off). `lcu1.py` is executed read-only up to its
`# ====... main` line. `mir1.py` is executed read-only up to `# ---------------- one evaluation` (ring-code `disc_g`, the
FRIDA median Sigma_HI shape, `g_law` with the 1D-averaged external field). `hrc1.py` is read as text only for Shi+2021's
tilted-ring table `SHI_CURVE`. None is edited or run as a whole. No download.

## 2. Corrections the red teams treated, and which are justified (each one ELEMENT; one level per element)

"Justified" (set J) = the level rests on a published measurement or on the record's own measurement of these rows. Set J+
= every bracket end the red teams used (information only). Overlapping treatments are ONE element and are never stacked.

| element | treated by | central | J levels | J+ adds | justification / overlap |
|---|---|---|---|---|---|
| INC: inclination (estimator, intrinsic shape q0 / family, selection beta, b/a use) | UDP1 (i 60), HIW1 (stat q0 0.35 beta 0; Durbala per-galaxy b/a), INC2 (triaxial families x beta x b/a), RTG10 (0.27 dex stated sigma) | HIW1 central (oblate q0 0.35, beta 0, population) | INC2 families T35, O50, R45 x beta in {beta_SB, beta_SB own-colour, beta_r, beta_FRIDA, 0} x b/a in {population, sigma_ba 0.08, 0.15, 0.25}; or HIW1 Durbala per-galaxy b/a (q0 0.35) | INC2 family O20 (thin oblate) | betas are measured on the same 105 HUDs' Leisman+2017 selection margins or FRIDA I's forward model (INC2); T35 / O50 / R45 follow published UDG / dwarf shape measurements (INC2's sources, PROVISIONAL); thin C/A 0.20 is not a measured UDG shape, so J+ only. HIW1's estimator, q0 and INC2's model all set the same sin i: ONE element. RTG10's 0.27 dex is the stated per-row error (kept in s_i), not a correction. The ALFALFA W50^-3/4 weight stays on (INC2's "weight off" is not a correction) |
| RT: rotation-curve shape R_t / R50,HI (W50 vs V_flat, rising curves) | HIW1 | 0.5 | 0.25, 0.5, R_t,meas | 1.0 | R_t,meas = least-squares fit of V_f (1 - exp(-R / R_t)) to Shi+2021's AGC 242019 HI tilted-ring curve (HRC1 `SHI_CURVE`, 4 rings) divided by FRIDA I's R50,HI 6.3 kpc (HIW1 `T2`), capped at 1.0; the only tabulated resolved HUD curve on disk; computed and printed before any corner |
| SIG: HI turbulence sigma (in the forward model; not a linear subtraction) | HIW1 | 8 km/s | 4, 6, 8, 10 | | 4: measured UDG dispersions (Mancera Pina+2019, as quoted by HIW1); 4.5-7.7 AGC 242019 (Shi+2021); 6-10 HIW1's dwarf bracket. SIG and ADC act jointly inside the forward model |
| ADC: pressure support / asymmetric drift | HIW1 | on | on | | pressure support is present in every HI disc; "off" is not a correction |
| DIST: distance scale | HIW1 (H0 67 / 74), TRG1 (flow errors) | H0 70 | H0 67, 70, 74 | | Planck 67.4 / SH0ES 73.0 +- 1.0. TRG1's coherent 300 km/s flow at median cz 5409 is a 5.5 % scale, the same element as H0 74: not added. TRG1's independent peculiar velocities move the median by about +-0.02 and enter no corner (reported from TRG1) |
| ML: stellar M/L_r | HIW1 | x1 (0.77) | x0.5, x1, x2 | | published colour-M/L calibrations differ by about a factor 2 at blue colours (Bell+2003 vs Zibetti+2009 as compared by McGaugh & Schombert 2014; from memory, PROVISIONAL) |
| HI: HI flux scale | HIW1 | x1 | x1 | x0.9, x1.1 | no published measurement of a coherent ALFALFA flux offset was located: J+ only. HI self-absorption and molecular gas would only raise the gas mass (unfavourable to the law); not applied |
| HE: helium factor | HIW1 | 1.33 | 1.33, 1.36 | | primordial Y; 1.33 is already the low end |
| GEOM: baryonic field at 3 r_h | UDP1 / HIW1 / LCU1 (point mass), HRC1 (thin-disc force) | point mass M_b at 3 r_h | point, disc | | disc = HRC1's `gN_at(geom="disc")` recipe: MIR1 ring code, FRIDA median Sigma_HI shape at the Wang+2016 R_HI (HIW1's own HUD HI size), helium x HI scale on the gas; exponential stellar disc R_d = r_h / 1.678; MIR1's HZ. The SPARC control and LCU1's matched dwarfs are graded with disc (rotmod) forces, HRC1 graded resolved HUDs with this disc force |
| EFE: external field | UDP1 | none (form B as graded is the isolated law) | none | none | not a data correction: a model change; UDP1 found field HUDs sit at the floor and the no-EFE choice preferred. REPORTED only: the J corner with MIR1's 1D-averaged law at e = 0.01 and 0.05 a0 |

Treated and NOT corrections (no level): RDU1 (no observed variable carries the gap; its method swap, +0.013 on SPARC dwarfs,
is a validation); HIW1 route E (K = 0.79, deepens the low by 0.21; unfavourable, reported); HRC1's resolved rows (not width
rows; supply RT and GEOM above); LCU1 (LCDM ingredients, section 5); Lelli 2024's i = 15 deg for AGC 114905 (a fit output,
not a measurement).

## 3. The joint chain (per object, jointly; never by adding dex shifts)

For a level vector Pm, each HUD's data-side V_c at R = 3 r_h (70 / H0) is solved by HIW1's forward model with INC2's
posterior-weighted solve (`inc2.hud_vc_w(h, pci(...), Pm)`, or `hiw1.hud_vc(h, Pm)` for the Durbala option), with Pm's
R_t, sigma, ADC, H0, HI scale. The prediction g_B = nu(g_N / a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y) (HIW1 `gl`), g_N from
Pm's M/L, HI, helium, H0 and geometry. Delta = log10(V_c^2 / R / g_B). Every element acts inside this one chain.

**Statistic:** the 105-HUD median of Delta with UDP1's / HIW1's `boot_median` 95 % interval (4000 resamples, seed 11,
per-row s_i = HIW1's h["s"]). **Line: -0.10 dex** (HIW1's and INC2's own tolerance band).

**Corner rule (each footing on its own median; same rule for J and J+):**
1. One-at-a-time: from central, each element alone at each of its levels (INC: each option). Printed.
2. Start: each element at the level that raised the footing's median most alone (central if none raised it).
3. Coordinate ascent, element order INC, RT, SIG, DIST, ML, HE, GEOM (J+ adds HI after ML): re-pick each element's level
   that maximises the median with the others held; cycle until a full cycle changes nothing (at most 4 cycles). The result
   is the corner. The sum of the one-at-a-time gains is printed beside the joint gain.

## 4. Words (per footing; on the 105 HUDs)

- **NOT EVALUABLE**: any check K0a-K0e, K1, K2 fails, or fewer than 100 of the 105 HUDs have a V_c at the corner.
- **REACHES THE LINE**: the J corner's upper 95 % end >= -0.10.
- **STANDS**: the J corner's upper 95 % end < -0.10.

Reported with the word (no word of their own): the J+ corner and whether it would read differently; the extra uniform
shift beyond the J corner that the line needs; Newton and constant-a0 MOND (1.2e-10) on the J chain; the EFE cells.

**FRIDA (as HIW1 handled it, reported, not in the word):** HIW1's 9 FRIDA rows, FRD1-scaled law at R_last (`frida_pred`),
data side `frida_vc` with i_HI + di sigma_i; J levels di in {-1, 0, +1}, RT, SIG, ML, HE (J+ adds di -2 and HI); no H0 or
GEOM element (FRD1's distances and full-disc law, as HIW1). Corner by the same rule on the FRIDA median; its upper end is
read against the same -0.10 line. It is not in the word because G10c's row grades the 105 HUDs and AGC 114905 (RTG10
table), not FRIDA. Known before freezing: HIW1's FRIDA corner already reached -0.038.

**AGC 114905 (reported separately):** UDP1's resolved row (V 26.9 km/s at i 31, R 9.9 kpc, V_bar 21.4, M* 8.3e7, M_gas
1.22e9, D 78.7). J levels: i in {29, 31, 33} (Mancera Pina+2024 31 +- 2), D in {77.2, 78.7, 80.2} (+-1.5; g_obs ~ 1/D,
g_N fixed), M/L x{0.5, 1, 2} on the stellar share of V_bar^2, helium 1.33. Corner = the levels that raise Delta most.
Delta per footing and its reading against -0.10.

## 5. LCDM on the same joint chain (like for like)

LCU1's 8 combinations ({Moster13, Behroozi13, Read17, Padmanabhan17} x {NFW, DC14}, its constants, scatters, 4000 draws,
seeds) evaluated on the J corner's baryons (M*, M_HI, R, g_bar including GEOM) and the J corner's V_c: g_LCDM = g_bar +
G M_halo(< R) / R^2, reference = the median draw. Printed: median and the same boot_median interval as form B, and LCU1's
own p_low word. Also on the central chain (K0e). The J corner is the one chosen for form B canonical; LCDM is not given a
corner of its own (reported: the LCDM median on the alt-footing corner too).

## 6. Checks

- **K0a law:** max over y in logspace(-4, 4) of |gl(y) / y - (1/2 + sqrt(1/4 + 1/y))| < 1e-12.
- **K0b HIW1 central:** the HCR1 chain with every element central reproduces hiw1_table.csv `D_B_can_central` per row
  (max |diff| < 2e-3) and the median -0.647 (+-0.002).
- **K0c HIW1 corner:** `hiw1.run_chain` at HIW1's corner gives HUD -0.419 [-0.530, -0.303] and FRIDA upper -0.038 (+-0.003).
- **K0d INC2:** `inc2.run` gives central -0.573 and favourable -0.453 [-0.560, -0.335] (+-0.003).
- **K0e UDP1 / LCU1:** UDP1's i 60 conversion gives -0.698 (+-0.002); LCU1 R1 + NFW on its own HUD objects -0.661 (+-0.005).
- **K1 planted law:** per footing, each HUD's W50 is replaced by the width for which the central chain gives Delta = 0;
  the whole corner procedure is run on the planted rows; the word must read REACHES THE LINE and the central median must
  be within 0.01 of 0.
- **K2 MUTATE (`--mutate`):** (a) nu = 1 through hiw1's own flag: at the J corner form B equals Newton per row
  (max |diff| < 1e-12); (b) all elements off = central (K0b repeated); (c) word flip: the word is re-derived from the printed
  upper ends by an independent function; the mutate run flips the recorded word and its consistency check must FAIL.
- **Lean:** `HCR1.lean` certifies every printed reading (integer upper end x 1000 against -100) and both lane words by
  `decide`, exit 0; `HCR1_MUTATE.lean` with one word flipped must exit 1.

Single process, `nice -n 15`, one BLAS / OpenMP thread, memory < 2 GB, one job at a time, no large files. Any code fix after
a first run goes into DEPARTURES.md, committed before the rerun.

## 7. What it means (stated before any number)

- **REACHES THE LINE:** the 105-HUD low is not robust to the red teams' justified corrections combined; the G10c HUD sub-row
  would sit where G10b / G10d sit after RTG10 (whether to relabel it is the owner's call). AGC 114905 and Malin 1 still
  carry G10c until graded otherwise.
- **STANDS:** the HUD low survives the joint justified corner; G10c FAILS stands. Whatever LCDM's number on the same chain
  is, it is printed beside: under the same rules the HUDs count against LCDM by that amount.
- Neither word changes any gate. Adopts nothing.
