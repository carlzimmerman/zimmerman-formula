# MBF13 RESULT: the co-falling sum rule, checked step by step, and what follows from it

**Checked again on 2026-12-23 ([WBM1](../../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** the comparison with the DR4 pairs does not stand once the full error is used.

2026-12-22. Information only.
- mu_K = 0 only; P9 is not evaluated.
- kappa = 1/2, 5.41 and L* are FITTED.
- Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.
- No gate word moves; rows keep their grading; nothing is adopted. The charge is cold dark energy, never a particle.

Contract: `../FROZEN_CRITERIA_SUM_RULE_ADDENDUM.md` (local 78611373ba) and its erratum
`../FROZEN_CRITERIA_SUM_RULE_ERRATUM_2026-12-22.md` (local 294aee6ebb). The erratum arrived before the plan was committed,
so it is built into the plan (`CANDIDATES.md`, eb9422bd86) and is not a departure.

Commits:
- eb9422bd86: the plan, alone;
- d5db6088bf: scripts and outputs;
- 8fd7bbca7d: the Lean pair completed to the plan.

## Words

| item | word |
|---|---|
| S1, the sum rule | **SUM-RULE-HOLDS** (near-zone monopole; conditions below) |
| (a) door, literal frozen line (k = B^-1/2, B = 1.0425 / 1.0601) | canonical **DOOR-SHUT-BY-SUM-RULE**; alt **DOOR-OPEN** (gap 0.43 sigma, below) |
| (a) door, corrected identification (k = 1/gamma_v, B = 1.0868 / 1.1238; erratum, POST HOC) | **DOOR-SHUT-BY-SUM-RULE** on both footings |
| (a) wide-binary centre-of-mass motion against single stars | no datum on record |
| (c) the progenitor's place | **STREAM-DATUM-ON-RECORD** (tail counts; no cross-track offset on record) |
| (d) rule 5 | **UNRELATED** |
| Lean | 23 theorems, no sorry, EXIT 0; the mutant file (6 false statements) fails, EXIT 1 |

**The one-line question.** Can the co-falling state give wide binaries their boost without taking the same factor off the
Galactic acceleration of every star, the binaries' own centres of mass included?

**Answer: no.** The host pulls only the baryons of a co-falling unit (C5). So the unit falls at g/B(R), where B(R) is the
boost of its whole carried sphere. A binary at separation s inside that sphere gets the boost B(s) <= B(R) (C9). Its
centre of mass loses at least the same factor from the Galaxy's pull, and so does every single star that carries its
charge.

Only a tracer with no charge of its own (B = 1) keeps the Galactic pull. Its binaries are Newtonian. At the smallest boost
that makes the DR4 wide binaries CONSISTENT, the record's own G12 scorer gives a new row against form B:
- under the corrected identification, on both footings;
- under the literal line, on canonical.

## S1. The sum rule, step by step (`mbf13_sumrule.py`, 24 checks, all pass)

| id | check | result |
|---|---|---|
| C1 | (M_b + M_D) a = M_b g | a = g M_b/(M_b + M_D) |
| C2 | div(h grad Xi) d_i Xi = d_j T_ij for any Xi and any h | holds: the Xi force on a region is a surface integral; nothing splits a non-linear Xi into host and self parts |
| C3 | where Xi is held (grad Xi = grad phi), T^N - T^Xi is the AQUAL stress with mu = 1 - h | holds |
| C4 | the unit's AQUAL charge | M_b (Newton flux 4 pi G (M_b + M_D) minus hold flux 4 pi G M_D); across the layer, [mu d_r Xi] = -a cos(theta), which integrates to 0 |
| C5 | first-order stress on a far sphere | G0 [mu_e grad dphi + mu'_e G0 d_z dphi z].n, so the force is (AQUAL charge) x g = M_b g, for any R and any carried share. With a general host, the force is M_b g + b M_tau, where b is the host's push on free charge |
| C6 | far field of an AQUAL charge in a uniform field | AQUAL flux 4 pi K mu_e sqrt(1 + L); Newton flux 4 pi K asin(k)/k, with k = sqrt(L/(1 + L)) (see DEPARTURES D2) |
| C7 | Gauss just outside R | the layer has zero net mass, so the monopole is M_b + M_D; on the axis, the layer's dipole over the monopole is 2(1 - mu_e) R/r |
| C8 | far zone | G_eff/G along the field is 1/mu_e for any carried share, and 1/(mu_e sqrt(1 + L)) across it |
| C9 | the product, near-zone monopole | (G_eff/G)(A/g) = 1 for any carried M_D. Inside the carried sphere it is (M_b + M_D(<s))/(M_b + M_D) <= 1 |
| C10 | at R = r_t,law | (M_b + M_D)/M_b = 1/mu_e, so A = mu_e g = g^2/(a0 + g) = g_N, the host's Newtonian baryons-only field |
| C11 | any R, or only r_t,law | B(R) rises with R. The CF5 layer pulls the baryons at mu_e g, and momentum asks g/B(R). These agree only at R = r_t,law |
| C12 | rigid co-motion | the dipole must obey d^2p/dt^2 = M_b g - (M_b + M_D) mu_e g, which is zero only at the edge |
| C13 | does the cancellation need a held host? | yes. a = (M_b g + b M_D)/(M_b + M_D); a host with no clock gradient at the body (b = g) gives a = g, and then the product is B |

**Conditions beside the word.** Each was checked, not assumed:
- the host field is uniform over the unit (no tides);
- the charge outside the carried sphere is held in the host's clock (C5, C13);
- the carried charge moves rigidly and steadily with the baryons (C12);
- mu_K = 0 and a weak field;
- a steady state exists only at R = r_t,law (C11).

The time-dependent lanes MBF5 and MBF6 never reach this state (`../RESULT_HOSTED.md`). So the sum rule describes a state
that the theory's own dynamics has not been shown to produce.

**Sizes beside the word, at the Sun's place** (graded field 1.778e-10 / measured 2.32e-10):

| | canonical | alt |
|---|---|---|
| B = 1/mu_e | 1.5265 / 1.4035 | 1.6362 / 1.4876 |
| far zone, G_eff/G across the field | 1.3163 / 1.2369 | 1.3884 / 1.2910 |
| far zone, G_eff/G averaged over the sphere | 1.3802 / 1.2883 | 1.4630 / 1.3510 |
| left-behind charge's monopole (C8) | -0.146 / -0.115 M_b | -0.173 / -0.137 M_b |
| far-zone product across the field | 0.862 / 0.881 | 0.849 / 0.868 |
| layer dipole over monopole, on the axis at R | 0.690 / 0.575 | 0.778 / 0.656 |

The far-zone product along the field is 1 at r_t,law. Across the field it is below 1. Step 2 as written sets aside the
charge left behind outside R. That charge makes the far-zone pull anisotropic, and its sphere-averaged pull is 8 to 11 per
cent below B. By the frozen rule it cannot turn the word.

## (a) Stars and the wide-binary door (`mbf13_g12.py`)

**Method.**
- The scorer is `g12_rule.py`, copied byte-identical from MGR1 (sha256 53f43eb2...). MGR1's `mgr1_core.py` is read-only.
- Only the framework's in-plane model "RMv" is scaled. Halos, the fitted NFW and the data are untouched (check K3).
- L2 is the primary list: L1 (the scorer's four published files) plus SWP1's three Brooks cuts.

**Checks** (all pass):
- K0: the sealed band order;
- K1: at B = 1 the scorer reproduces `g12_rule.json` (L1) and `swp1_g12_rule.json` / `swp1.json` T2 (L2), vote for vote, on
  both footings;
- K2: the patched curve and bands equal the sealed ones times k, slopes shifted;
- K3: halos untouched.

**Drop of form B's circular speed, V_RMv (1 - k), in km/s** (range over the five sealed s-curves; the full table at 8.122,
15, 20, 22, 27.5, 30, 40, 50 and 60 kpc is in `mbf13_g12.out`):

| B | canonical: R0 / 20 / 50 kpc | alt: R0 / 20 / 50 kpc |
|---|---|---|
| B_min literal, 1.0425 / 1.0601 | 4.5-4.8 / 4.0-4.2 / 3.6-3.8 | 6.4-6.9 / 5.8-6.1 / 5.3-5.5 |
| B_min corrected (POST HOC), 1.0868 / 1.1238 | 8.9-9.6 / 7.9-8.4 / 7.2-7.5 | 12.6-13.6 / 11.4-12.0 / 10.4-10.9 |
| 1 + Q_EFE/M_b, graded, 1.27 / 1.32 | 24.5-26.4 / 21.9-23.1 / 19.8-20.8 | 28.9-31.1 / 26.0-27.5 / 23.8-24.9 |
| 1 + Q_EFE/M_b, measured, 1.22 / 1.26 | 20.6-22.2 / 18.4-19.4 / 16.7-17.5 | 24.3-26.2 / 21.9-23.1 / 20.1-21.0 |
| 1/mu_e per radius (the curve's own field) | 38.2-39.7 / 72.0-72.2 / 102.1-103.9 | 43.5-45.1 / 79.3-79.3 / 109.8-111.9 |
| 1/mu_e at the Sun, graded, 1.5265 / 1.6362 | 41.5-44.7 / 37.0-39.0 / 33.6-35.2 | 48.6-52.4 / 43.9-46.3 / 40.1-42.0 |
| 1/mu_e at the Sun, measured, 1.4035 / 1.4876 | 33.9-36.6 / 30.2-31.9 / 27.5-28.8 | 40.1-43.2 / 36.2-38.2 / 33.1-34.7 |

The 1 + Q_EFE/M_b values are MBF4's Sun-place values carried to every radius (flagged in the plan).

**The scorer's word on L2, and the rows against form B** (L1 in brackets):

| B | canonical | alt |
|---|---|---|
| 1 (control) | NOT DECIDED, none (NOT DECIDED) | FAILS, P5_V50 (NOT DECIDED) |
| B_min literal | FAILS, P2_V20 (FAILS) | NOT DECIDED, none (NOT DECIDED) |
| B_min corrected, POST HOC | FAILS, P2_V20 (FAILS) | FAILS, P2_V20 (FAILS) |
| 1 + Q_EFE/M_b, both fields | FAILS, P2_V20 + P2_Vc_R0 | FAILS, P2_V20 + P2_Vc_R0 |
| 1/mu_e, all three | FAILS, P2_V20 + P2_Vc_R0 + P5_V50 | FAILS, P2_V20 + P2_Vc_R0 + P5_V50 |

**Distance of each measurement from the scaled form B band, in sigma, against the line of 3** (B = 1 -> literal ->
corrected):
- canonical:
  - Monari V(20), one radius: 4.67 -> 6.18 -> 7.65;
  - Monari V(20), curve, at R0 8.122: 3.24 -> 4.29 -> 5.31;
  - Dillamore V(20): **2.88 -> 4.09** -> 5.27;
  - Khoperskov V_c(R0): 0.99 -> 3.29 -> 5.54;
  - Monari V_c(R0): 0.00 -> 0.82 -> 5.13 (one radius), 0.00 -> 0.19 -> 1.64 (curve);
  - Brooks V(50), cuts 1 / 2 / 3: 2.18 / 2.86 / 2.45 -> 0.99 / 1.63 / 1.36 -> 0.00 / 0.42 / 0.29.
- alt:
  - Monari V(20), one radius: 2.10 -> 4.28 -> 6.40;
  - Monari V(20), curve: 1.46 -> **2.97** -> 4.44;
  - Dillamore V(20): 0.83 -> **2.57** -> 4.26;
  - Khoperskov V_c(R0): 0.00 -> 1.75 -> 4.94;
  - Monari V_c(R0): 0 -> 0 -> 3.98 (one radius), 0 -> 0 -> 1.25 (curve);
  - Brooks V(50), cuts 1 / 2 / 3: 4.70 / 5.46 / 4.76 -> **2.96** / 3.67 / 3.17 -> 1.27 / 1.92 / 1.63.

A vote against also needs the halo side, which is unchanged: MWB1 EXCLUDED, or LFL1's PREDICTED HALO PREFERRED (form B at
3 sigma or more, the halo within 2). The votes above are the scorer's own.

**Door words** (frozen rule: at B_min, a row on L2 goes against form B that does not at B = 1):
- **Literal, canonical: DOOR-SHUT-BY-SUM-RULE.** P2_V20 goes against: Dillamore moves from 2.88 to 4.09 sigma, joining
  Monari's two votes. Khoperskov's V_c(R0) also turns against, but its row does not, because Monari's V_c(R0) votes stay
  not against.
- **Literal, alt: DOOR-OPEN.** No new row goes against. Gap: P2_V20 needs Dillamore to move from 2.57 to 3 (0.43 sigma)
  and Monari's curve from 2.92-2.97 to 3 (0.03-0.08 sigma). Monari's whole-curve information gap is -5.2 to -5.9 against
  -9 (LEVEL; no vote, its correlations are unpublished). The same drop takes away alt's one row against: Brooks cut 1 goes
  from 4.70 to 2.96 sigma, while cuts 2 and 3 stay against. So the scorer's alt word reads NOT DECIDED at B = 1.0601. This
  is information only, and the card is unchanged. This B lies below the corrected B_min.
- **Corrected (POST HOC), canonical: DOOR-SHUT-BY-SUM-RULE.** P2_V20 goes against.
- **Corrected (POST HOC), alt: DOOR-SHUT-BY-SUM-RULE.** P2_V20 goes against, and P5_V50 stops being against: all three
  Brooks cuts sit at 1.27-1.92 sigma. The scorer reads FAILS at B = 1 and here, but on a different row.

**R0.** The scorer carries the R0 set 8.122, 8.178, 8.275 and 8.34, plus each paper's own (Monari's 8.076).
- Monari's whole-curve information gap at each R0:
  - canonical: -10.1 to -9.1 at B = 1, -16.5 to -14.8 literal, -26.1 to -23.7 corrected;
  - alt: -1.8 to -1.7, -5.9 to -5.2, -15.7 to -14.1.
- Monari's curve at V(20): canonical literal 4.12-4.29, alt literal 2.92-2.97.
- No door-relevant distance crosses the 3 line inside the set, and no label changes across it. **The word does not differ
  across the R0 set.**

**Every larger B.** The addendum says every larger B drops the curve more, so the door shuts for every CONSISTENT B. The
runs check this:
- Every larger B run (1.22-1.32, 1.40-1.64, and 1/mu_e per radius) gives FAILS on both footings, with P2_V20 against.
- One row is not monotone. On alt, P5_V50 is against at B = 1 (form B above the data), not against from 1.06 to 1.32,
  and against again at 1/mu_e (form B 3.1-6.6 sigma below the data at the Sun-place values, 26-30 sigma per radius).
- As information only, from the band edges alone (the form B side crossing 3, not a scorer run), P2_V20 turns against:
  - on canonical for B >= 1.0041 (Dillamore), i.e. any carried charge above 0.41 per cent of the baryons;
  - on alt for B >= 1.076 (Dillamore). Monari's one radius turns at 1.024, and Monari's curve near 1.06.

**Record search: wide-binary centres of mass against single stars.**
- Searched: closure lanes, DR4 lanes, WBC lanes, deepseek_push, STANDING and README. Terms: asymmetric drift, v_phi,
  Galactic rotation or velocity with binaries or pairs, centre of mass, single stars, field stars.
- **No datum.** The nearest item is a model assumption, not a measurement:
  `closure_2026_12_03/DR4CS1_shell_250_500pc/DEPARTURES.md` lines 26-28 draws each pair's barycentric motion from a fixed
  Galactic velocity model with an 8 km/s asymmetric drift.

## (b) Galaxies: relative accelerations (sympy B_equal, B_small_near_large; Lean pair_equal, small_near_large)

Conditions:
- each body sits in the other's held region, beyond both carried spheres;
- no tides; rigid and steady; mu_K = 0; weak field.

Results:
- **Equal boosts:** A_rel = G (M_1 + M_2)/d^2 in the near zone (monopole). This is Newton with the baryons only.
- **Small near large:** A_s = (G M_L/d^2) B_L/B_s, below Newton's baryons-only pull when B_s > B_L. A small body at its own
  r_t,law inside the large body's isolated region has B_s = 1/mu(x_L(d)) = B_L(d), so A_s = G M_L/d^2.
- **Far zone** (d >> R, equal B): G (M_1 + M_2)/(d^2 mu_e B) along the field, which is Newton's baryons-only pull at
  r_t,law, and smaller by 1/sqrt(1 + L) across it.

Pairs, satellites and group members that co-fall at their own r_t,law would therefore move in Newtonian baryons-only
fields. Form B's isolated group law, sigma_los^4 = (4/81) G M_b a0, would not follow from the co-falling state. Nothing
is graded.

Record items this touches (not graded):
- groups:
  - `closure_2026_12_15/GQS1_group_quiescence_note/FROZEN_CRITERIA.md` line 8 (form B's group dispersion);
  - `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` lines 173-174 (rows 17 and 18, NO POWER);
  - `closure_2026_11_10/GO1_group_outskirts/RESULT.md` line 1 and `closure_2026_11_12/GO2_group_outskirts_desi_groups/RESULT.md`
    line 1 (NOT EVALUABLE);
  - `closure_2026_12_17/DGA1_desi_groups_assumption_audit/FROZEN_CRITERIA.md` line 148;
  - `closure_2026_12_05/FCG1_frame_convention_sparc_group_members/RESULT.md` lines 3 and 24;
- satellites:
  - `closure_2026_12_09/KSD1_satellite_dwarf_clock/RESULT.md` line 39;
  - `closure_2026_11_12/SAT1_satellite_directions/RESULT.md` line 1;
  - `closure_2026_11_09/RB2_form_b_hosted_rows/RESULT.md` lines 1 and 11;
  - CJ1 SCORECARD line 196 (row 36);
  - `closure_2026_12_22/RBS1_red_blue_satellite_speeds/RESULT.md` line 11;
- the Local Group:
  - `closure_2026_11_19/RB36_local_group_low_rows_rebuild/RESULT.md` line 58;
  - `closure_2026_11_19/LGJ1_local_group_jeans_ngc147_ic1613/RESULT.md` line 13;
  - no Milky Way-Andromeda timing-argument lane was found;
- the Bullet: CJ1 SCORECARD line 175 (row 19, DEPENDS ON AN UNTESTED ASSUMPTION);
- discs: `closure_2026_12_21/SYN_joins_and_outside_equations/SYN15_law_alone_bends/RESULT.md` (information).

## (c) A progenitor on its stream (sympy C_drift; Lean drift_zero_iff)

The derivation:
- Shed stars accelerate relative to the progenitor by g (1/B_star - 1/B_prog).
- On a circular orbit, they drift in angle at Omega_law (B_star^-1/2 - B_prog^-1/2).
- **Stripped** stars (B_star = 1) around a progenitor that carries its charge fall inward relative to it and run ahead of
  it. This favours the leading side, more with time.
- **Co-falling** stars at their own r_t,law have B_star = 1/mu_e = B_prog and do not drift.

Example, information only: a progenitor at r_t,law in the Sun-place field (B = 1.5265, canonical graded) gives stripped
stars an angular drift of 0.19 Omega.

**STREAM-DATUM-ON-RECORD.** `closure_2026_12_07/TTA1_tidal_tail_asymmetry/TTA1_INPUTS.md` holds tail counts.
- Open clusters, lines 17-20 (leading / trailing, eps):
  - Hyades 351 / 190, eps +0.298;
  - Coma Ber 348 / 292, eps +0.088;
  - NGC 752 163 / 135, eps +0.094;
  - Praesepe 384 / 449, eps -0.078.
- Pal 5, lines 54-56: leading / trailing 0.72 +- 0.04, corrected (the leading arm less populated).

So three of four open clusters have more stars ahead, and Pal 5 has fewer. Tail asymmetries also arise without such a
drift: from Newtonian tides, and from MOND's external field (TTA1 line 56, Thomas et al. 2018). Nothing is graded and no
tail model is run.

No cross-track offset of a progenitor from its stream track is on record. The ATLAS-Aliqa Uma spur
(`closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/TABLE.md` line 41) is an off-track feature with no progenitor named.

## (d) Rule 5

`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` line 26 (it continues on line 27), verbatim:

> 5. **Counted once.** "A halo is made of the charge its region brought." [Q05] A hot system holds 5.41 times the
> baryons that fell into it. "(The hot branch is a rule, not a solution of the action.)" [Q06]

Compared with "a body's own extra pull and its host's extra pull never both act on it" (mu_K = 0, weak field,
R = r_t,law): **UNRELATED.**
- Rule 5 counts charge: what a halo is made of, and the hot branch's 5.41.
- The statement counts pulls: which ones act on a body.
- Neither implies the other:
  - the sum rule holds for any carried amount M_D (C9), not only for the charge a region brought;
  - rule 5 holds whether or not the host pulls the carried charge (C13).
- They share only the theme of not counting twice. The texts do not match, so rule 5 is not "derived". Nothing is
  changed.
- Information: the single-counting reading of `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` line 12 ("The
  law is not a second force on top of it") is about the law against the charge, not about a body against its host.

## (e) The link (POST HOC; adopts nothing)

**The link.** At mu_K = 0, a co-falling tracer falls at g/B (S1).
- The scorer runs show that a form B curve with B above about 1.004 (canonical) or 1.08 (alt) puts the 20 kpc row
  against form B.
- So a rotation curve that follows the law needs tracers that carry essentially no charge of their own.
- Fully stripped stars have Newtonian wide binaries and a Newtonian Solar System with no screen length.

**Fitted numbers per fold reading, with the link:**
- **Single-stream:** count 2 (kappa, 5.41). This is unchanged: L* was already REDUNDANT (`../RESULT_HOSTED.md` H5e, MBF4
  `RESULT.md` lines 333-337). With the link, L* has no row to serve.
- **Multi-stream:** count 3 (kappa, 5.41, L*), with L* unanchored (CONTRADICTED, `../RESULT_HOSTED.md` H5e).
  - The link does not remove L* here, because the multi-stream dynamics holds the Sun's inner charge (H5b,
    STABILISER-STILL-NEEDED). The link's Solar System clause holds only for a fully stripped Sun.
  - Information only: by Gauss the Sun's held charge is a0/g_N of its mass at the edge of the held region. That is 6.3e-4
    at 200 AU and 1.0e-2 at 800 AU (canonical a0), against the 4.1e-3 at which canonical P2_V20 turns. MBF5 held it at 200-800 AU for
    only 0.12 Myr. Not graded.

**What the link costs** (record numbers):
- **DR4 wide binaries (H5a):** stripped stars give gamma = 1: TENSION (z 2.89, canonical) and EXCLUDED (z 3.23, alt), so G2
  FAILS stands. Co-falling stars with B >= B_min would make them CONSISTENT, but they shut the door above, on canonical in
  both readings and on alt in the corrected one.
- **Pal 3 (H5c):** measured 1.70 +- 0.34 km/s, against the law 1.96, model A 0.97 and Newton 0.75. The three-cluster chi2
  is 3.2 / 4.2 for the law and 20.7 for Newton (`closure_2026_12_21/SHO_shutoff_swing/SHO31_review_model_a/sho31.out` line
  84 and `sho31_extra.out` lines 7 and 15).
  - A stripped Pal 3 is Newton. In time, every reading already strips all five clusters (`../RESULT_HOSTED.md` H5c).
  - A Pal 3 that kept the law would carry its charge and fall at g/B on its orbit.
- **Dwarfs (H5d):** WORSE in every reading. Single-stream (stripped) +0.49 / +0.51 dex; multi-stream (keeping charge)
  +0.275 to +0.331 dex, against the record's class misfit 0.120 / 0.100 dex. Dwarfs that keep their charge (Fornax,
  Leo I, Leo II and Sculptor at r_t,law in MBF4) would fall in the Milky Way's field as in (b).

## Lean (`MBF13.lean`, `compile.txt`)

**23 theorems, EXIT 0, no sorry.** Each depends on [propext, Classical.choice, Quot.sound], except `door_rows`, which
depends on no axioms. The theorems:
- the fall rate, the sum rule, the inside inequality;
- the edge (A = mu_e g), law S's edge boost (1 + x)/x, mu(g/a0) g = g^2/(a0 + g), and A = g_N given the AQUAL relation;
- steady only at the edge, rigidity, the C5 linear stress as a ring identity, the far-zone product;
- the unheld host (product B > 1);
- the equal-pair and small-near-large accelerations, the drift;
- the door arithmetic from the printed band edges: Dillamore 2.88 -> >= 3 on canonical literal and < 3 on alt literal;
  Brooks cut 1 >= 3 at B = 1 and < 3 on alt literal (margin 0.04 sigma); the corrected values;
- the row rule.

The door lemmas certify only the form B side against the 3 line. The votes themselves are the scorer's.

`MBF13_MUTATE.lean` (`compile_MUTATE.txt`, EXIT 1) holds 6 false statements, and all fail:
- host pull on the carried charge;
- Brooks still beyond 3 on alt literal;
- Dillamore beyond 3 at B = 1;
- product B for a held host;
- A = g;
- the inside inequality reversed.

## Mutations

- `MBF13_MUTATE=1 mbf13_sumrule.py`: the host pulls the carried charge. C1, C5 (general force), C9 and C13 fail; word
  SUM-RULE-FAILS; exit 1 (`mbf13_sumrule_MUTATE.out`).
- `MBF13_MUTATE=1 mbf13_g12.py`: the curve is scaled by B^+1/2. K2 fails for all 7 values with B != 1, while the control
  at B = 1 passes; exit 1 (`mbf13_g12_MUTATE.out`).

## Files

- the plan: `CANDIDATES.md`;
- S1, (b), (c): `mbf13_sumrule.py`, `.out`, `.json`, with `*_MUTATE.*`;
- (a): `g12_rule.py` (MGR1's, byte-identical), `mbf13_g12.py`, `.out`, `.json`, with `*_MUTATE.*`;
  `mbf13_g12_firstrun_K0.*` is the first run (DEPARTURES D1);
- Lean: `MBF13.lean`, `MBF13_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`;
- departures: `DEPARTURES.md`.
