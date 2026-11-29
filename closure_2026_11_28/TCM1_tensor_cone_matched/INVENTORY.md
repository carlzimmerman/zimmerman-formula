# TCM1 INVENTORY: what the record already has on door H9 (a tensor cone matched to the photon cone), 2026-11-28

Scratch theory lane, untracked. Written before FROZEN_CRITERIA.md and before any script or number. Nothing committed,
pushed or downloaded; no existing file edited. Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory closed.

Not opened (sealed): dr4_push_2026_11_05, closure_2026_11_25, and every folder of closure_2026_11_28 other than FLH1, OUT1,
CKC1. Searches: grep limited to named folders (closure_2026_11_10..24 *.md, prep_2026 *.md, the four lanes named in the brief).

## 1. The door itself

| item | where |
|---|---|
| H9 hypothesis: photons see only the conformal class; a lensing field part splits photon and graviton cones; delay = its lensing potential along the path | closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md:38 |
| Route C4 (decoupled phantom double counts, or meets KiDS vs GW170817): keyless field part double counts (DEC1 T3); counted once needs (L - N)_+ (closed key); disformal delay >= 3.5e8 / 3.9e8 s vs 10 s; conformal leaves KiDS 1.320-1.485 / 1.361-1.526 dex off; slaved P still demands charge, so C1's edge stays | THEOREM.md:75-83 |
| Door H9: "A tensor speed made to follow the photon cone point by point ... bimetric or disformally matched ... NOT GRADED ... OPEN but costs a closed key" | THEOREM.md:142-146 |
| Summary: "a matched tensor cone at the cost of a closed key" listed as open, none constructed | THEOREM.md:161-164 |
| H12 scope: relativistic completion not computed (gamma_L terms <= 1e-10, QX17) | THEOREM.md:159 |

## 2. DEC1 (the lane behind C4 / H9)

| item | where |
|---|---|
| Wall 1 photons: conformal never lenses; lensing field part must split cones by the same function (S2a-S2e, Lean T4-T6) | closure_2026_11_23/DEC1_decouple_phantom_from_charge/RESULT.md:25-29 |
| Wall 2 key: keyless double counts (T3); counted once = (L - N)_+ (T1, T2) = own-density key, closed (MBS1 R1 / R8); fixed-key switch breaks stress conservation, d/dx T = -Theta' l (S3) | RESULT.md:30-35 |
| Wall 3 edge: P slaved to the Einstein-frame field; beyond x_s it demands 0.990-0.994 / 0.992-0.995 M_b more to turnaround; self-consistent 96-131 / 106-145 M_b | RESULT.md:36-41; dec1_numbers.out (C3 lines) |
| R-GW numbers: field part to 3 Mpc 3.5e8 / 3.9e8 s (min over k); 2 R_s 4.5e6 s; R_s 86-140 kpc; B_max 2.4e-7 to 4.2e-6; KA4 3.53e7 / 3.92e7 s | RESULT.md:56-63; dec1_numbers.out |
| R-KiDS: disformal shift 2e-16 PASS; conformal 1.320-1.485 / 1.361-1.526 FAIL | RESULT.md:51-54 |
| Best candidate action D-c: S_v3s[g] + S_m[A(chi)^2 g + B(chi) n n], chi sourced by (L[Phi] - N)_+ | RESULT.md:69-72 |
| "Not graded: a tensor speed engineered to follow the photon cone point by point ... a new function set equal to the field part, on top of the closed key" | RESULT.md:100-101 |
| "Not graded: beyond-Horndeski terms that change lensing only inside matter ... cannot make a 1/r tail at Mpc" | RESULT.md:102-103 |
| Einstein-frame reading (field part = real gravitating energy) ALREADY CLOSED via MBS1 D1 / CBK1 | RESULT.md:19; INVENTORY.md:41 |
| GW delay formula and supply table S1 (CLA2 medians), RRG1 rows | dec1_numbers.py:27-39, :113-131 |
| Lean T3 keyless, T4 conformal, T5 lens iff cone split, T6 photon slower | DEC1.lean:27-47 |

## 3. Record items on tensor speed, disformal metrics, bimetric theories

| item | where |
|---|---|
| prep_2026 GW170817 line-integral check: photons on g + B u u, gravitons on g; |c_gamma - c_gw|/c = B/2; Delta_t 3.5e7 / 3.9e7 s; EXCLUDED | prep_2026/gw170817_check/RESULT.md:1-22; VERIFY.md:1-30 |
| MI field theory: lensing by a light-only disformal photon metric, c_T = 1 exact, c_gamma^2 = 1 - B (that is the unmatched case the check excluded) | prep_2026/mi_field_theory/WELLPOSED.md:34, :113-122; MATTER_COUPLING.md:39-44 |
| v3s-family c_T = c: no K_ij K^ij, curvature or beta term (SMF1); OUT1 (c1) tensor modes c_T = c | closure_2026_11_10/SMF1_smooth_frame_parent/RESULT.md:84; closure_2026_11_28/OUT1_outlet_in_the_action/RESULT.md:18 |
| Published tensor-speed bound used on the record: -3e-15 <= c_T - 1 <= +7e-16 (Abbott et al. 2017 ApJL 848 L13; PROVISIONAL there) | closure_2026_11_10/R541C_made_in_inflation/RESULT.md:30 |
| A field-dependent tensor speed already graded once: TDK1 n = 1 |c_T - 1| = 8e18 linear, self-screened | closure_2026_11_24/TDK1_tidal_keyed_stiffness/RESULT.md:19, :48-49 |
| RAD1: a field entering no tensor kinetic term leaves c_T untouched | closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:168 |
| Bimetric / bigravity: no lane on the record (grep of closure_2026_11_1x-24 and prep_2026 *.md finds the word only in THEOREM.md:144) | grep, this lane |

## 4. The closed own-density key (question 4)

| item | where |
|---|---|
| SLR1 closed keys: "the sector's own density (A.C15-A.C22; A.R33: cold density cannot be the switch)"; also potential depth, host property, couplings to matter | closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:54-62 |
| A.R33: "Density cannot be the switch": X-COP cold at 0.15 R500 7.4e-4 / 7.1e-4 Msun/pc^3 inside the disc native range 2.7e-4 to 1.1e-3; CMB dust 43 Msun/pc^3 at z 1090 (x5e4) | closure_2026_11_20/SLR1_second_law_requirements/census_A.md:45; rebuild_2026_10_22/MC1_minimal_cold_requirement/README.md:8 |
| A.C15-A.C22 (own-density / time / entropy sectors): gravity-only dust NO WINDOW; barotropes collapse to a sub-kpc core (Gamma 5/3) or no equilibrium (Gamma <= 1); etc. | census_A.md:76-83, :172 |
| MBS1 D6 (regime switch keyed on density etc.) CLOSED; R1 key list; R8 = SLR1 section 4 | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:61, :68, :93 |
| MBS1 D1 (create charge past the fold / dark energy -> new mass) CLOSED (SS1-SS4, CBK1 EXCLUDED BY DESI) | MBS1 RESULT.md:88 |

## 5. Lensing / slip rows and KiDS

| item | where |
|---|---|
| SLR1 H9 KiDS late types at the law's level (1.270 +- 0.207 / 1.161 +- 0.189 x law); isolated lenses <= 0.05 dex excess at 100-300 kpc | REQUIREMENTS.md:33 |
| SLR1 H5 growth / CMB lensing: web gain 1 within ~7 %, law's phantom off on the linear web | REQUIREMENTS.md:29 |
| SLR1 H10 Solar System (Cassini) | REQUIREMENTS.md:34 |
| No explicit gravitational-slip (Phi vs Psi) row in SLR1 (grep "slip", "gamma_PPN", "eta" in the folder: no hit). Slip is constrained on the record only through lensing = dynamics rows (H9 vs H8) | grep, this lane |
| KRR1 raw ESD re-read: form B STILL FAILS; form A (the law everywhere) also FAILS: data above the law by 0.14-0.24 / 0.10-0.20 dex at 0.1-1 Mpc; with EMR1 masses +0.09 / +0.10 / +0.15 (canonical, 200 / 300 / 0.5-1 Mpc), +0.06 / +0.11 (alt, 300 / 0.5-1 Mpc) | closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md:13-14, :73-79 |
| PD1 P2 line (law-relative, 59 points, 0.05 dex): the law passes it by construction | DEC1 INVENTORY.md:51 |

## 6. The three other doors shut today

| door | word | where |
|---|---|---|
| H1 (FLH1): field law, cold part not gathering | EMPTY: moving the Legendre term off the clock makes the law never turn on from FRW (L4); nothing keeps the cold part out (Jeans length 1/mu, no constant mu fits) | closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/RESULT.md:11-30, :134-140 |
| H8 (OUT1): outlet in the action | NO OUTLET IN THE ACTION AS WRITTEN; tensor modes (c_T = c) SHORT | closure_2026_11_28/OUT1_outlet_in_the_action/RESULT.md:11-20 |
| H10 (CKC1): count-key carrier | NO CARRIER IN THE CLASS (U1: switch cost is a state function, 5.7-241 x the infall budget) | closure_2026_11_28/CKC1_count_key_carrier/RESULT.md:11-27 |

## 7. What is not on the record (this lane's ground)

- No construction of a tensor kinetic term whose cone equals the disformal photon cone; no bimetric construction.
- No check of whether a matched cone keeps the field part's lensing, or of the slip it implies.
- No statement of which of the matched constructs is an identity and which a tuning.
