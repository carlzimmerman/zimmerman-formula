# DTR1 FROZEN CRITERIA: does the dwarf charge shortfall truncate the law inside SPARC's last measured point?

2026-11-22. Scratch TEST lane, untracked; nothing committed, pushed or downloaded; no existing file edited (scripts copied
here). Written before any script or number of this lane. Not blind: PD1, CLA2 and RRG1 results were read in full; no
SPARC last-radius distribution was looked at for this lane before freezing. Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.360324825027975e-11, alt 1.1312035414413022e-10 m/s^2, never
pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing; scorecard untouched.

## 1. Question

Form B rule 5: the halo is real cold charge that follows the law until it is used up. CLA2 (z 0) finds the charge
delivered inside caustic radius R_k (k = 2, 3) is D = C(<R_k) / demand(R_k) < 1 at the dwarf end. If D < 1 the law
must stop somewhere inside R_k. Does that stop fall inside the last measured rotation-curve radius R_last of SPARC
dwarfs (catalogue log M_b 9.0-9.8)? If not, the shortfall is invisible in rotation curves.

## 2. Inputs (fixed)

- SPARC: QX8's `load_sparc` (all 175 rotmod files, as PD1; no quality cut, as PD1), QX8's exact-field term T (parts/),
  per-galaxy Upsilon refit over QX8's grid, PD1's pooled weighted statistic. Disk/bulge as QX8 (bulge 1.4 Upsilon).
- Catalogue baryon mass (selection and all DTR1 scales): M_b,cat = 0.5 L36 + 1.33 MHI (SPARC_Lelli2016c.mrt, 1e9 Msun).
  Dwarfs: 9.0 <= log M_b,cat <= 9.8. Control: 10.3 <= log M_b,cat <= 10.7. Q <= 2 subset reported, not graded.
- r_M = sqrt(G M_b,cat / a0) (footing a0). X(x) = sqrt(1/4 + x^2) - 1/2 (point-mass law phantom / M_b, RRG1's X).
- R_k(M_b) and demand(M_b) at z 0: RRG1 rrg1_budget.json, interpolated exactly as CLA2's `rowval` (log R_k linear in
  log M_b; demand linear), per footing and k.
- CLA2 runs (read-only), z 0 snapshot, CLA2's `analyse` (copied). Run sets: GP = CLA2's gate-passing H runs (4 at 9.4,
  3 at 10.45); P1SET = CLA2 P1's production set (first passing iteration per draw, else first; N(<r_ta) >= 1000).
- D values per footing and k (z 0), dwarf group 9.4 / control group 10.45:
  - D_fit(M_b) = D_P1(target) * 10^(slope (log M_b - target)) from cla2_posthoc_P1.json (galaxy's own mass; slight
    extrapolation outside the runs' 9.08-9.74 / 10.13-10.78 is accepted and disclosed). HEADLINE.
  - D_gp = median D over GP at own mass (CLA2 cell numbers, recomputed by the copied `analyse`).
  - D_low, D_high = min and max of D over P1SET at own mass (recomputed by the script).
  - D >= 1 means no truncation inside R_k (r_t recorded as >= R_k).

## 3. The two readings

**(R) Rearranged.** The charge D * demand(M_b) * M_b is laid on the law from the centre out. r_t = x_t r_M with
X(x_t) = D * demand. Inside r_t: g = glaw(g_N) (QX8 convention, T kept). Outside: g = g_N + G D demand M_b / r^2 (PD1's
machinery: held charge as a point; equals PD1's ph_t (r_t/r)^2). Point-mass demand is the record's (RRG1, PD1)
convention; it gives a smaller r_t than the extended-baryon phantom, i.e. it errs toward biting.

**(P) As delivered.** For galaxy M_b and run j: r_ta,gal = (3 XS M_b / ((1 - FB) 4 pi rho_ta(z0)))^(1/3) (CLA2's XS, FB,
rho_ta from cla2_setup.json); delivered C(r) = M_b XS Mp_j(r r_ta,j / r_ta,gal) / Cta_j (self-similar in y = r / r_ta).
Pointwise demand at each measured radius = the real-galaxy law phantom (glaw(g_N) - g_N) r^2 / G at that Upsilon column.
Predicted g = g_N + min(glaw(g_N) - g_N, G C(r) / r^2) at r >= r_floor; glaw(g_N) inside r_floor (unresolved),
r_floor = 2.8 eps_j scaled by r_ta,gal / r_ta,j. A galaxy is "truncated inside R_last" under P if any measured point in
[r_floor, R_last] has C < demand at the law-only best Upsilon. Continuous r_t^P (point-mass demand, first r on a log
grid in [r_floor, R_k] with C < X M_b) is reported. Headline P = GP runs (galaxy truncated if truncated under the
median-r_t run; per-run words also given); P1SET runs give the bracket (word per run, counts).

## 4. Statistics and words (per reading, footing, D choice, sample)

- f_t = fraction of the sample with r_t < R_last (R) / truncated (P). Distribution of r_t / R_last (median, 16, 84 %).
- Pooled rms (PD1's statistic, per-galaxy Upsilon refit) over the sample: law-only vs reading; delta_all.
- Over truncated galaxies: delta_sub (pooled rms change) and med_beyond = median of log g_obs - log g_pred over points
  beyond r_t (P: over short points), at each galaxy's refit Upsilon. Per-galaxy list (name, log M_b, r_t, R_last,
  rms change, med_beyond).
- Words:
  - **INVISIBLE IN ROTATION CURVES**: f_t <= 0.10 and delta_all <= 0.005 dex.
  - else **VISIBLE BUT CONSISTENT**: delta_sub <= 0.010 dex and |med_beyond| <= 0.03 dex.
  - else **SPARC EXCLUDES THE DWARF SHORTFALL**: delta_sub > 0.010 and med_beyond > +0.03 dex (data above the
    truncated prediction: too little charge held).
  - else **VISIBLE, NOT DECIDED**.
- Footing word per reading (headline): R = the more visible of k 2 / k 3 at D_fit (order INVISIBLE < CONSISTENT <
  NOT DECIDED < EXCLUDES); P = GP headline. Brackets (D_gp, D_low, D_high; P1SET runs) get words, reported, not headline.
  Control sample graded the same way with the 10.45 numbers (expected INVISIBLE).
- The record's SPARC rms (~0.056 dex) is the scale; a galaxy is singled out in the text if its rms worsens by > 0.057.

## 5. Known answers (any failure -> lane word NO VERDICT on that footing)

- KA1: PD1's share-table truncation, rerun by the copied code: SPARC rms 0.0563 / 0.0558 (+- 0.0002), median R_trunc
  186.1 / 169.4 kpc (+- 1 %), 0 % truncated inside R_last.
- KA2: law-only rms 0.0560 / 0.0558 (PD1 L0, +- 0.0002).
- KA3: reading R at D = 1 gives r_t / R_k = 1 to 1e-3 for every galaxy.
- KA4: reading P's scaled profile at each GP run's own mass reproduces CLA2's D_2, D_3 (z 0) to 1e-6 relative.

## 6. MUTATE (must bite)

- M1 (R): D = 0.3 at every mass, both k: the dwarf word must not be INVISIBLE on each footing.
- M2 (P): delivered profiles x 0.3: the dwarf word must not be INVISIBLE.
- If a MUTATE does not bite, that reading's word on that footing is NO POWER instead.
- Reported: D = 0.1 (R).

## 7. Hand estimate (before numbers)

r_t ~ D R_k with R_k ~ 31-60 kpc (canonical k 2, log M_b 9.0-9.8) and D_fit ~ 0.55-0.95: r_t ~ 20-45 kpc, against
SPARC dwarf R_last mostly 5-20 kpc. Expect R: INVISIBLE on both footings (80 %), a few extended-HI dwarfs at most.
P: delivered/demand peaks inside and falls toward R_k; crossing ~0.5-0.8 R_k; INVISIBLE (65 %); an inner shortfall
above r_floor is the main risk. Control: INVISIBLE (95 %). MUTATE M1 bites (70 %): r_t ~ 0.3 R_k ~ 10-18 kpc.
