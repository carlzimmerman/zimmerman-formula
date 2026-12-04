# ESC1 FROZEN CRITERIA: the Milky Way escape speed, prediction against prediction, and a DR4 design (no data)

Written 2026-12-03, before any ESC1 code and before any escape speed of this lane is computed. Committed alone first.
This lane makes predictions and a design only. It scores no data, fetches nothing and reads no Gaia DR4 byte.
Information only; adopts nothing; changes no registered label. kappa = 1/2 and 5.41 stay FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED.

## 0. Why, and what is on the record already

- Master task list `closure_2026_12_02/DR4TL1_master_task_list/TASKS.md`, row MW24: "Milky Way escape speed from 30 kpc
  [canonical: form B: to 300 kpc 376, to 460 kpc 408, to infinity 490 km/s; alt: 394 / 427 / 507 km/s]", information,
  no scorer, "later lane". These numbers were computed by lane DPR1 on 2026-11-12
  (`closure_2026_11_12/DPR1_distinctive_predictions/dpr1_candidates.py`, section 6): the law's halo with simple-form
  algebra, M(r) = M_b (1/2 + sqrt(1/4 + (r / r_M)^2)), capped where it holds (1 + 59.49) M_b (598 / 544 kpc), census
  M_b 6.6814e10, the speed needed to climb from 30 kpc. The decision file
  `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md` (D1) puts that table on the record and
  says no escape speed at the Sun was computed and no DR4 escape-speed measurement is scored for form B.
- DPR1's table predates rule 6 (adopted 2026-11-29). DPR1 does not say why 300 and 460 kpc were chosen; ESC1 carries
  them as MW24's conventions, not as rule picks.

## 1. The two predictions (neither has a parameter fitted to any rotation curve)

All potentials are in the Galactic midplane. For a model with in-plane circular speed V(R),
Phi(R1) - Phi(R2) = -integral_{R1}^{R2} V^2 / R dR is exact in the midplane (the radial force there is V^2 / R).
The escape speed from R to a boundary b is v_esc(R; b)^2 = 2 [Phi(b) - Phi(R)] (speed needed to arrive at b at rest);
"to infinity" uses Phi(infinity) = 0.

**(a) Form B (each footing separately).**
- Inside 60 kpc: CFG553's sealed RM-v in-plane curve (`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/
  cfg553_predictions.json`, read through MWB1's `Sealed` class, imported unchanged; hash checked by MWB1), the curve
  LFL1 and MWB1 scored on release day. Grid 5-27 kpc (1 kpc) and 30, 40, 50, 60 kpc; V interpolated linearly in R
  between grid points (MWB1's convention).
- Beyond 60 kpc: the adopted form's enclosed mass, M(r) = M_b (1 + M3(r / r_M)), with M3 from XJ1's `profile_E(footing,
  log10 M_b, z = 0, "k3")` (rule 6: the law's halo unscaled inside the third caustic R_3, the rest of the share X =
  59.49 / 59.50 M_b in the reference layout's shape out to the halo's turnaround radius r_ta, XJ1's exact junction),
  executed read-only exactly as `xj1_mw.py` and RSC1 execute it. Beyond r_ta the enclosed mass is constant,
  (1 + X) M_b. Spherical (CFG553 K6: in-plane and spherical V_c agree to < 1 % at 30-60 kpc). M_b = CFG553's
  `Mb_grid` of the same baryon variant. The jump in V at 60 kpc between the sealed curve and the outer mass is reported.
- **Band (primary):** CFG553's census band, the five tabulated s values (stars scaled by 0.895-1.105, gas held), the
  same M_b(s) carried into the outer mass. For the Sun's radius the band also spans R0 in {8.122, 8.178, 8.275, 8.34}
  kpc (MWB1's R0 set), each read as the Sun's radius in the model frame.
- **Variants (reported, an outer envelope, no word input):** CFG553's declared baryon variants B2 6.0e10, B2b 7.3e10,
  B3 short disc; CFG553's RM-phi curve in place of RM-v; the pre-rule-6 outer mass (the law's halo capped at (1 + X) M_b,
  DPR1's model, no reference layout).

**(b) LambdaCDM's own predicted halo** (LFL1's L, the seal note's construction; never a halo fitted to the data).
- The functions of `closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py` (`nfw_M`, `c200`, `cautun_dm`,
  `baryon_profile`), executed read-only from that file (hash-pinned): NFW with M200 in {0.85, 1.01, 1.17, 1.38}e12 Msun,
  c200 from Dutton & Maccio 2014 Eq. 8, contracted by Cautun et al. 2020 Eq. 10, on CFG553's census baryons recovered as
  that script recovers them (spherical enclosed mass, constant beyond 27 kpc). V^2 = G (M_b(r) + M_dm(r)) / r at every
  radius, the same formula inside and outside 60 kpc; the dark mass is extended past r200 by the same formula (NFW,
  untruncated; its potential is finite at infinity).
- **Band (primary):** the four masses x the five census s values x c200 in {10^-0.11, 1, 10^+0.11} x the relation's
  value (the 0.11 dex scatter of `SBP1_lcdm_inputs.json`, one sigma), and the same R0 set for the Sun's radius.
- **Variant (reported, no word input):** uncontracted NFW.

Constants: form B's outer mass uses DPR1 / XJ1's SI values (G 6.674e-11, Msun 1.989e30 kg, kpc 3.0857e19 m); the
predicted halo uses LFL1's G = 4.30091e-6 kpc (km/s)^2 / Msun. The script prints G, the kpc and the solar mass and
re-derives each G in kpc (km/s)^2 / Msun from SI; the difference is reported, not hidden.

## 2. Radii and boundary conventions

- **Radii:** the Sun (R0 = 8.122 kpc, the model frame; band over the R0 set) and 5, 8.2, 12, 20, 30 kpc.
- **Boundaries b, applied identically to both predictions:**
  1. 300 kpc and 2. 460 kpc: MW24's conventions (DPR1; no stated reason on disk).
  3. 800 kpc: the actual-field takeover radius of the law in the Milky Way's external field (EFC1, owner decision
     2026-11-12; used by DRX1's row 9). Information: under rule 6 the cold mass is set by the layout, not by the field.
  4. r_ta: the turnaround radius of form B's own halo as `profile_E` returns it (expected near 1,341 kpc, the value
     xj1_mw.out prints), per footing and per M_b. Physical reason: the form's rules lay the cold component out to the
     system's turnaround; beyond it matter recedes with the expansion, so a star reaching r_ta has left the system.
  5. Infinity: Phi(infinity) = 0 for the whole mass distribution (point-mass tail beyond r_ta for form B; the
     untruncated NFW for the halo).
  - The midpoint to M31 is named as a convention; ESC1 computes it only if an M31 distance is found in the repo's own
    files. If none is on disk it is left open and said so.
- **Which convention the form B rules pick:** rules 2, 5 and 6 define the enclosed mass at every radius and end the
  cold component at r_ta. No rule names an escape boundary. ESC1 therefore takes the conventions "the form B rules
  allow" to be r_ta (the system's own edge under rule 6) and infinity (the full mass the rules define). 300, 460 and
  800 kpc are reported and carry no word.

## 3. Q2, the boundary-free part

For each model and band member: Delta(R1, R2) = v_esc(R1)^2 - v_esc(R2)^2 = 2 integral_{R1}^{R2} V^2 / R dR, for
(R1, R2) = (R0, 30), (R0, 60), (30, 60) kpc. This part is fixed by the rotation curve. The new information in a local
escape speed is v_esc(60 kpc; b)^2 (mass beyond the measured curve and the boundary); its share of v_esc(R0; b)^2 is
printed per convention.

## 4. Q3, the forecast rule and the words (per footing)

- For each boundary b: F = [min, max] of form B's v_esc(R0; b) over its primary band; L likewise for the predicted
  halo. gap = distance between the nearest edges (0 if they overlap). sigma_req = gap / 3: the measurement error at
  which a value at one band's edge sits 3 sigma from the other band's nearest edge.
- **Reachable** means sigma_req >= the floor 0.02 x the central form B v_esc(R0; b) (the record's 2 % V_c model floor,
  CFG553 / MWB1, carried over as the smallest error ESC1 will call reachable). The statistical reach is reported
  separately as the tail-star count needed (section 5); whether DR4 holds that many tail stars is read from the repo's
  files or reported "not on disk".
- **Words, per footing, from the two rule-allowed conventions (r_ta, infinity):**
  - **SEPARABLE**: under both, gap > 0 and sigma_req is reachable.
  - **SEPARABLE ONLY UNDER A CONVENTION** (named): this holds under exactly one of them.
  - **NOT SEPARABLE**: it holds under neither.
  - **NO WORD**: any check of section 6 fails.
  - 300, 460 and 800 kpc are printed with their gap and sigma_req and carry no word.

## 5. Q3, what a self-built DR4 measurement could reach (no fetch)

- Estimator: the tail of Galactocentric speeds above a cut v_cut, f(v) proportional to (v_esc - v)^k on
  [v_cut, v_esc], maximum likelihood (posterior mode) in (v_esc, k). This form is the standard construction; ESC1
  quotes no published escape-speed measurement or published k.
- Monte Carlo (seed 20261203, 300 realisations per cell): v_cut 300 km/s; a test truth v_esc 550 km/s (a round value,
  not a prediction); k_true in {1, 2.5, 4} (a scan); priors on k: fixed at truth, Gaussian of width 0.5 and 1.0 centred
  on truth, flat on [0.1, 10]; N_tail in {30, 100, 300, 1000, 3000, 10000}. sigma(v_esc) = half the 16-84 % range of
  the estimates. Velocity errors are not simulated (the design's gates must treat them); this is stated as a limit.
- From those: N_tail needed for sigma_req per footing and rule convention (log-log interpolation in N).
- Counts: only counts in the repo's own files (expected: MWD1's PRODUCTS_SCAN, DR4 valid RVs, and the bytes per row it
  states). Where the repo holds no number (for example the fraction of RV stars in the tail), "not on disk".

## 6. Checks (all must pass, else NO WORD)

- **C1 known answer MW24:** DPR1's model re-implemented here gives 376 / 408 / 490 (canonical) and 394 / 427 / 507 (alt)
  km/s from 30 kpc to 300 / 460 / infinity, each within 1 %.
- **C2 analytic, through ESC1's own integrator (inner tabulated-V path and outer mass path):** a point mass
  (1e12 Msun) and a singular isothermal sphere (V = 200 km/s, to a finite boundary) give v_esc within 0.1 % of
  sqrt(2 G M (1/r - 1/b)) and sqrt(2 V^2 ln(b / r)).
- **C3 mutant:** the cold component's contribution flipped in sign (inner: V^2 -> 2 V_b^2 - V^2 with V_b from
  LFL1's `baryon_profile` of the same variant; outer: M_b (1 + M3) -> M_b (1 - M3)) must move form B's v_esc(R0; b)
  by more than 1 % on every convention, both footings.
- **C4 second path:** the potential integrals redone with a different quadrature (cumulative trapezoid on a fine log
  grid against adaptive scipy quad) agree within 0.2 %; and the uncontracted NFW halo's outer potential agrees with
  the analytic NFW form -G M200 ln(1 + r/r_s) / (m(c) r) within 0.1 %.
- **C5 copies:** LFL1's K1 (its halo copy against the seal note's deposited rows) re-run through ESC1's import, 1e-9;
  CFG553's sealed hash accepted by MWB1's loader; the XJ1 layout reproduces xj1_mw.out's R_set 99 kpc and r_ta 1341 kpc
  (within 1 kpc) at PLT1's M_b.
- **C6 Monte Carlo sanity:** with k fixed and N = 10000 the median estimate lies within 1 % of the truth.

## 7. Q4

`DESIGN_DRAFT.md`, marked DRAFT, NOT IN FORCE: selection (an ADQL query written out, not run), estimator, gates and
twins that must pass before any velocity is read, expected rows and bytes from what is on disk, and one GO line the
owner could type. Nothing is fetched by this lane.

## 8. Outputs and departures

`esc1.py` -> `esc1.json` / `esc1.out`; `RESULT.md`; `DESIGN_DRAFT.md`; `DEPARTURES.md` (append-only). Any change to
this file after its commit is a departure, recorded with its reason before the number it touches is read.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
