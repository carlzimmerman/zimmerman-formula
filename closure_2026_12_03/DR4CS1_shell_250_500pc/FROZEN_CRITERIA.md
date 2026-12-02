# DR4CS1: frozen criteria for the 250-500 pc Gaia DR4 wide-binary shell (replication of the 250 pc gamma-hat)

**Status: FROZEN when this file is committed (alone).** It is written on the owner's decisions of 2026-12-02r
(`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02r_DR4CS1_SHELL_DECISIONS.md`, commit 272e52dfd7). It edits no frozen
file. It approves no fetch: the data need the owner's own line `GO DR4CS1 FETCH ...` (section 9) in
`dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md`. When this file was committed, no star or pair with
d >= 250 pc had been scored by anyone (the leak audit, step S2, checks this). kappa = 1/2 FITTED; footings never pooled;
not theory closed. Nothing adopted. No sentence here says data confirm, support or rule out a theory.

## 0. What is incorporated, and what changes

The draft `closure_2026_12_03/DR4CS1_clean_sample_preregistration_DRAFT/PREREGISTRATION_DRAFT.md` (commit f27c844393,
sha256 3f7509d77b8b7c6a6efeec5e1b4c2c6afff34a97f2d581cfdd89039f64b575c7) is frozen by reference: sections 1.1-1.4
(sample, cuts 1-15, cleanliness cuts Q1-Q4, field cells), 2 (statistics, per-pair Newton + noise + perspective mocks,
error-scale systematic), 3.1-3.4 (mock populations, hypotheses H0, H1a, H2, H4; companion template by injection), 4.3
(contamination difference), 4.4 (gates), 4.5 (sealing) and 7 (not allowed; must report) hold as written, **except** where
this file says otherwise. Where this file and the draft differ, this file governs. The draft's section 5 (power) and 6
(data request) are planning text, not criteria.

Changes from the draft, all from the owner's decisions or fixed here before any shell data:

1. D_out = **500 pc**. The shell is 250 <= d < 500 pc (d = (1000/p1 + 1000/p2)/2, the builder's distance).
2. **The primary question is replication on the R sample** (registered cuts 1-15 with cut 3 moved to the shell). C1 and
   C2 are registered secondaries. Section 2 below replaces the draft's section 4.2 for the R sample; the draft's word table
   (renamed, section 3 below) governs C1 and C2.
3. "Tonight's size" in the draft is renamed **"the 250 pc size"**, and its hypothesis H1b is the 250 pc gamma-hat of each
   footing, **T_can = 1.1375** and **T_alt = 1.1575** (frozen pipeline fit lines, 12-02; `pipeline_dr4_fitlines.out`), not
   the July target 1.137. H1a stays at gamma_inf = 1.10 (both footings). H3 (sharp kernel) is absent: no kernel file was
   committed before this file (owner decision O5 left at the draft's recommendation).
4. Both sigma_sys recipes, (b) and (b'), as the draft's 4.1 defines them; where they give different words the printed word
   is **UNDECIDED (sigma_sys recipe)** (owner decision 4).
5. The 250 pc cleanest-RUWE-third values (gamma 1.065 +- 0.065 canonical / 1.0775 +- 0.059 alt; r_b +0.010 +- 0.015;
   DR4BT1 / DR4HC1) are printed beside the result, labelled POST HOC, never pooled, never in a word (owner decision 3).
6. **Order of steps corrected** (section 8): the draft's S3 (field-calibration tables) needs field stars of the shell, which
   exist only after the fetch. Field calibration therefore runs after the fetch and before any velocity is unsealed. The
   protection is the seal, not the order of fetch and calibration.
7. Rules for a step that cannot be built are fixed here (section 6), so a failure of transport or of a model cannot be
   handled by a choice made after the data.

## 1. Predicted reference values come from mocks of the shell, never from the number 1.000

The frozen pipeline's internal model population is drawn at 25-250 pc with the generic DR4 error table
(`make_population(dmax_pc=250.)`, called by `main()`; not editable). Shell pairs have larger proper-motion errors (median
sigma(vtilde) about 0.042 against 0.024), so the frozen fit on shell data is biased upward even under Newton. All
reference values are therefore **the frozen pipeline (sha256 7c884e0e0a4cb9cb..., unchanged, default seed 20261216 as on
12-02) and DP8's `dp8_sepbins.py` (sha256 4a38669c9ac7d376..., unchanged) run on mock catalogues of the shell's own
pairs**:

- per-pair mocks as the draft's section 2 item 1-3 (each shell pair's own s, d, masses, PA, G, covariance; DR4NZ1's orbit
  sampler; perspective terms; proper-motion error inflation f = 1.0 central, 1.3 for sigma_noise, 1.5 if the shell's
  parallax-pair z width exceeds 1.15); R = 64 realisations; mock seeds 20261203000 + k, k = 0..63;
- **gamma_N(f)** and **rb_N(f)**: the mean over the 64 realisations of gamma-hat and weighted r_b for Newton + noise +
  perspective (H0), per footing;
- **T'_f** and **rb_T,f**: the same for the pipeline's declared boost shape at gamma_inf = T_f (1.1375 canonical, 1.1575
  alt), applied as the pipeline's `vtilde_of` applies it (boost at the true 3-D acceleration, footing's a0);
- H1a (1.10) and H2 (bare law, ARA5's code) for the secondaries, the same way;
- H4 (companion template, draft 3.4) for the secondaries, with the template's source distribution fixed here: period
  log-normal with mean log10(P/day) 5.03 and width 2.28 (Raghavan et al. 2010), mass ratio flat in 0.1-1, companion
  fraction 0.46 for primaries >= 0.8 Msun and 0.27 below 0.6 Msun (Winters et al. 2019), linear between; not changed
  after this commit.

Each predicted value carries its realisation SD; the SD of the mean (SD/8) is added in quadrature to sigma_tot.

## 2. The primary word: replication on the R sample (gamma-hat), one word per footing per sigma_sys recipe

x = the frozen pipeline's gamma-hat on the R sample of the shell. sigma_tot = sqrt(sigma_fit^2 + sigma_sys^2 +
sigma_noise^2 + (SD_mock/8)^2), sigma_sys by recipe (b) and by (b') on the shell's own ladder (rungs R_chance < 0.001,
3-20 kAU, NSS-off seed mean K = 50, exactly as `dp3_sigma_sys.py` and DP7 compute them on 12-02). No companion term:
the replication word is about the number, not its cause.

Order of evaluation:

| order | word | condition |
|---|---|---|
| 1 | NO VERDICT (guard zone) | x > 1.23 |
| 2 | PIPELINE OR SAMPLE FAULT, NO VERDICT | x <= gamma_N - 3 sigma_tot |
| 3 | **REPLICATED** | x - gamma_N >= 3 sigma_tot **and** \|x - T'_f\| < 2 sigma_tot |
| 4 | **NOT REPLICATED** | \|x - T'_f\| >= 3 sigma_tot (below or above) |
| 5 | **UNDECIDED** | every other case |

Printed with every word: x, sigma_fit, both sigma_sys values, sigma_noise, gamma_N, T'_f, (x - gamma_N)/sigma_tot,
(x - T'_f)/sigma_tot, and x compared with the raw 250 pc value T_f (information only).

If recipe (b) and (b') give different words, the footing's word is **UNDECIDED (sigma_sys recipe)**. The two footings are
never pooled; if their words differ both are printed and no combined word exists.

What the words mean, fixed now: REPLICATED says the shell's gamma-hat is at least 3 sigma above the shell's Newton
reference and within 2 sigma of what the 250 pc boost would give in the shell. It says nothing about the cause
(gravity or companions); section 4 reports the cause side. NOT REPLICATED says the shell's gamma-hat is at least 3 sigma
from the 250 pc boost's prediction. UNDECIDED says neither.

**Registered secondary on the R sample: r_b.** The same three words with x = DP8's weighted mean r_b over the seven bins,
gamma_N -> rb_N, T'_f -> rb_T,f (no guard row; the fault row is x <= rb_N - 3 sigma_tot). r_b's word is printed beside the
primary word. If one statistic reads REPLICATED and the other NOT REPLICATED, the line **STATISTICS DISAGREE** is printed
beside the primary word; the primary word is not changed.

## 3. Registered secondaries: C1 and C2

The draft's section 4.1 and 4.2 govern, with H1b = T'_f and its word renamed **THE 250 PC SIZE REPLICATED**, "SMALL BOOST,
SMALLER THAN TONIGHT'S" renamed **SMALL BOOST, SMALLER THAN THE 250 PC SIZE**, and these rules:

- sigma_comp = half of H4 on the Newton side only, as the draft says.
- If H4's validation (draft 3.4: RUWE-tercile ordering and the cut-12 positive control reproduced in sign on the 250 pc
  sample) fails, H4 = 0 and every C1 / C2 word that would place x above Newton (ABOVE NEWTON, any boost-size row) is
  printed as **UNDECIDED (companion template not validated)**; NEWTONIAN IN THE SHELL and BELOW THE SMALL BOOST stand
  (contamination can only raise x).
- C1 and C2 words never change the R sample's word.

## 4. Always printed, no verdict weight

The contamination difference DD = x(R) - x(C1) and x(R) - x(C2) with paired errors and their H4 / H1b predictions (draft
4.3); the near (250-375) and far (375-500) halves; the mass-matched reweighting; the 250 pc cleanest third beside the
result (POST HOC); every gate's outcome; the cut flow; clean fractions against prediction; the leak audit; every departure.

## 5. Gates before any word (all on mocks or non-velocity data, before unsealing)

As the draft's section 4.4, with these values fixed:

- **G-twin-N** (R = 16 H0 mocks through the full chain and the section 2 rule, sigma_sys fixed at the 250 pc seed-mean
  (b) of each footing, 0.0412 / 0.0300, and at 0.020 for (b')): REPLICATED in at most 1 of 16; FAULT in at most 1 of 16.
- **G-twin-B** (R = 16 mocks at T_f): mean x within 1 sigma_fit of T'_f; NOT REPLICATED in at most 1 of 16. If it fails,
  every word is replaced by **UNDECIDED (no power)** beside the numbers.
- **G-pos** (after unsealing, before any word is printed): the shell's pairs removed by cut 11/12 (multiple-star tables)
  and the shell's top RUWE third each read weighted r_b above rb_N by at least 2 sigma. If either fails, every word reads
  **UNDECIDED (control failed)**.
- **G-veto twin**, **G-hash** (pipeline 7c884e0e..., builder 46452daf..., cut13 ad89d238..., dp8_sepbins 4a38669c...,
  dp3_sigma_sys 5fc753c0..., this file, the prediction and field-table files once committed), **G-count** (shell count and
  clean fractions within a factor of 2 of the S4 prediction; outside, stop before unsealing and report a transport or
  selection fault).

## 6. Steps that cannot be built: fixed handling

- A ladder rung that cannot be built: words are computed from the rungs that exist and every word is capped at
  **UNDECIDED (sigma_sys incomplete)** unless it already is UNDECIDED.
- Q3 (DR3-to-DR4 motion change) or Q4 (VET1 columns) not obtainable for the shell: C2 is reported **NOT BUILT** with the
  reason; C1 and R are unaffected.
- A multiple-star table that cannot be read: cut 11/12 uses the tables read, the missing ones are listed, and every word
  is capped at UNDECIDED (cut 12 incomplete).
- Neighbour cones (cut 13) missing for some pairs: the pairs without cones are dropped from every sample and counted;
  above 5 % of R, every word is capped at UNDECIDED (cut 13 incomplete).
- Leak audit (S2) finds a pair with d >= 250 pc whose velocity, vtilde, r_b or gamma was computed or shown: the shell's
  inner edge moves to the first 5 pc step above the largest such d; if that is beyond 300 pc, the owner decides before
  any shell data are read.

## 7. Sealing (draft 4.5, made specific)

The builder may read velocities as code. Before any person or agent opens the shell catalogue, a wrapper moves every
column carrying a proper motion, relative velocity, radial velocity or vtilde of a pair component into a sealed file
(sha256 printed). Build logs print counts only. Per-star detector values (RUWE, over-luminosity, S of Q3, VET1 flags) may
be computed and read; no pair relative velocity may be formed from them. Unsealing happens once, by the scoring script,
after S8's velocity-free checks pass, and the script prints every word in one run. A second scoring run is allowed only
after a crash and prints that it is the second.

## 8. Order of steps

| step | what |
|---|---|
| S1 | this file committed alone |
| S2 | leak audit committed |
| S3 | the owner's line `GO DR4CS1 FETCH ...` recorded (no fetch before it) |
| S4 | fetch (bulk files): base extract, multiple-star tables, cones, VET1 columns, DR3 proper motions |
| S5 | field-calibration tables (Q1-Q3 thresholds) from field stars of the base extract only, committed with hashes |
| S6 | builder run, catalogue sealed; G-count on counts only |
| S7 | per-pair mocks (non-velocity columns) -> gamma_N, T'_f, rb_N, rb_T,f, H1a, H2, H4; twins G-twin-N, G-twin-B, G-veto twin; all committed with hashes before S8 |
| S8 | unseal once; ladder rungs; G-pos; score; print every word; audit and planted-error twins of the scoring script; commit and push |

## 9. The GO line the owner must give (the fetch, filled for 500 pc)

> GO DR4CS1 FETCH: base extract for 250 <= d < 500 pc (WHERE as W1 with parallax > 1.75 mas) from ESA's bulk files;
> chance-alignment scores by the DR4SF1 needed-pairs route; all multiple-star tables counted on 12-02; neighbour cones by
> the W3 route; VET1 columns and DR3 proper motions for the shell's candidate components and field-calibration stars;
> cap 300 GB; the catalogue's velocity column stays sealed until the S8 checks pass.
