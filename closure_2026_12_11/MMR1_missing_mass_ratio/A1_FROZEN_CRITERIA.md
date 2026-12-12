# MMR1 A1 FROZEN CRITERIA: reconcile three KiDS isolated-lens rows of the law alone, by per-bin shape

2026-12-11. Addendum A1 to MMR1 (MMR1 criteria b6e6b0a61f, result f97f4708a3). Carl's decision (2026-12-11).
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical
a0 9.3603e-11 and alt 1.1312e-10 m/s^2, never pooled. Data on disk only; no network; no raw data committed.
Committed alone, before any A1 script or number.

## 0. What is already known (not blind)

Read before freezing, from committed files, by reading code and printed outputs (no new computation):

- **Card row G11c** (ARA3 TABLE.md:61, GTL1 `G11c_canonical` / `G11c_alt`): KiDS isolated lenses, PASSES both footings.
  Source V3W W3 D1 (`rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.py`): Brouwer et al. 2021 Fig 3 excess surface
  density profiles through F2's stack model (extended baryons: stars, cold gas, hot gas fhot 0.5, h 0.679), the
  **law alone** (nu_simple), **one free amplitude A** fitted over R <= 0.31 Mpc, pass rule |A - 1| <= 2 sigma_tot with a
  systematic from M* +-0.2 dex and cold gas +-0.2 dex. Printed: A = 1.129 +- 0.206 / 1.035 +- 0.187; chi2_min 59.0 / 57.8
  for 31 dof (p 1.8e-3 / 2.4e-3); chi2 at A = 1: 71.9 / 58.9 (32 points).
- **CCC1 KiDS RAR row** (= DCS1's construct, `ccc1_main.py` lines 214-251): Brouwer 2021 Fig 9 RAR, four isolated mass
  bins x 15 g_bar points = 60, full covariance, **law alone** evaluated at Brouwer's own g_bar (no amplitude, no M*
  nuisance, no 2-halo, all radii), absolute line chi2 <= 94.98 (99.73 % of chi2(60)). Printed 268.58 / 207.79.
  DCS1 D1 already notes this harness is not a record harness and the record grades the KiDS RAR as a fit in a0 (KGD1 L1,
  Fig 4-5 C1 Nobins file: best log a0 -9.7235, chi2_min 46.73 / 14 dof; Delta chi2 at kappa 1/2: 2.90 / 1.55).
- **CCC1 G11a W1 law-alone row**: G11R1 harness, W1 counts, CENTRAL, a1, c_F 0.013, M3_formB replaced by the law on
  point baryons (lens, neighbours, host); KRR1 grade, B21 covariance, 48 points, line 73.68. Printed 113.74 / 126.79.
  **This is the same model and the same number MMR1's own `mmr1_kids.out` printed** ("law-only model: KRR1 grade chi2
  113.74/48"); MMR1's R values are per-window, per-bin GLS amplitudes on that same model, and its per-bin R already
  range 0.61-1.44 (canonical), 0.55-1.31 (alt).

So all three rows are the law on the baryons alone, on three different data products, under three different questions.
A1 decides whether that accounts for the pass/fail difference, by the per-bin shape.

## 1. Harnesses (each reproduced first: K0)

| id | data | model (law alone) | points | own line |
|---|---|---|---|---|
| H1 | Brouwer 2021 Fig 9 RAR, 4 mass bins, covmatrix | f_law(g_bar) at Brouwer's g_bar (CCC1/DCS1 code, verbatim) | 60 | 94.98 |
| H2 | B21 KiDS-1000 isolated stack, G11R1 | M3 = M_b (1 + Xlaw(r / r_M)), MMR1's hook | 48 (KRR1 grade set) | 73.68 |
| H3 | Brouwer 2021 Fig 3 ESD, F2 inventory | F2 stack_model, X53 (L) configuration, V3W D1 | 32 primary (R <= 0.31 Mpc), all radii reported | chi2(n) 99.73 % |
| H4 (beside) | Brouwer Fig 4-5 C1 Nobins RAR | f_law(g_bar), KGD1 L1 | 15 | chi2(15) 99.73 % |

K0 (each must hold, else that harness is NOT EVALUABLE): H1 law chi2 = 268.5756494 / 207.7853812 (rel 1e-9);
H2 KRR1 grade = 113.74 / 126.79 (abs 0.01) and my block chi2 over the grade's own index set equals the grade's chi2 (rel 1e-6);
H3 law profile reproduces X53's (L) profiles (rel 1e-9) and the primary A = 1.1290 / 1.0347 (abs 1e-4);
H4 chi2 at kappa 1/2 = 46.73 + 2.90 / 46.73 + 1.55 (abs 0.05).

The radius of an H1 / H4 point is r = sqrt(G M_b / g_bar) with CCC1's bin masses (H1) or log M_b 10.6 + log 1.4 (H4,
used only for the zone split). H2 zones by window: inner = G100, G200, G300; outer = G1M, G3M. H3 inner = primary set.

## 2. What is computed per harness and footing (law alone, a0 fixed)

1. **Zone and bin chi2**: chi2 on each subset (inner, outer, each mass bin, each mass bin x zone) from the subset's own
   covariance block; compared with the 99.73 % point of chi2(n_subset).
2. **Per-point residual shape**: log10(data / law) per point with its diagonal error; per mass bin x zone the GLS
   amplitude A_zone with sigma_stat (the per-bin shape; MMR1's single window value replaced by this grid). Plots
   `mmr1a1_shapes_canonical.png`, `mmr1a1_shapes_alt.png`.
3. **The card's question asked of every harness (Q-card)**: one GLS amplitude over the inner zone; pass iff
   |A - 1| <= 2 sigma_tot, sigma_tot = hypot(sigma_stat x max(1, sqrt(chi2_min/(n-1))), 0.20). (0.20 is the card's
   systematic size; for H3 the card's own sigma_sys is used.)
4. **The absolute question asked of every harness (Q-abs)**: chi2 of the law at A = 1 against the harness's own line
   (H3: chi2(32) 99.73 % on the primary set, and chi2(n_all) on all radii).
5. **Nuisance reads** (information): N1 one free amplitude over all points; N2 M* shift delta in [-0.17, +0.17] dex
   profiled (H1, H4: g_bar x 10^delta in the model only; H2, H3: not run, their stacks carry M* inside); N3 a free
   amplitude per mass bin. Report chi2 and its line for each.

## 3. Words

**RECONCILED** if all of:
- (a) K0 holds on H1, H2, H3;
- (b) Q-card gives the same answer on H1, H2 and H3 on each footing (all pass, or all fail), and Q-abs gives the same
  answer on H1, H2 and H3 on each footing;
- the statement then names the model each row uses and the question each asks, and gives the localisation below.

**CONFLICT** if (a) holds and, on some footing, the same question (Q-card or Q-abs) gets different answers on two
harnesses; the conflict is named as the harness pair, the question and the footing.

NOT EVALUABLE if K0 fails on two or more of H1-H3. Footings are graded separately; the word is reported per footing
and overall (overall RECONCILED only if both are).

**Localisation** (part of the statement under either word): for each harness that fails Q-abs, the fail is
"in the outer zone" if the inner-zone chi2 passes its line and the outer one fails; "in the inner zone" if the reverse;
"in both" if both fail; "spread" if neither fails alone; and "amplitude" if N1 brings the total under the line, "shape"
if neither N1 nor N3 does.

**Conclusion check (MMR1's "shortfall only in the centres of massive systems")**: a KiDS shortfall is a mass bin x zone
cell, on H1, H2 or H3, with (A_zone - 1) / hypot(sigma_stat, 0.20 A_zone) >= +3. If no cell on either footing reaches
it, the MMR1 conclusion **HOLDS** and is stated as "the law alone is not short at KiDS radii in any mass bin x zone
cell; its KiDS shape fails are [localisation]". If any cell reaches it, the conclusion is **RESTATED**, naming the cells.
Stat-only pulls (without the 0.20) are printed beside and decide nothing.

## 4. MUTATE (must bite, else the localisation is withheld)

On H1 and H2, per footing, 200 draws each from the harness's own covariance (seed 20261211):
- M0 null: data = law + noise. Q-abs must pass in >= 95 % of draws.
- M1 planted outer excess: data = law x 1.5 on the outer zone + noise. Localisation must read "outer zone" in >= 90 %.
- M2 planted amplitude: data = law x 1.3 everywhere + noise. N1 must bring chi2 under the line in >= 90 %.
- M3 shuffle: the real residuals (data - law) permuted across points within each mass bin, whitened by the Cholesky
  factor; reported beside (how much of the real chi2 is ordering).
BITES if M0, M1 and M2 all meet their lines on both footings and both harnesses.

## 5. Limits

The law alone only; no rule 6, no external field, no 2-halo term is added in any harness (the record's rows do not add
them either: H2's harness has neighbours and a host through the law, which is the law, not a 2-halo term). Brouwer's
own g_bar is taken as given in H1 and H4. Peak RSS within 4-6 GB. No Lean planned (no new algebra).
