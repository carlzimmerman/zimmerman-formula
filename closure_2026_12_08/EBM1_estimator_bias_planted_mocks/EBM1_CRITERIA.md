# EBM1 frozen criteria: both wide-binary estimators on one planted mock with hidden companions

**Status.** Written 2026-12-08 17:50 UTC. Committed alone, before any EBM1 script exists and before any mock is drawn.
Information only. Adopts nothing and changes no gate word: G2 stays FAILS and G15 stays CANNOT BE DECIDED WITH DATA IN
HAND whatever EBM1 finds. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No new fetch: the only outside data are
the two tables of Zenodo record 24903799 already on disk under Carl's words "Yes, download it" (DLC1's criteria).

**Not blind.** Read before this file: DLC1's result (origin 13f824920d); the frozen pipeline's source; Devine's README,
data dictionary and his published binned table `wave7A_dr4_accel_bins_and_stress_tests.csv` (sha256 aa35e1f5...).
Of his pair catalogue (sha256 ecd530b4..., the copy DLC1 pinned) only the header line (column names) has been read by this lane. By-hand guesses are in
section 9.

## 1. Question

DLC1 found that our frozen estimator reads 1.1700 +- 0.0500 / 1.1625 +- 0.0525 on Devine's own Tier 1 pairs inside our
domain, while he reports Newton. So the estimators disagree on the same pairs. **Which estimator returns a planted
answer when the sky holds unresolved companions?**

Two facts read from the sources set the test:
- Our frozen model population (`make_population`) holds no unresolved companions. Its only nuisance is a multiplicative
  scale kappa pinned on the bins with log10 y >= 0.5.
- His published statistic is a core median (v~ < 1.5) per separation bin, divided by the same ratio in a control region
  at 200-850 AU.

## 2. The two estimators

- **OURS.** `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, sha256 7c884e0e0a4c...3007c9, unchanged, through VET1's
  child-fit path exactly as DLC1 ran it. Input: the five columns `sep_kAU`, `v_perp_kms`, `M1_msun`, `M2_msun`, `d_pc`.
  Output per footing: gamma-hat, sigma_fit, kappa. The pipeline's own cap v~ < 6.0 applies (primary). A second variant
  pre-cuts the mock at v~ < 3.0, as his catalogue did to DLC1's row D1 (information).
- **HIS, as reimplemented.** From his table's column definitions only:
  - bins in projected separation, edges 200, 350, 550, 850, 1300, 2000, 3200, 5000, 8000, 14000, 30000 AU;
  - pairs with v~ < 3.0 (his Tier 1 likelihood cut); m(bin) = median of v~ over pairs with v~ < 1.5;
  - raw(bin) = m(bin) / m_ref(bin), with m_ref a Newtonian reference per bin;
  - C(bin) = raw(bin) / raw(control), control = the pooled 200-850 AU pairs.
  - Summary: C_wide, the same ratio for the pooled 5000-30000 AU pairs.
  - gamma-equivalent: g_his = 1 + (C_wide - C_N0) / S, where C_N0 and S come from the mocks with no hidden companions:
    C_N0 = C_wide on truth N, and S = (C_wide on truth B - C_N0) / (gamma_planted - 1). Error: 200 bootstrap resamples
    of the pairs, divided by S.
  - **This is not his alpha_grav.** That is a likelihood fit whose definition is not in the deposit. No word here judges
    alpha_grav.

## 3. The mock (own code in this lane; `make_population` is not called)

Kept equal to the frozen model, so that they are not what is tested: masses (M1 uniform 0.45-1.25, q uniform 0.30-1,
M2 >= 0.15), distances (volume, 25-250 pc), thermal eccentricities, uniform mean anomaly, isotropic orientation, the
pipeline's Gaia error table with its DR4 factors, 5 % mass scatter, G < 17 for both stars, dn/da proportional to
a^-1.6 with upper end 60 kAU.

Different from the frozen model:
- **Lower end of a: 0.1 kAU** (the frozen model starts at 1 kAU), so the mock reaches his control region.
- **Unresolved companions.** With probability f_h a pair has one component (either, equal odds) hosting one:
  - mass ratio q_in uniform on 0.1-1;
  - inner semi-major axis log-uniform between 10 AU and 0.5 arcsec x d;
  - circular inner orbit, speed v_in = sqrt(G M_host (1 + q_in) / a_in), isotropic direction;
  - photocentre factor B = |q_in / (1 + q_in) - l / (1 + l)|, with flux ratio l = q_in^3.5;
  - the two sky components of v_in x B are added to the pair's true relative velocity;
  - the wide orbit feels the companion's mass; the observed mass does not include it.
- **Plant.** True relative velocity x gamma(y), gamma(y) = 1 + (g_inf - 1) y_E / (y_E + y), y the true internal
  acceleration over a0 and y_E the pipeline's `y_extN(a0)`. This is the pipeline's declared shape.

Truths: **N** (g_inf = 1); **B_can** (g_inf = 1.1375, canonical a0, read by the canonical fit); **B_alt** (g_inf =
1.1575, alt a0, read by the alt fit). Truth N is read by both fits.

Scan: f_h in {0, 0.10, 0.20, 0.30, 0.40}. Fifteen mocks. Each is sized to hold about 30,000 pairs inside 2-30 kAU (the
size of the pipeline's own self-test). One seed per mock, fixed in the script before any run.

## 4. Which f_h is read: matched to the observed tail

The lane does not know the true surviving fraction. It is tied to an observable instead. In his four widest bins
(3200-5000, 5000-8000, 8000-14000, 14000-30000 AU) his table gives the Tier 1 tail fraction
f_tail = N(1.5 <= v~ < 3) / N(v~ < 3) as 0.0145, 0.0125, 0.0269, 0.0376. For each truth, **f_match** is the scanned
f_h that minimises the summed absolute difference between the mock's four tail fractions and those four numbers.
f_match at 0.40 is flagged AT THE EDGE OF THE SCAN. f_match at 0 means the kick model overshoots his tail at the
smallest non-zero step; the result then says so and the words are read at 0.

## 5. Words

For an estimator, a truth and an f_h, with g the estimate, s its error and p the planted value:

| word | condition |
|---|---|
| RECOVERS | \|g - p\| <= max(2 s, 0.03) |
| BIASED HIGH | g - p > max(2 s, 0.03) |
| BIASED LOW | p - g > max(2 s, 0.03) |

**Primary words, per footing and per estimator, read at f_match:** one of RECOVERS BOTH TRUTHS / BIASED ON NEWTON /
BIASED ON THE BOOST / BIASED ON BOTH (with HIGH or LOW beside each biased truth).

**Two cross-words, per footing, read at f_match:**
- **MIMICS THE REGISTERED EXCESS**: our estimate on truth N lies inside the registered one-sigma band (canonical
  1.0900-1.1850, alt 1.1088-1.2062). Otherwise DOES NOT MIMIC.
- **MASKS A PLANTED BOOST**: g_his on truth B is at most 1 + 2 s. Otherwise DOES NOT MASK.

Every other f_h is printed as information.

## 6. Controls

- **K0 (his statistic on his own pairs).** From his pair catalogue, Tier 1 flag, v~ recomputed from his `v_2d_kms`,
  `mass_tot_msun` and `s_au`: the count N(v~ < 1.5) per bin within 1 % of his `N_vt1p5`, and the core median within
  0.005 of his `med_vt_obs_1p5`, in at least 9 of 10 bins; and, using his own `med_vt_mc_newt_1p5` as m_ref, C(bin)
  within 0.015 of his `gamma_eff_cal_1p5` in each of the 7 bins above 850 AU. If K0 fails, every HIS row reads NOT
  EVALUABLE (K0).
- **K1 (ours with no hidden companions).** At f_h = 0 ours must read RECOVERS on truth N (both fits) and on B_can and
  B_alt. If K1 fails, the mock differs from the frozen model in something other than companions, and every OURS word
  reads NOT EVALUABLE (K1); the numbers are still printed.
- **K2 (his statistic, Newton, no companions).** C(bin) within 2 bootstrap errors of 1 in each of the 7 bins above
  850 AU, with m_ref taken from a second seed.
- **K3 (seed).** A second seed of truth N at f_h = 0 through ours: the two estimates within 3 sigma_fit.
- **MUTATE.** The same run with the kick amplitude set to 0 while f_h keeps its label. If the primary words were
  biased, the mutant must read RECOVERS there (the bias is the kick's). If no word was biased, MUTATE cannot bite and
  the result says so.
- **Lean.** `EBM1.lean` re-derives every primary word and both cross-words with decide from integer (x 1e4) twins; it
  must exit 0. `EBM1_MUTATE.lean` changes one inequality and must exit 1.

## 7. Information rows (no word)

- I1: his statistic on his real Tier 1 pairs, as g_his with the mock's S, beside our 1.1700 / 1.1625 on DLC1's row D1.
  His table covers all of his Tier 1, not only our domain.
- I2: upper end of a at 300 kAU instead of 60 kAU; truth N at f_h 0 and 0.20; ours and his.
- I3: eccentricities f(e) proportional to e^1.3 instead of thermal; truth N at f_h 0; ours and his.
- I4: softer kicks, a_in log-uniform between 30 AU and 1.0 arcsec x d; truth N at f_h 0.20; ours and his.
- I5: ours with the mock pre-cut at v~ < 3.0, truth N at every f_h.
- I6: kappa of each OURS fit, beside the frozen window 0.95-1.05 and the 0.9686 / 0.9708 that D1 returned.
- If one fit takes more than 4 minutes on this machine, I5 runs at f_h 0, 0.20 and 0.40 only. Stated here so it is
  not a choice made after a number is seen.

## 8. What EBM1 does not do

- It does not touch the 7,416 registered pairs, any frozen score, or any registered list, bin or threshold.
- It does not judge his alpha_grav, his tiers or his claims.
- It does not model how RUWE, NSS or the 66-month solutions remove companions; the floor at 10 AU and the ceiling at
  0.5 arcsec stand in for that. It does not model chance alignments, triples in both components, or the companion's
  light in the photometric mass.
- It does not say what the true companion fraction is. f_match ties the scan to one observable only, under one kick
  model.
- A word here is about estimators on mocks. It is not a measurement of gravity.

## 9. By hand, before any mock (guesses, not predictions)

- A companion's kick is about 0.1 to 2 km/s; the wide orbit's speed is 0.2 to 0.8 km/s inside 2-30 kAU and 1.3 to
  2.6 km/s in his control region. So most kicked pairs leave his core, and stay under our cap of 6.
- Ours on truth N: I expect BIASED HIGH from f_h 0.10 or 0.20 upward, by a few hundredths to about 0.15.
- His statistic on truth N: near 1, perhaps slightly low, because his control region is kicked too.
- I do not have a guess for f_match.
