# Click engine: frozen criteria (written before the first run, 2026-12-12)

Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: every population,
null and hall-of-fame entry is per footing.

- Data: MMR1's per-system table (`data_mmr1.json`, from `closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json`):
  258 systems per footing; y = log10 R, R = needed mass / law-on-baryons mass; error `sig` in dex.
- Targets, cycled in turn, each with SPARC isolated galaxies as the control that must stay at R = 1:
  ALL (every family), G11a (KiDS-G11a + KiDS-ISO), G13a (G13a + X-COP), CENTRES (SLACS + X-COP).
  G2 (wide binaries) and G10c (HUDs) are NOT in this table and are not searched yet; G0b is a NO-GO by conservation.
- Seal: one third of every family with >= 3 rows, chosen with the run's seed at creation, never scored in the search.
- Score (search): weighted least squares for log10 R = a + b f(x); mean over families of chi2/n with
  sigma^2 = sig^2 + 0.10^2 dex; + 0.01 per formula node. Lower is better.
- Null: the same search on ratios shuffled WITHIN each family (fixed permutation per footing).
- CLICK (all three, per target|footing): sealed score < the family-mean model's sealed score (a model that knows each
  system's family and predicts the family's search-half mean: telling families apart is NOT a click); search score < 0.8 x the
  null's; every family's sealed mean residual within 2 sigma; and all of it on BOTH footings, each
  graded on its own (never pooled). A click is a CANDIDATE for a frozen lane, not a result.
- The search is countable: the report gives the number of formulas evaluated.

- Amendment before any real run (2026-12-12, dry run only): the first dry run showed family-separating formulas
  (via redshift) passing the original 'half of law alone' bar in seconds; the bar was raised to the family-mean model
  and the null moved to within-family shuffles. No real run had started.
